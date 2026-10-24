@testsnippet SyntheticLipid begin
    using MRSI

    # FID length, dwell and Larmor frequency of the CRT protocols
    seven_tesla = (; n_fid=840, dwell_us=360.0, larmor_frequency=297.2e6)
    three_tesla = (; n_fid=288, dwell_us=1060.0, larmor_frequency=123.2e6)

    # Two channels: a brain disk (NAA, Cr and some lipid leakage) in a lipid ring.
    function synthetic_lipid_csi(; n=16, n_fid=128, n_channels=2, dwell_us=360.0, larmor_frequency=297.2e6, leak=0.1, t2star=20e-6 * dwell_us)
        info = Dict(:dwelltime => 1000 * dwell_us, :n_fid => n_fid, :larmor_frequency => larmor_frequency,
                    :fov_readout => 200.0, :n_frequency => n)
        fid(ppm) = [cis(-2pi * (ppm - 4.65) * 1e-6 * larmor_frequency * dwell_us * 1e-6 * k) * exp(-k * dwell_us * 1e-6 / t2star) for k in 0:n_fid-1]
        lipid, naa, cr = fid(1.3), fid(2.0), fid(3.0)
        radius = [hypot(i - (n + 1) / 2, j - (n + 1) / 2) for i in 1:n, j in 1:n]
        brain_mask = reshape(radius .<= 3.5, n, n, 1)
        csi = zeros(ComplexF32, n, n, 1, n_fid, n_channels)
        for c in 1:n_channels, J in CartesianIndices(brain_mask)
            sensitivity = (1 + 0.3 * (c - 1)) * cis(0.4 * (c - 1))
            r = radius[J[1], J[2]]
            spectrum = r <= 3.5 ? naa .+ cr .+ leak .* lipid : (4 <= r <= 5.5 ? 3 .* lipid : zeros(n_fid))
            csi[J, :, c] = sensitivity .* spectrum
        end
        return csi, brain_mask, info
    end
end

@testitem "L1 lipid suppression accepts the keyword arguments of the reconstruction" setup = [SyntheticLipid] begin
    csi, brain_mask, info = synthetic_lipid_csi()
    # the L1 path is only taken when there is lipid to remove
    @test sum(MRSI.lipid_mask_from_mrsi_pipeline(csi[:, :, :, :, 1], brain_mask, info)) > 0

    # options of the reconstruction that the L1 solver does not take
    out = MRSI.lipid_suppression!(copy(csi), brain_mask, info; type=:L1, L1_n_loops=1,
                                  channel_mixing_matrix=ones(ComplexF64, 2, 2), do_fov_shift=true)
    @test size(out) == size(csi)
    @test all(isfinite, out)
    @test out != csi
end

@testitem "L1 lipid suppression passes the solver's own options on" setup = [SyntheticLipid] begin
    csi, brain_mask, info = synthetic_lipid_csi()
    suppress(; kw...) = MRSI.lipid_suppression!(copy(csi), brain_mask, info; type=:L1, L1_n_loops=1, kw...)

    @test suppress(maximum_iterations=1) != suppress(maximum_iterations=10)
    @test suppress(maximum_iterations=3) == suppress(maximum_iterations=3, channel_mixing_matrix=nothing)
end

@testitem "reconstruct with lipid_decon=:L1" begin
    file = "$(@__DIR__)/data/test.dat"
    image = reconstruct(file; lipid_decon=:L1)
    @test size(image) == (16, 16, 1, 144)
    @test all(isfinite, image)
end

@testitem "L1 lipid gradient is zero outside the mask" begin
    # similar() of this array hands out NaN, as uninitialised memory may
    struct NaNFilled <: AbstractArray{ComplexF64,3}
        data::Array{ComplexF64,3}
    end
    Base.size(a::NaNFilled) = size(a.data)
    Base.getindex(a::NaNFilled, i...) = a.data[i...]
    Base.similar(::NaNFilled, ::Type{S}, dims::Dims) where S = fill(S(NaN), dims)

    x = NaNFilled(randn(ComplexF64, 4, 4, 8))
    basis = randn(ComplexF64, 3, 8)
    mask = [i <= 2 && j <= 2 for i in 1:4, j in 1:4]

    gradient = MRSI.lipid_gradient(x, basis, mask)
    @test all(isfinite, gradient)
    @test all(iszero, gradient[:, :, 1][.!mask])
    @test !iszero(gradient[1, 1, 1])
end

@testitem "the fat window is clipped to the acquired spectrum" setup = [SyntheticLipid] begin
    fat_bins(geometry) = MRSI.ppm_to_vecsize_point.(Ref(Dict(:dwelltime => 1000 * geometry.dwell_us, :n_fid => geometry.n_fid,
                                                             :larmor_frequency => geometry.larmor_frequency)), [1.65, 0.35])

    # the 7 T spectrum (0 to 9.3 ppm) holds the whole window, the 3 T one stops at 0.8 ppm
    @test fat_bins(seven_tesla) == [690, 806]
    @test MRSI.clip_to_spectrum(fat_bins(seven_tesla), seven_tesla.n_fid) == 690:806
    @test fat_bins(three_tesla) == [257, 306]
    @test MRSI.clip_to_spectrum(fat_bins(three_tesla), three_tesla.n_fid) == 257:288

    # the masks index the spectrum with the window
    for geometry in (seven_tesla, three_tesla)
        csi, brain_mask, info = synthetic_lipid_csi(; geometry...)
        @test sum(MRSI.lipid_mask_from_mrsi_pipeline(csi[:, :, :, :, 1], brain_mask, info)) > 0
        @test size(MRSI.lipid_mask_from_mrsi(csi, info))[1:2] == (16, 16)
    end

    # a spectrum that holds none of the window cannot be used
    csi, brain_mask, info = synthetic_lipid_csi(; three_tesla..., dwell_us=3000.0)
    @test_throws ArgumentError MRSI.lipid_mask_from_mrsi_pipeline(csi[:, :, :, :, 1], brain_mask, info)
end

@testitem "the lipid mask is the lipid-rich ring around the brain" setup = [SyntheticLipid] begin
    radius = [hypot(i - 8.5, j - 8.5) for i in 1:16, j in 1:16]
    ring = 4 .<= radius .<= 5.5
    for geometry in (seven_tesla, three_tesla)
        csi, brain_mask, info = synthetic_lipid_csi(; geometry...)
        csi[1, 1, 1, :, :] = csi[8, 4, 1, :, :] # the same lipid line far outside the ring
        mask = MRSI.lipid_mask_from_mrsi_pipeline(csi[:, :, :, :, 1], brain_mask, info)

        @test size(mask) == size(brain_mask)
        @test count(mask) > 10
        @test all(ring[mask[:, :, 1]])
        @test !mask[1, 1, 1]
    end
end
