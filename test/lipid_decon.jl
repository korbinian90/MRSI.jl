@testsnippet SyntheticLipid begin
    using MRSI

    # Two channels: a brain disk (NAA, Cr and some lipid leakage) in a lipid ring.
    function synthetic_lipid_csi(; n=16, n_fid=128, n_channels=2)
        info = Dict(:dwelltime => 360000.0, :n_fid => n_fid, :larmor_frequency => 297.2e6,
                    :fov_readout => 200.0, :n_frequency => n)
        fid(ppm) = [cis(-2pi * (ppm - 4.65) * 1e-6 * info[:larmor_frequency] * 360e-6 * k) * exp(-k / 20) for k in 0:n_fid-1]
        lipid, naa, cr = fid(1.3), fid(2.0), fid(3.0)
        radius = [hypot(i - (n + 1) / 2, j - (n + 1) / 2) for i in 1:n, j in 1:n]
        brain_mask = reshape(radius .<= 3.5, n, n, 1)
        csi = zeros(ComplexF32, n, n, 1, n_fid, n_channels)
        for c in 1:n_channels, J in CartesianIndices(brain_mask)
            sensitivity = (1 + 0.3 * (c - 1)) * cis(0.4 * (c - 1))
            r = radius[J[1], J[2]]
            spectrum = r <= 3.5 ? naa .+ cr .+ 0.1 .* lipid : (4 <= r <= 5.5 ? 3 .* lipid : zeros(n_fid))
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
