@testitem "kspace window: the Hann window is 1 at the centre, 0 at the edge and stays 0 beyond it" begin
    using MRSI: hann_filter, hamming_filter, kspace_window_filter

    @test hann_filter(0.0) == 1
    @test hann_filter(0.25) ≈ 0.5
    @test hann_filter(0.5) == 0 && hann_filter(-0.5) == 0
    @test all(hann_filter.(0.5:0.05:1.0) .== 0)   # the cosine would rise again
    @test hann_filter(0.3) == hann_filter(-0.3)
    @test all(hann_filter(r) ≈ cos(π * r)^2 for r in -0.49:0.07:0.49)

    # Hamming is untouched
    @test hamming_filter(0.0) ≈ 1
    @test hamming_filter(0.5) ≈ 0.08
    @test kspace_window_filter(:hamming, 0.3) === hamming_filter(0.3)
    @test kspace_window_filter(:hann, 0.3) === hann_filter(0.3)
end

@testitem "kspace window: Hann takes the Hamming kernel along z" begin
    for n in (2, 3, 4, 5, 8, 13, 16, 21, 31, 35)
        kernel = MRSI.kspace_window_kernel_z(:hann, n)
        @test size(kernel) == (1, 1, n)
        @test kernel == MRSI.kspace_window_kernel_z(:hamming, n) == MRSI.hamming_filter_kernel_z(n)
        k = vec(kernel)
        @test k ≈ [0.54 + 0.46 * cos(2π * (-0.5 + (p - 1) / (n - 1))) for p in 1:n] rtol = 1e-14
        @test k[[1, end]] ≈ [0.08, 0.08]
        isodd(n) && @test k[(n + 1) ÷ 2] == 1
    end
    @test vec(MRSI.kspace_window_kernel_z(:hann, 5)) ≈ [0.08, 0.54, 1, 0.54, 0.08]
end

@testitem "kspace window: :none is 1 everywhere and leaves the data unfiltered, bit for bit" setup = [PlanData] begin
    using MRSITwix
    @test all(MRSI.kspace_window_filter(:none, r) === 1.0 for r in -0.6:0.1:0.6)
    for n in (1, 2, 5, 21)
        @test MRSI.kspace_window_kernel_z(:none, n) == ones(1, 1, n)
    end
    csi = randn(ComplexF32, 3, 3, 5, 4, 2)
    @test MRSI.kspace_window_z!(copy(csi), :none) == csi
    @test MRSI.kspace_window_z!(copy(csi[:, :, :, :, 1]), :none) == csi[:, :, :, :, 1]

    unfiltered = reconstruct(datfile; do_hamming_filter=false, do_hamming_filter_z=false)
    @test reconstruct(datfile; kspace_window=:none) == unfiltered
    @test reconstruct(datfile; kspace_window=:none) != reconstruct(datfile)
end

@testitem "kspace window: the post-transform z filter follows the window" begin
    csi = randn(ComplexF32, 3, 3, 5, 4, 2)
    for window in (:hamming, :hann)
        expected = MRSI.fft_slice_dim(MRSI.ifft_slice_dim(csi) .* MRSI.kspace_window_kernel_z(window, 5))
        @test MRSI.kspace_window_z!(copy(csi), window) ≈ expected
        # the method for arrays that are not 5D
        @test MRSI.kspace_window_z!(copy(csi[:, :, :, :, 1]), window) ≈ expected[:, :, :, :, 1]
    end
    @test MRSI.hamming_filter_z(csi) == MRSI.kspace_window_z!(copy(csi), :hamming)
    @test MRSI.kspace_window_z!(copy(csi), :hann) == MRSI.hamming_filter_z(csi)
    @test MRSI.kspace_window_z!(randn(ComplexF32, 3, 3, 1, 4, 1), :hann) isa Array   # a single partition has no z to filter
end

@testitem "kspace window: an unknown window is rejected" setup = [PlanData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    for bad in (:blackman, :Hann, "hann", nothing)
        @test_throws ArgumentError reconstruction_plan(:online, info; kspace_window=bad)
        @test_throws ArgumentError reconstruction_plan(:deuterium, info; kspace_window=bad)
        @test_throws ArgumentError reconstruct(datfile; kspace_window=bad)
        @test_throws ArgumentError MRSI.kspace_window_filter(bad, 0.1)
        @test_throws ArgumentError MRSI.kspace_window_kernel_z(bad, 5)
    end
    @test_throws r"kspace_window must be :hamming, :hann or :none" reconstruction_plan(:online, info; kspace_window=:blackman)

    @test reconstruction_plan(:online, info).kspace_window == :hamming
    for window in (:hamming, :hann, :none)
        @test reconstruction_plan(:online, info; kspace_window=window).kspace_window == window
    end
end

@testitem "kspace window: Hamming is the default, bit for bit" setup = [PlanData] begin
    using MRSITwix
    @test reconstruct(datfile) == reconstruct(datfile; kspace_window=:hamming)
    @test reconstruct_online(datfile)[:mrsi] == reconstruct_online(datfile; kspace_window=:hamming)[:mrsi]

    hann = reconstruct(datfile; kspace_window=:hann)
    @test hann != reconstruct(datfile)
    @test all(isfinite, hann)
    # no in-plane filter, no window
    unfiltered = reconstruct(datfile; do_hamming_filter=false)
    @test reconstruct(datfile; do_hamming_filter=false, kspace_window=:hann) == unfiltered
end

@testitem "kspace window: the density compensation weights each circle with the chosen window" setup = [CRTLayouts] begin
    # Hann in plane times the Hamming z kernel, written out independently of the library
    hann(r) = 0.5 + 0.5 * cos(2π * r)
    hamming_z(p, n) = n == 1 ? 1.0 : 0.54 + 0.46 * cos(2π * (-0.5 + (p - 1) / (n - 1)))

    for n_part in (1, 5, 31, 35)
        _, circles = crt_layout(NEW_POINTS; n_part)
        @test length(circles) == n_part * length(NEW_POINTS)
        radii = MRSI.radius_normalized.(circles)
        @test maximum(radii) < 0.5   # the outer circle of this layout sits inside the zero of the Hann window
        @test 0 < MRSI.hann_filter(maximum(radii)) < 0.01

        for online in (false, true), c in circles
            factor(; kw...) = MRSI.density_compensation_factor(c; online, kw...)
            base = factor(do_hamming_filter=false, do_hamming_filter_z=false)
            r, z = MRSI.radius_normalized(c), hamming_z(c[:part], n_part)
            @test factor(kspace_window=:hann) ≈ base * hann(r) * z rtol = 1e-13
            @test factor(do_hamming_filter_z=false, kspace_window=:hann) ≈ base * hann(r) rtol = 1e-13
            @test factor(do_hamming_filter=false, kspace_window=:hann) === factor(do_hamming_filter=false)
            # the default and an explicit Hamming window give the same weights
            @test factor() === factor(kspace_window=:hamming)
            @test factor(do_hamming_filter_z=false) ≈ base * MRSI.hamming_filter(r)
            # without a filter the window is irrelevant, and no window is no filter
            @test factor(do_hamming_filter=false, do_hamming_filter_z=false, kspace_window=:hann) === base
            @test factor(kspace_window=:none) === base
        end
    end
    # a 5-partition slab: 0.08 on the outer partitions, the centre unweighted along z
    _, circles = crt_layout(NEW_POINTS; n_part=5)
    c = first(filter(c -> c[:circle] == 1, circles))
    factor(; kw...) = MRSI.density_compensation_factor(c; online=true, kw...)
    @test factor(kspace_window=:hann) / factor(do_hamming_filter=false, do_hamming_filter_z=false) ≈ 0.08 * hann(MRSI.radius_normalized(c))

    # density weighted, as reconstruct_density_weighted calls it: Hann in plane only
    _, circles = crt_layout(NEW_POINTS; n_part=21)
    for c in circles
        factor(; kw...) = MRSI.density_compensation_factor(c; online=true, effective_area=false, do_hamming_filter_z=false, kw...)
        @test factor(kspace_window=:hann) ≈ hann(MRSI.radius_normalized(c)) / c[:n_points_on_circle] rtol = 1e-13
    end
end

@testitem "kspace window: the prescan coil reference is weighted with the chosen window" setup = [PlanData] begin
    using MRSITwix
    online = read_scan_info(datfile)[:mrsi]
    n = online[:n_frequency]
    window_matrix(window) = MRSI.resample_matrix(n, n, MRSI.position_in_plane, (s, m) -> MRSI.kspace_window_filter(window, s / m))
    on_grid = MRSI.MeasurementInfo(Dict(:mrsi => online, :prescan => online))
    native = reconstruct(online; online=true, do_hamming_filter=false, do_hamming_filter_z=false)

    for window in (:none, :hamming, :hann)
        reference = MRSI.prescan_coil_reference(on_grid; online=true, kspace_window=window)
        for t in (1, 2, 50)
            @test reference[:, :, 1, t, 1] ≈ window_matrix(window) * native[:, :, 1, t, 1] * transpose(window_matrix(window)) rtol = 1e-4
        end
    end
    @test MRSI.prescan_coil_reference(on_grid; online=true, kspace_window=:hamming) == MRSI.prescan_coil_reference(on_grid; online=true)
    @test MRSI.prescan_coil_reference(on_grid; online=true, kspace_window=:hann) != MRSI.prescan_coil_reference(on_grid; online=true)

    # along z the crop of a finer prescan weights partition kz = s with the Hamming kernel, for Hann too
    for p_out in (5, 31, 35)
        crop = MRSI.partition_crop(p_out + 4, p_out, vec(MRSI.kspace_window_kernel_z(:hann, p_out)))
        s = -(p_out ÷ 2):(p_out ÷ 2)
        @test [last(crop[p_out ÷ 2 + 3 + k]) for k in s] ≈ 0.54 .+ 0.46 .* cos.(2π .* s ./ (p_out - 1)) rtol = 1e-13
    end
end

@testsnippet PSFProfile begin
    # Real part of the point spread function of the 32 x 32 real trajectory along x, at 0.1 voxel spacing from sub-voxel source shifts, d >= 0, relative to its peak.
    function psf_profile(window)
        info, circles = crt_layout(NEW_POINTS)
        rx, ry = pixels(32)
        iy = findfirst(==(0.5), ry)
        samples = Dict{Int,Float64}()
        for shift in 0:0.1:0.9
            image = crt_image(info, circles, point((0.5 + shift, 0.5)); hamming=true, window)
            for (ix, x) in enumerate(rx)
                samples[round(Int, 10 * (x - 0.5 - shift))] = real(image[ix, iy])
            end
        end
        keys_d = sort(filter(>=(0), collect(keys(samples))))
        return keys_d ./ 10, [samples[k] for k in keys_d] ./ samples[0]
    end

    # Hankel transform of the window over the disc of radius 0.5 cycles per voxel, independent of the library's window functions.
    function continuous_psf(window, d)
        besselj0(x) = (1 + sum(cos(x * sin(t)) for t in range(0, π; length=129)[2:end-1])) / 128
        w = window == :hann ? r -> 0.5 + 0.5cos(2π * r) : r -> 0.54 + 0.46cos(2π * r)
        rs = range(0, 0.5; length=2001)
        psf = [sum(w(r) * besselj0(2π * r * x) * r for r in rs) for x in d]
        return psf ./ psf[1]
    end

    # Main-lobe FWHM and first sidelobe (the lowest point of the first negative lobe), and the largest sidelobe from d_far on (to 12 voxels, inside the FOV), in dB re peak.
    function psf_metrics(d, v; d_far=4)
        i_half = findfirst(<(0.5), v)
        half = d[i_half-1] + (v[i_half-1] - 0.5) / (v[i_half-1] - v[i_half]) * (d[i_half] - d[i_half-1])
        i_zero = findfirst(<(0), v)
        i_back = i_zero - 1 + findfirst(>(0), v[i_zero:end])
        db(x) = 20log10(abs(x))
        return (fwhm=2half, first_sidelobe=db(minimum(v[i_zero:i_back-1])), far_sidelobe=db(maximum(abs, v[d_far.<=d.<=12])))
    end
end

@testitem "kspace window: Hann widens the main lobe, raises the first sidelobe and lowers the far ones" setup = [CRTLayouts, PSFProfile] begin
    d, hamming = psf_profile(:hamming)
    _, hann = psf_profile(:hann)
    m_hamming, m_hann = psf_metrics(d, hamming), psf_metrics(d, hann)
    @info "PSF of the 32 x 32 real trajectory" hamming = m_hamming hann = m_hann

    @test 1.05 < m_hann.fwhm / m_hamming.fwhm < 1.3
    @test m_hann.first_sidelobe > m_hamming.first_sidelobe + 6
    @test m_hann.first_sidelobe < -25
    @test m_hann.far_sidelobe < m_hamming.far_sidelobe - 1.5
    @test psf_metrics(d, hann; d_far=6).far_sidelobe < psf_metrics(d, hamming; d_far=6).far_sidelobe - 4   # the gap grows with the distance

    # the chain reproduces the transform of the window itself, in the main lobe and the first sidelobe
    for (window, measured) in ((:hamming, m_hamming), (:hann, m_hann))
        ideal = psf_metrics(d, continuous_psf(window, d))
        @test measured.fwhm ≈ ideal.fwhm rtol = 0.02
        @test measured.first_sidelobe ≈ ideal.first_sidelobe atol = 3
    end
end
