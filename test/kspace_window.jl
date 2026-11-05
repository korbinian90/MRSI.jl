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

@testitem "kspace window: the Hann z kernel is symmetric and gives no partition weight 0" begin
    for n in (2, 3, 4, 5, 8, 13, 16)
        kernel = MRSI.kspace_window_kernel_z(:hann, n)
        @test size(kernel) == (1, 1, n)
        k = vec(kernel)
        @test k ≈ reverse(k)
        @test all(>(0), k)
        @test k ≈ [cos(π * (i - (n + 1) / 2) / n)^2 for i in 1:n]   # the zero is half a partition beyond the outer ones
        isodd(n) && @test k[(n + 1) ÷ 2] == 1
        @test MRSI.kspace_window_kernel_z(:hamming, n) == MRSI.hamming_filter_kernel_z(n)
    end
    @test vec(MRSI.hamming_filter_kernel_z(5))[[1, end]] ≈ [0.08, 0.08]
end

@testitem "kspace window: :none is 1 everywhere and leaves the data unfiltered, bit for bit" setup = [PlanData] begin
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
    @test MRSI.kspace_window_z!(copy(csi), :hann) != MRSI.hamming_filter_z(csi)
    @test MRSI.kspace_window_z!(randn(ComplexF32, 3, 3, 1, 4, 1), :hann) isa Array   # a single partition has no z to filter
end

@testitem "kspace window: an unknown window is rejected" setup = [PlanData] begin
    info = read_scan_info(datfile)
    for bad in (:blackman, :Hann, "hann", nothing)
        @test_throws ArgumentError reconstruction_plan(:ice, info; kspace_window=bad)
        @test_throws ArgumentError reconstruction_plan(:deuterium, info; kspace_window=bad)
        @test_throws ArgumentError reconstruct(datfile; kspace_window=bad)
        @test_throws ArgumentError MRSI.kspace_window_filter(bad, 0.1)
        @test_throws ArgumentError MRSI.kspace_window_kernel_z(bad, 5)
    end
    @test_throws r"kspace_window must be :hamming, :hann or :none" reconstruction_plan(:ice, info; kspace_window=:blackman)

    @test reconstruction_plan(:ice, info).kspace_window == :hamming
    for window in (:hamming, :hann, :none)
        @test reconstruction_plan(:ice, info; kspace_window=window).kspace_window == window
    end
end

@testitem "kspace window: Hamming is the default, bit for bit" setup = [PlanData] begin
    @test reconstruct(datfile) == reconstruct(datfile; kspace_window=:hamming)
    @test reconstruct_like_ICE(datfile)[:ONLINE] == reconstruct_like_ICE(datfile; kspace_window=:hamming)[:ONLINE]

    hann = reconstruct(datfile; kspace_window=:hann)
    @test hann != reconstruct(datfile)
    @test all(isfinite, hann)
    # no in-plane filter, no window
    unfiltered = reconstruct(datfile; do_hamming_filter=false)
    @test reconstruct(datfile; do_hamming_filter=false, kspace_window=:hann) == unfiltered
end

@testitem "kspace window: the density compensation weights each circle with the chosen window" setup = [CRTLayouts] begin
    n_part = 5
    _, circles = crt_layout(NEW_POINTS; n_part)
    @test length(circles) == n_part * length(NEW_POINTS)
    radii = MRSI.radius_normalized.(circles)
    @test maximum(radii) < 0.5   # the outer circle of this layout sits inside the zero of the Hann window
    @test 0 < MRSI.hann_filter(maximum(radii)) < 0.01

    for ice in (false, true), c in circles
        factor(; kw...) = MRSI.density_compensation_factor(c; ice, kw...)
        base = factor(do_hamming_filter=false, do_hamming_filter_z=false)
        r, z = MRSI.radius_normalized(c), MRSI.kspace_window_kernel_z(:hann, n_part)[c[:part]]
        @test factor(do_hamming_filter_z=false, kspace_window=:hann) ≈ base * MRSI.hann_filter(r)
        @test factor(do_hamming_filter=false, kspace_window=:hann) ≈ base * z
        @test factor(kspace_window=:hann) ≈ base * MRSI.hann_filter(r) * z
        # the default and an explicit Hamming window give the same weights
        @test factor() === factor(kspace_window=:hamming)
        @test factor(do_hamming_filter_z=false) ≈ base * MRSI.hamming_filter(r)
        # without a filter the window is irrelevant, and no window is no filter
        @test factor(do_hamming_filter=false, do_hamming_filter_z=false, kspace_window=:hann) === base
        @test factor(kspace_window=:none) === base
    end
end

@testitem "kspace window: the prescan coil reference is weighted with the chosen window" setup = [PlanData] begin
    online = read_scan_info(datfile)[:ONLINE]
    n = online[:n_frequency]
    window_matrix(window) = MRSI.resample_matrix(n, n, MRSI.position_in_plane, (s, m) -> MRSI.kspace_window_filter(window, s / m))
    on_grid = MRSI.MeasurementInfo(Dict(:ONLINE => online, :PATREFANDIMASCAN => online))
    native = reconstruct(online; ice=true, do_hamming_filter=false, do_hamming_filter_z=false)

    for window in (:none, :hamming, :hann)
        reference = MRSI.prescan_coil_reference(on_grid; ice=true, kspace_window=window)
        for t in (1, 2, 50)
            @test reference[:, :, 1, t, 1] ≈ window_matrix(window) * native[:, :, 1, t, 1] * transpose(window_matrix(window)) rtol = 1e-4
        end
    end
    @test MRSI.prescan_coil_reference(on_grid; ice=true, kspace_window=:hamming) == MRSI.prescan_coil_reference(on_grid; ice=true)
    @test MRSI.prescan_coil_reference(on_grid; ice=true, kspace_window=:hann) != MRSI.prescan_coil_reference(on_grid; ice=true)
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
