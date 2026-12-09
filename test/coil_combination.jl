using TestItemRunner

@testsnippet CoilData begin
    using MRSI
    # deterministic, non-symmetric (nx, ny, nz, n_fid, n_cha) test pattern
    coil_data(n_fid) = ComplexF32[cis(0.7i + 1.3j + 0.11k + 0.37f + 0.9c) * (1 + 0.1c)
                                  for i in 1:3, j in 2:3, k in 1:1, f in 1:n_fid, c in 1:4]
end

@testitem "coil_combine returns only the data by default" setup = [CoilData] begin
    data = coil_data(6)
    refscan = coil_data(8)

    combined = MRSI.coil_combine(data, refscan)

    @test combined isa AbstractArray
    @test size(combined) == size(data)[1:4]
end

@testitem "coil_combine is deriving the weights then applying them" setup = [CoilData] begin
    data = coil_data(6)
    refscan = coil_data(8)

    weights = coil_combine_weights(refscan)
    @test size(weights) == (size(data)[1:3]..., 1, size(data, 5))

    # weights derived once can combine a scan with no reference of its own, and
    # take the same code path as coil_combine, so the two agree bit for bit.
    reused = apply_coil_weights_and_combine(data, weights)
    classic = coil_combine(data, refscan)
    @test reused == classic

    # the plain conj(refscan_pt), the array MRSI_Reconstruction.m stores as
    # weights.Data in WaterReference.mat, with no normalisation folded in
    @test weights == conj(refscan[:, :, :, [5], :])

    # the keywords reach the derivation
    @test coil_combine_weights(refscan; combine_method=:phase_only) != weights
    @test coil_combine_weights(refscan; ref_point_for_combine=2) != weights
    @test_throws ArgumentError coil_combine_weights(refscan; combine_method=:nonsense)
end

@testitem "resample_matrix is a Fourier interpolation" begin
    using MRSI, LinearAlgebra
    using MRSI: resample_matrix, position_in_plane
    no_window(s, n) = 1.0
    for n in (8, 9)
        @test resample_matrix(n, n, position_in_plane, no_window) ≈ I atol = 1e-12
    end

    # a signal band-limited to the output grid is interpolated exactly, its band-edge modes included
    pos(n) = position_in_plane.(1:n, n)
    band(p) = sum(cispi(2s * p) * (1 + 0.3s) for s in -4:4)
    @test resample_matrix(24, 8, position_in_plane, no_window) * band.(pos(24)) ≈ band.(pos(8))
    for n_in in (9, 24), s in (-4, 4)
        @test resample_matrix(n_in, 8, position_in_plane, no_window) * cispi.(2s .* pos(n_in)) ≈ cispi.(2s .* pos(8))
    end

    # Hamming-windowed Fourier interpolation matrix: a frequency pair has weight 2, the band edge 2s == n_in weight 1
    ice_window(s, n) = 0.54 + 0.46 * cos(2pi * s / n)
    function ice_resample(n_in, n_out)
        return [(ice_window(0, n_out) + sum((2s == n_in ? 1.0 : 2.0) * ice_window(s, n_out) *
                                           cos(2pi * s * (position_in_plane(o, n_out) - position_in_plane(i, n_in))) for s in 1:n_out÷2; init=0.0)) / n_in
                for o in 1:n_out, i in 1:n_in]
    end
    for (n_in, n_out) in ((8, 8), (9, 9), (24, 8), (24, 9), (32, 16), (90, 36), (128, 32))
        @test resample_matrix(n_in, n_out, position_in_plane, (s, n) -> MRSI.hamming_filter(s / n)) ≈ ice_resample(n_in, n_out) atol = 1e-12
    end
end

@testitem "partition_crop is the Fourier crop along z, weighted by the output grid's own window" begin
    using MRSI
    using MRSI: resample_matrix, partition_crop, fft_slice_dim, hamming_filter_kernel_z
    position_slice(i, n) = (i - (n ÷ 2 + 1)) / n
    kz(p, n) = p - (n ÷ 2 + 1)
    function crop(kz_data, p_in, p_out, kernel)
        cropped = zeros(ComplexF64, p_out)
        for (part, (slice, weight)) in partition_crop(p_in, p_out, kernel)
            cropped[slice] += weight * kz_data[part]
        end
        return fft_slice_dim(cropped; dims=1)
    end
    # Hamming window along z of the frequency pair -+s of an n grid
    ice_window_z(s, n) = n == 1 ? 1.0 : 0.54 + 0.46 * cos(2pi * (-0.5 + (n ÷ 2 + s) / (n - 1)))
    for p_in in (8, 9, 63), p_out in filter(p -> p <= p_in, (1, 3, 5, 7, 9))
        # a signal band-limited to the output partitions comes out exactly
        kz_data = ComplexF64[2abs(kz(p, p_in)) <= p_out ? cis(0.3p) * (1 + 0.2p) : 0 for p in 1:p_in]
        expected = [sum(kz_data[p] * cispi(-2kz(p, p_in) * position_slice(o, p_out)) for p in 1:p_in) for o in 1:p_out]
        @test crop(kz_data, p_in, p_out, ones(p_out)) ≈ expected
        # with the MRSI's z window it equals resampling the reconstructed slices with that window
        kz_data = ComplexF64[cis(0.3p) * (1 + 0.2p) for p in 1:p_in]
        resampled = resample_matrix(p_in, p_out, position_slice, ice_window_z) * fft_slice_dim(kz_data; dims=1)
        kernel = p_out == 1 ? ones(1) : vec(hamming_filter_kernel_z(p_out))
        @test crop(kz_data, p_in, p_out, kernel) ≈ resampled
    end
end

@testitem "the resampled transform is the transform onto the circle's grid, then the resample" begin
    using MRSITwix
    using MRSI
    info = read_scan_info("$(@__DIR__)/data/test.dat")[:mrsi]
    circle = MRSI.sort_into_circles(info)[end]
    n = info[:n_frequency]
    resample = MRSI.resample_matrix(n, n ÷ 2, MRSI.position_in_plane, (s, m) -> MRSI.hamming_filter(s / m))
    kdata = ComplexF32[cis(0.1i + 0.7j) * (1 + 0.01i) for i in 1:circle[:n_points_on_circle], j in 1:3]
    native = MRSI.fourier_transform(kdata, circle, MRSI.GRADIENT_DELAY_US)

    resampled = MRSI.fourier_transform(kdata, circle, MRSI.GRADIENT_DELAY_US, resample)
    @test size(resampled) == (n ÷ 2, n ÷ 2, 3)
    for j in 1:3
        @test resampled[:, :, j] ≈ resample * native[:, :, j] * transpose(resample) rtol = 1e-4
    end
    @test MRSI.fourier_transform(kdata, circle, MRSI.GRADIENT_DELAY_US, nothing) == native
end

@testitem "the prescan coil reference, on the MRSI grid and resampled onto it" setup = [ReadoutCopy] begin
    using MRSITwix
    using MRSI, LinearAlgebra
    file = "$(@__DIR__)/data/test.dat"
    online = read_scan_info(file)[:mrsi]
    @test_throws ArgumentError reconstruct(file; coil_reference=:prescan) # test.dat has no prescan

    n = online[:n_frequency]
    hamming(n_in, n_out) = MRSI.resample_matrix(n_in, n_out, MRSI.position_in_plane, (s, m) -> MRSI.hamming_filter(s / m))
    unfiltered = (; online=true, do_hamming_filter=false, do_hamming_filter_z=false)

    # the scan itself as the prescan: also on the MRSI grid it is reconstructed unfiltered and windowed as the online reconstruction does,
    # in plane separable, not like the circles' radial window
    on_grid = MRSI.MeasurementInfo(Dict(:mrsi => online, :prescan => online))
    native = reconstruct(online; unfiltered...)
    reference = MRSI.prescan_coil_reference(on_grid; online=true)
    @test size(reference) == size(native)
    for t in (1, 2, 50)
        @test reference[:, :, 1, t, 1] ≈ hamming(n, n) * native[:, :, 1, t, 1] * transpose(hamming(n, n)) rtol = 1e-4
    end
    @test MRSI.prescan_coil_reference(on_grid; online=true, do_hamming_filter=false) ≈ native rtol = 1e-4
    @test reference ≈ reconstruct(online; online=true) rtol = 0.15 # the radial window it approximates

    # an MRSI grid of half the size, holding the inner half of the circles
    function subscan(scan, n_frequency, n_circles)
        individual = Dict{Symbol,Any}(scan.individual)
        individual[:n_frequency] = n_frequency
        individual[:headers] = filter(h -> h[:circle] <= n_circles, scan[:headers])
        info = MRSI.ScanInfo(scan.general, individual)
        individual[:radii] = MRSI.read_radii(info, n_circles)
        individual[:max_n_points_on_circle] = MRSI.get_max_points_on_circle(info)
        return info
    end
    coarse = subscan(online, n ÷ 2, n ÷ 4)

    # off the grid: unfiltered on its own grid, resampled with the MRSI's in-plane window, and scaled as the online reconstruction does by
    # ((2 * (n_in / 2) - 1) / (2 * (n_out / 2) - 1))^2, here (15 / 7)^2, which the density compensations give for the online reconstruction's radii
    off_grid = MRSI.MeasurementInfo(Dict(:mrsi => coarse, :prescan => online))
    reference = MRSI.prescan_coil_reference(off_grid; online=true)
    @test size(reference) == (n ÷ 2, n ÷ 2, size(native)[3:end]...)
    for t in (1, 2, 50)
        @test reference[:, :, 1, t, 1] ≈ (15 / 7)^2 * hamming(n, n ÷ 2) * native[:, :, 1, t, 1] * transpose(hamming(n, n ÷ 2)) rtol = 1e-4
    end
    # memory mapped on request, as the reconstruction's own arrays: the request reaches the allocator, which refuses a
    # file for a folder, and a mapped reference equals the one in memory where the folder can back it
    @test_throws ArgumentError MRSI.prescan_coil_reference(off_grid; online=true, mmap=touch(joinpath(mktempdir(), "file")))
    folder = mktempdir()
    if isnothing(MRSI.backing_problem(folder, 0)) # not on a tmpfs
        @test MRSI.prescan_coil_reference(off_grid; online=true, mmap=folder) == reference
    end

    # the scale follows the density compensation actually applied: a prescan whose outer circles hold nothing gives
    # the MRSI grid's own reconstruction of the same circles, up to the leakage of the resample
    inner = MRSI.MeasurementInfo(Dict(:mrsi => coarse, :prescan => subscan(online, n, n ÷ 4)))
    for settings in ((; online=true), (; online=false), (; online=true, effective_area=false), (; do_dens_comp=false))
        plain = (; settings..., do_hamming_filter=false, do_hamming_filter_z=false)
        x = MRSI.prescan_coil_reference(inner; plain...)
        y = reconstruct(coarse; plain...)
        @test norm(x) / norm(y) ≈ 1 rtol = 0.1
        @test abs(dot(x, y)) / (norm(x) * norm(y)) > 0.95
    end

    # without a central partition, in the prescan or in the MRSI, the scale comes from the circles any partition holds
    function moved(scan, n_part, seg) # every readout moved into partition SEG = seg of n_part
        individual = Dict{Symbol,Any}(scan.individual)
        individual[:n_part] = n_part
        individual[:headers] = [changed(h; partition=seg) for h in scan[:headers]]
        return MRSI.ScanInfo(scan.general, individual)
    end
    @test MRSI.inplane_gain(moved(online, 3, 1), 4; online=true) == MRSI.inplane_gain(online, 4; online=true)
    @test_throws ArgumentError MRSI.inplane_gain(online, 0.1) # no circle inside, no scale
    for (prescan, mrsi) in ((moved(online, 3, 1), moved(coarse, 3, 0)), (moved(online, 3, 0), moved(coarse, 3, 1)))
        info = MRSI.MeasurementInfo(Dict(:mrsi => mrsi, :prescan => prescan))
        x = MRSI.prescan_coil_reference(info; online=true)
        @test all(isfinite, x) && norm(x) > 0
        @test MRSI.inplane_gain(mrsi, 4; online=true) / MRSI.inplane_gain(prescan, 4; online=true) ≈ (15 / 7)^2
    end

    # what the online reconstruction refuses: an even number of MRSI partitions, a coarser prescan, a prescan without a second FID point
    even = MRSI.MeasurementInfo(Dict(:mrsi => moved(online, 2, 0), :prescan => moved(online, 2, 0)))
    @test_throws r"even number of partitions \(2\)" MRSI.prescan_coil_reference(even; online=true)
    @test_throws r"coarser" MRSI.prescan_coil_reference(MRSI.MeasurementInfo(Dict(:mrsi => online, :prescan => coarse)); online=true)
    one_point = Dict{Symbol,Any}(online.individual)
    one_point[:n_fid] = 1
    short = MRSI.MeasurementInfo(Dict(:mrsi => online, :prescan => MRSI.ScanInfo(online.general, one_point)))
    @test_throws r"1 FID points" MRSI.prescan_coil_reference(short; online=true)

    # a prescan without a circle in the central partitions would give a reference of zeros, and so zero output
    missing_centre = MRSI.MeasurementInfo(Dict(:mrsi => online, :prescan => moved(online, 5, 2)))
    @test_throws r"holds no circle in the 1 central partitions" MRSI.prescan_coil_reference(missing_centre; online=true)

    # the reconstruction combines with it at FID point 2
    csi = MRSI.reconstruct_repetition(on_grid, 1; coil_reference=:prescan)
    uncombined = MRSI.reconstruct_repetition(on_grid, 1; combine=false)
    @test csi == coil_combine(uncombined, MRSI.prescan_coil_reference(on_grid); ref_point_for_combine=2)

    # without a reference scan the one channel takes the finer prescan too, resampled onto the MRSI grid
    @test isnothing(MRSI.prescan_choice_problem(off_grid))
    csi = MRSI.reconstruct_repetition(off_grid, 1)
    uncombined = MRSI.reconstruct_repetition(off_grid, 1; combine=false)
    @test size(csi)[1:2] == (n ÷ 2, n ÷ 2)
    @test csi == coil_combine(uncombined, MRSI.prescan_coil_reference(off_grid); ref_point_for_combine=2)
end

@testitem "weights taken from a file reproduce the reconstruction's own combination" begin
    using MRSITwix
    using MRSI
    file = "$(@__DIR__)/data/test.dat"

    # MRSI_Reconstruction.m combines at FID point 4, so that is the point to use
    # when the weights are meant to be interchangeable with its WaterReference.mat
    weights = coil_combine_weights(file; ref_point_for_combine=4)
    @test !isnothing(weights)
    @test size(weights, 4) == 1

    # deriving and applying is the same path coil_combine takes, so handing the
    # weights in has to give back exactly what deriving them internally gives
    internal = MRSI.reconstruct(file; ref_point_for_combine=4)
    external = MRSI.reconstruct(file; coil_weights=weights)
    @test internal == external
end

@testitem "coil_combine_weights clamps the reference point to the scan, and says so" setup = [CoilData] begin
    short = coil_data(3)
    clamped = @test_logs (:warn, r"outside the 3 FID points") coil_combine_weights(short; ref_point_for_combine=5)
    @test clamped == coil_combine_weights(short; ref_point_for_combine=3)
    @test_logs coil_combine_weights(coil_data(8); ref_point_for_combine=5)
end

@testitem "channel_mixing_matrix is the mixing the reconstruction applies" begin
    using MRSITwix
    using MRSI
    file = "$(@__DIR__)/data/test.dat"
    mixing = channel_mixing_matrix(file)
    @test MRSI.reconstruct(file; channel_mixing_matrix=mixing) == MRSI.reconstruct(file)
    @test channel_mixing_matrix(file; do_noise_decorrelation=false) != mixing
end
