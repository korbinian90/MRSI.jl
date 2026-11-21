using TestItemRunner

@testitem "reconstruction_gain gives the ratio of two scans of the same FOV" begin
    using MRSITwix
    using MRSI
    import MRSI: sort_into_circles, read_first_kspace_coordinate_normalized, construct_circle_coordinates,
                 density_compensation!, fourier_transform, ScanInfo, read_radii
    info = MRSITwix.read_scan_info("$(@__DIR__)/data/test.dat")[:mrsi]

    # the same acquisition on a coarser matrix: the inner circles of the same FOV
    function coarser(info, n)
        low = ScanInfo(deepcopy(info.general), deepcopy(info.individual))
        low[:n_frequency] = n
        low[:headers] = filter(h -> h[:circle] <= n ÷ 2, low[:headers])
        low[:radii] = read_radii(low)
        return low
    end

    # centre of the image of a unit-density square with smooth edges through the slice
    function centre_value(info; online)
        n, fov = info[:n_frequency], info[:fov_readout]
        edge(k) = 140 * sinc(140 * k) * exp(-2pi^2 * 36 * k^2)
        image = zeros(ComplexF64, n, n)
        for c in sort_into_circles(info, 1)
            k = construct_circle_coordinates(read_first_kspace_coordinate_normalized(c), c[:n_points_on_circle], 0.0 + 0im) .* n ./ fov
            kdata = reshape(ComplexF64.(info[:fov_slice] .* edge.(real.(k)) .* edge.(imag.(k))), :, 1, 1)
            density_compensation!(kdata, c; online)
            image .+= fourier_transform(kdata, c, [0.0im, 0.0im, 0.0im])[:, :, 1, 1]
        end
        return real(sum(image[n÷2:n÷2+1, n÷2:n÷2+1])) / 4
    end

    low = coarser(info, 12)
    for online in (true, false)
        simulated = centre_value(info; online) / centre_value(low; online)
        @test simulated ≈ reconstruction_gain(info; online) / reconstruction_gain(low; online) rtol = 0.005
        # the absolute value only up to the quadrature factor the two share
        @test centre_value(info; online) / reconstruction_gain(info; online) ≈ 1 atol = 0.2
    end
    # with online=true the density compensation and so the gain take the nominal radii
    k = sort(MRSI.circle_radius.(MRSI.circles_by_index(low)))
    k_edge = k[end] + (k[end] - k[end-1]) / 2
    @test reconstruction_gain(info; online=true) / reconstruction_gain(low; online=true) ≈
          MRSI.inplane_gain(info, k_edge; online=true) / MRSI.inplane_gain(low, k_edge; online=true)
    k_nominal = (2MRSI.max_n_circles(info) - 1) / 2 / info[:fov_readout]
    @test reconstruction_gain(info; online=true) ≈ info[:fov_slice] / k_nominal^2
    k_max = maximum(info[:radii]) * info[:n_frequency] / info[:fov_readout]
    @test reconstruction_gain(info) ≈ info[:max_n_points_on_circle] * info[:fov_slice] / k_max^2
end

@testitem "reconstruction_gain takes the z window of kspace_window" begin
    using MRSITwix
    using MRSI
    import MRSI: ScanInfo, kspace_window_kernel_z
    info = MRSITwix.read_scan_info("$(@__DIR__)/data/test.dat")[:mrsi]
    # an even slab, where the window at kz = 0 is below 1
    slab = ScanInfo(deepcopy(info.general), deepcopy(info.individual))
    slab[:n_part] = 4
    unwindowed = reconstruction_gain(slab; do_hamming_filter_z=false)
    for z in (true, :online, :matlab)
        @test reconstruction_gain(slab; do_hamming_filter_z=z) ≈ unwindowed * kspace_window_kernel_z(:hamming, 4)[3]
        @test reconstruction_gain(slab; do_hamming_filter_z=z, kspace_window=:hann) == reconstruction_gain(slab; do_hamming_filter_z=z)
        @test reconstruction_gain(slab; do_hamming_filter_z=z, kspace_window=:none) == unwindowed
    end
    @test kspace_window_kernel_z(:hamming, 4)[3] < 1
end
