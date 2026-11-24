@testsnippet CRTLayouts begin
    using MRSI, Logging

    # Header values of the 16 circles of a 32 x 32 oldADC scan (an early CRT build): ice_param 1..4 and the temporal interleaves.
    const RADIUS_PARAMS = Int16[53 1497 0 -1865; 159 3194 0 -3077; 265 5323 0 -5129; 372 8923 0 9328;
        477 9659 0 1466; 584 1130 0 -2111; 693 519 0 -1026; 799 7413 0 -3799;
        906 2958 0 -3027; 1012 9623 0 -8460; 1119 5562 0 -3575; 1226 3100 0 3935;
        1332 7894 0 -6532; 1439 4288 0 359; 1546 781 0 -4500; 1652 6455 0 -2249]
    const TIS = [fill(1, 6); fill(2, 10)]
    # Points per circle at readout oversampling 2: constant in oldADC, growing with the radius in newADC.
    const OLD_POINTS = fill(240, 16)
    const NEW_POINTS = [90, 90, 90, 90, 90, 90, 90, 96, 120, 120, 144, 160, 160, 180, 240, 240]

    # One scan with the given points per circle and the radii and interleaves above in each of n_part partitions, without measurement data.
    function crt_layout(points; n_part=1)
        headers = MRSI.ScanHeaderVD[]
        for p in 1:n_part, (i, n) in enumerate(points), ti in 1:TIS[i]
            dims = zeros(Int, 16)
            dims[Int(MRSI.LIN)], dims[Int(MRSI.IDB)], dims[Int(MRSI.SEG)] = i, ti, p - n_part ÷ 2
            dims[Int(MRSI.REP)] = dims[Int(MRSI.SET)] = dims[Int(MRSI.IDA)] = 1
            ice = zeros(Int16, 24)
            ice[1:4] = RADIUS_PARAMS[i, :]
            ice[6] = n ÷ 2
            push!(headers, MRSI.ScanHeaderVD(0, :ONLINE, dims, ice, (0, 0)))
        end
        general = Dict{Symbol,Any}(:oversampling_factor => 2.0, :fov_readout => 220.0, :n_frequency => 32, :n_part => n_part, :dwelltime => 360_000.0)
        info = MRSI.ScanInfo(general, Dict{Symbol,Any}(:headers => headers, :n_fid => 144))
        info[:radii] = MRSI.read_radii(info)
        info[:max_n_points_on_circle] = MRSI.get_max_points_on_circle(info)
        circles = Logging.with_logger(Logging.NullLogger()) do
            sort(MRSI.sort_into_circles(info); by=c -> (c[:part], c[:circle]))
        end
        return info, circles
    end

    # Analytic k-space signals (k in cycles per voxel) of a Gaussian blob, a uniform disc and a point source at c, in voxels.
    shift(c, k) = cis(-2π * (c[1] * real(k) + c[2] * imag(k)))
    gauss(sigma, c) = k -> 2π * sigma^2 * exp(-2π^2 * sigma^2 * abs2(k)) * shift(c, k)
    point(c) = k -> shift(c, k)
    besselj1(x) = sum(cos(t - x * sin(t)) for t in range(0, π; length=129)[2:end-1]) / 128
    disc(radius, c) = k -> (x = 2π * radius * abs(k); π * radius^2 * (x < 1e-9 ? 1 : 2besselj1(x) / x) * shift(c, k))

    # The chain from density_compensation! on, with the measured data replaced by the signal; `drop` removes one weight term.
    function crt_image(info, circles, signal; ice=false, hamming=false, window=:hamming, delays=MRSI.NO_GRADIENT_DELAY_US, drop=:none)
        n = info[:n_frequency]
        csi = zeros(ComplexF64, n, n, 1, 1, 1)
        MRSI.accumulate_into_grid!(csi, [c[:part] for c in circles], circles; desc="") do c
            kdata = reshape(ComplexF64.(signal.(MRSI.construct_circle_coordinates(c, delays))), :, 1, 1)
            kdata .= conj.(kdata)
            MRSI.density_compensation!(kdata, c; do_hamming_filter=hamming, do_hamming_filter_z=false, kspace_window=window, ice, effective_area=(drop != :area))
            drop == :points && (kdata .*= ice ? c[:n_points_on_circle] : c[:n_points_on_circle] / c[:max_n_points_on_circle])
            MRSI.fourier_transform(kdata, c, delays)
        end
        MRSI.fft_slice_dim!(csi)
        return csi[:, :, 1, 1, 1] .* (maximum(info[:radii])^2 / (ice ? 1 : info[:max_n_points_on_circle]))
    end

    pixels(n) = (collect((n / 2 - 0.5):-1:-(n / 2 - 0.5)), collect(-(n / 2 - 0.5):(n / 2 - 0.5)))
    const BLOB = (sigma=2.0, center=(-3.5, 2.5))
    function blob_error(info, circles; kw...)
        rx, ry = pixels(info[:n_frequency])
        img = crt_image(info, circles, gauss(BLOB.sigma, BLOB.center); kw...)
        truth = [exp(-((x - BLOB.center[1])^2 + (y - BLOB.center[2])^2) / (2 * BLOB.sigma^2)) for x in rx, y in ry]
        central = [hypot(x, y) <= 12 for x in rx, y in ry]
        return maximum(abs.(real.(img) .- truth)[central])
    end
end

@testitem "density compensation: the oldADC and newADC layouts sample every circle densely enough" setup = [CRTLayouts] begin
    @test allequal(OLD_POINTS)
    @test issorted(NEW_POINTS) && first(NEW_POINTS) < last(NEW_POINTS)
    for points in (OLD_POINTS, NEW_POINTS)
        info, circles = crt_layout(points)
        @test [c[:n_points_on_circle] for c in circles] == points
        # no azimuthal aliasing inside the grid corners: more points than 2π r times the half diagonal in voxels
        @test all(points .> 2π .* info[:radii] .* (32 / sqrt(2)))
    end
end

@testitem "density compensation: amplitude against analytic objects, constant and growing points per circle" setup = [CRTLayouts] begin
    for points in (OLD_POINTS, NEW_POINTS), ice in (false, true)
        info, circles = crt_layout(points)
        # a smooth blob is off by at most about 1.3 % (the missing centre ring biases it by about 0.8 %)
        @test blob_error(info, circles; ice) < 0.02
        # a point source peaks at the k-space area the rings cover, up to the outer ring plus half a spacing
        rx, ry = pixels(32)
        r = info[:radii]
        kc = ice ? r[end] * 2 * 16 / (2 * 16 - 1) : r[end] + (r[end] - r[end-1]) / 2
        p = crt_image(info, circles, point((5.5, -7.5)); ice)
        @test real(p[findfirst(==(5.5), rx), findfirst(==(-7.5), ry)]) ≈ π * kc^2 rtol = 0.005
    end
end

@testitem "density compensation: the image does not depend on the points per circle" setup = [CRTLayouts] begin
    old, old_circles = crt_layout(OLD_POINTS)
    new, new_circles = crt_layout(NEW_POINTS)
    signals = (gauss(BLOB.sigma, BLOB.center), point((5.5, -7.5)), disc(8.0, (0.0, 0.0)))
    for ice in (false, true), hamming in (false, true), delays in (MRSI.NO_GRADIENT_DELAY_US, MRSI.GRADIENT_DELAY_US), signal in signals
        a = crt_image(old, old_circles, signal; ice, hamming, delays)
        b = crt_image(new, new_circles, signal; ice, hamming, delays)
        @test maximum(abs.(a .- b)) < 1e-9
    end
end

@testitem "density compensation: a dropped weight term is caught where the points vary" setup = [CRTLayouts] begin
    old, old_circles = crt_layout(OLD_POINTS)
    new, new_circles = crt_layout(NEW_POINTS)
    blob = gauss(BLOB.sigma, BLOB.center)

    # the 1/n_points term: wrong amplitude and sidelobes where the points differ per circle
    @test blob_error(new, new_circles; drop=:points) > 0.3
    @test blob_error(new, new_circles; ice=true, drop=:points) > 0.3
    # on a constant layout it changes nothing in the default mode and only the scale in ICE mode
    @test crt_image(old, old_circles, blob; drop=:points) ≈ crt_image(old, old_circles, blob) atol = 1e-12
    @test crt_image(old, old_circles, blob; ice=true, drop=:points) ≈ 240 .* crt_image(old, old_circles, blob; ice=true) rtol = 1e-9

    # the ring area term matters in both layouts
    for (info, circles) in ((old, old_circles), (new, new_circles))
        @test blob_error(info, circles; drop=:area) > 1
    end
end
