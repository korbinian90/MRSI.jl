using TestItemRunner

@testsnippet DWHeaders begin
    using MRSI
    # Minimal readout carrying only what the density-weighted code reads: the circle,
    # the partition, the repetition, and the kz split-integer triple.
    function dw_header(; circle=1, z=0.0, rep=1, ave=1, seg=0)
        kz = (z < 0 ? 1 : 0, floor(Int, abs(z)), round(Int, (abs(z) - floor(abs(z))) * 10_000))
        return MRSI.Readout(; circle, repetition=rep, average=ave, partition=seg, kz)
    end
    dw_info(headers) = MRSI.ScanInfo(Dict{Symbol,Any}(), Dict{Symbol,Any}(:headers => headers))
end

@testitem "density weighted: kz decoding" setup = [DWHeaders] begin
    using MRSI
    # sign / pre-decimal / post-decimal split, mirroring the in-plane kx/ky convention
    @test MRSI.read_z_density_weighted(dw_header(z=0.0)) ≈ 0.0
    @test MRSI.read_z_density_weighted(dw_header(z=10.4897)) ≈ 10.4897
    @test MRSI.read_z_density_weighted(dw_header(z=-10.4897)) ≈ -10.4897
    @test MRSI.read_z_density_weighted(dw_header(z=-0.0433)) ≈ -0.0433
end

@testitem "density weighted: the protocol's Density selection decides" begin
    using MRSI
    protocol(selection, n_circles) = MRSI.ScanInfo(
        Dict{Symbol,Any}(:density_selection => selection, :protocol_n_circles => n_circles),
        Dict{Symbol,Any}(:n_frequency => 22, :n_part => 21))
    @test MRSI.is_density_weighted(protocol(0, 31))
    @test !MRSI.is_density_weighted(protocol(1, 11))

    # the circle count has to agree: half the grid exactly when equidistant
    @test_throws ErrorException MRSI.is_density_weighted(protocol(1, 31))
    @test_throws ErrorException MRSI.is_density_weighted(protocol(1, nothing))
    @test_throws ErrorException MRSI.is_density_weighted(protocol(0, 11))
    # anything else is no selection
    @test_throws ErrorException MRSI.is_density_weighted(protocol(20, 11))
end

@testitem "density weighted: the Density selection of the raw protocol" begin
    using MRSITwix
    using MRSI
    # byte 1 of alFree[4] is another selection
    selection(value) = MRSITwix.density_selection(Dict("MeasYaps" => Dict("sWipMemBlock" => Dict("alFree" => [Dict(), Dict(), Dict(), Dict(), value]))))
    @test selection(65792) == 0
    @test selection(769) == 1
    @test selection(20) == 20
    # the protocol text omits zero entries, so an absent one is weighted
    @test selection(Dict()) == 0
    @test MRSITwix.density_selection(Dict("MeasYaps" => Dict())) == 0

    # ASCCONV omits unset entries; the parser's padding must not read as a circle count
    prot = Dict()
    MRSITwix.parse_ascconv!(prot, "sWipMemBlock.alFree[1] = 252\n")
    twix = Dict("MeasYaps" => prot)
    @test isnothing(MRSITwix.wip_mem_block_free(twix, 1))
    @test MRSITwix.wip_mem_block_free(twix, 2) == 252
    @test isnothing(MRSITwix.wip_mem_block_free(twix, 59))
    @test isnothing(MRSITwix.wip_mem_block_free(Dict("MeasYaps" => Dict()), 1))
end

@testitem "density weighted: values in the kz field alone are not density weighting" setup = [ReadoutCopy] begin
    using MRSITwix
    using MRSI
    # equidistant multi-average scans were reconstructed as density weighted because
    # of what their sequence left in the kz field
    scan = read_scan_info("$(@__DIR__)/data/test.dat")[:mrsi]
    with_kz(kz_field) = begin
        heads = [changed(h; kz=kz_field(i)) for (i, h) in enumerate(scan[:headers])]
        MRSI.ScanInfo(scan.general, merge(scan.individual, Dict(:headers => heads)))
    end

    counters = with_kz(i -> (0, mod1(i, 12), 0))
    non_integer = with_kz(i -> (1, 5, isodd(i) ? 7209 : 1957))   # kz -5.7209 and -5.1957
    @test scan[:density_selection] == 1
    for info in (counters, non_integer)
        @test !MRSI.is_density_weighted(info)
    end
end

@testitem "density weighted: dft_z matches the uniform slice FFT" begin
    using MRSI
    for n_slices in (8, 21)
        # deterministic, non-symmetric test pattern (no Random dependency)
        data = ComplexF32[cis(0.7i + 1.3j + 0.11k + 0.37f) * (1 + 0.1i)
                          for i in 1:3, j in 1:2, k in 1:n_slices, f in 1:4, _ in 1:1]
        kz = (1:n_slices) .- MRSI.slice_center(n_slices)  # uniform, centred: what fft_slice_dim assumes
        reference = copy(data)
        MRSI.fft_slice_dim!(reference)
        @test MRSI.dft_z(data, kz, n_slices) ≈ reference rtol = 1e-4
    end
end

@testitem "density weighted: dft_z of a single centre sample is flat" begin
    using MRSI
    data = ones(ComplexF32, 2, 2, 1, 1, 1)
    image = MRSI.dft_z(data, [0.0], 5)
    @test size(image) == (2, 2, 5, 1, 1)
    @test all(≈(1), image)
end

@testitem "density weighted: dft_z shifts with a linear phase" begin
    using MRSI
    # A sample at kz=1 must produce exp(-2pi i z / n) across the slices.
    n = 6
    data = ones(ComplexF32, 1, 1, 1, 1, 1)
    image = MRSI.dft_z(data, [1.0], n)[1, 1, :, 1, 1]
    expected = [cis(-2pi * (s - MRSI.slice_center(n)) / n) for s in 1:n]
    @test image ≈ expected rtol = 1e-5
end

@testitem "density weighted: z weights" begin
    using MRSI
    kz = [-4.0, -1.0, -0.5, 0.5, 1.0, 4.0]
    @test MRSI.z_density_weights(kz, :none) == ones(length(kz))
    w = MRSI.z_density_weights(kz, :voronoi)
    @test length(w) == length(kz)
    @test sum(w) ≈ length(kz)          # normalised to mean 1
    @test w[1] > w[3]                  # sparse outer samples get more weight
    @test issorted(w[1:3], rev=true)
    @test_throws ErrorException MRSI.z_density_weights(kz, :hamming)
end

@testitem "density weighted: sorting groups by kz" setup = [DWHeaders] begin
    using MRSI
    heads = [dw_header(; circle, z, rep=1) for z in (-1.5, 0.25, 3.0) for circle in 1:2]
    push!(heads, dw_header(circle=1, z=0.25, rep=2))          # other repetition, ignored
    info = dw_info(heads)
    kz, groups = MRSI.sort_into_density_weighted_circles(info, 1)
    @test kz ≈ [-1.5, 0.25, 3.0]
    @test length.(groups) == [2, 2, 2]
    @test MRSI.n_circles_acquired(info) == 2
end

@testitem "density weighted: density compensation can skip the effective area" setup = [DWHeaders] begin
    using MRSI
    # info exposing what density_compensation! reads
    info = MRSI.ScanInfo(Dict{Symbol,Any}(), Dict{Symbol,Any}(
        :circle => 2, :n_part => 1, :n_frequency => 22, :fov_readout => 200.0,
        :n_points_on_circle => 526, :max_n_points_on_circle => 526,
        :radii => [0.1, 0.2, 0.3], :headers => [dw_header()]))

    with_area = ones(ComplexF32, 4)
    without_area = ones(ComplexF32, 4)
    MRSI.density_compensation!(with_area, info; do_hamming_filter=false, do_hamming_filter_z=false, online=true)
    MRSI.density_compensation!(without_area, info; do_hamming_filter=false, do_hamming_filter_z=false, online=true, effective_area=false)

    # skipping the effective area leaves only the 1/n_points_on_circle normalisation,
    # which is exactly what the online reconstruction applies for a density-weighted scan
    @test all(without_area .≈ 1 / 526)
    @test !all(with_area .≈ 1 / 526)
end

@testitem "density weighted: rejects an unknown fov_shift_rotation" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = MRSITwix.read_scan_info(file)[:mrsi]
    # test.dat is not density weighted, but the check runs first
    @test_throws ArgumentError MRSI.reconstruct_density_weighted(info; fov_shift_rotation=:bogus)
end

@testitem "density weighted: reconstruct_online transforms along z by the measured kz" setup = [KSpaceWindowSlot] begin
    weighted = changed(; protocol_n_circles=9, density_selection=0)
    csi = reconstruct_online(weighted; combine=false)[:mrsi][1]
    @test size(csi, 3) == weighted[:mrsi][:n_part]
    @test csi != reconstruct_online(weighted; combine=false, density_weighted=false)[:mrsi][1]
end
