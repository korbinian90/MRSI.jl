using TestItemRunner

@testsnippet DWHeaders begin
    using MRSI
    # Minimal ScanHeaderVD carrying only what the density-weighted code reads:
    # the circle index (LIN), the partition slot (SEG), the repetition, and the kz
    # split-integer triple.
    function dw_header(; circle=1, z=0.0, rep=1, ave=1, seg=0)
        dims = zeros(Int, 16)
        dims[Int(MRSI.LIN)] = circle
        dims[Int(MRSI.REP)] = rep
        dims[Int(MRSI.IDB)] = 1   # TI
        dims[Int(MRSI.SET)] = ave # average
        dims[Int(MRSI.SEG)] = seg + 1 # h[:SEG] = dims[SEG] - 1
        ice = zeros(Int16, 24)
        ice[10] = z < 0 ? 1 : 0
        ice[11] = Int16(floor(abs(z)))
        ice[12] = Int16(round((abs(z) - floor(abs(z))) * 10_000))
        return MRSI.ScanHeaderVD(0, :ONLINE, dims, ice, (0, 0))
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

@testitem "density weighted: detection" setup = [DWHeaders] begin
    using MRSI
    slab(headers) = MRSI.ScanInfo(Dict{Symbol,Any}(), Dict{Symbol,Any}(:headers => headers, :n_part => 21))
    equidist = [dw_header(z=z, seg=s) for s in -10:10 for z in (0.0, 0.0078)]
    equidist_averages = [dw_header(z=Float64(ave), ave=ave, seg=s) for s in -10:10 for ave in 1:12]
    equidist_slices = [dw_header(z=Float64(s), seg=s) for s in -10:10]
    # an equidistant 3T sequence left piecewise constant non-integer values in the field
    equidist_kz_values = [dw_header(z=-5.7209 + (s > 0) * 0.5252, seg=s) for s in -10:10]
    weighted = [dw_header(z=-10.4897 + 20.4897 * (s + 15) / 30, seg=s) for s in -15:15]
    @test !MRSI.is_density_weighted(slab(equidist))
    @test !MRSI.is_density_weighted(slab(equidist_averages))
    @test !MRSI.is_density_weighted(slab(equidist_slices))
    @test !MRSI.is_density_weighted(slab(equidist_kz_values))
    @test MRSI.is_density_weighted(slab(weighted))
    @test MRSI.n_partitions_acquired(slab(weighted)) == 31
end

@testitem "density weighted: the protocol circle count decides when it is set" setup = [DWHeaders] begin
    using MRSI
    weighted = [dw_header(z=-10.4897 + 20.4897 * (s + 15) / 30, seg=s) for s in -15:15]
    equidist = [dw_header(z=z, seg=s) for s in -10:10 for z in (0.0, 0.0078)]
    protocol(n_circles, headers=weighted) = MRSI.ScanInfo(Dict{Symbol,Any}(:wipMemBlock_alFree_1 => n_circles),
                                                          Dict{Symbol,Any}(:n_frequency => 22, :n_part => 21, :headers => headers))
    @test MRSI.is_density_weighted(protocol(31))
    @test !MRSI.is_density_weighted(protocol(11))
    @test MRSI.is_density_weighted(protocol(nothing))   # unset: the headers decide
    # zero circles is no circle count either, so the headers decide
    @test !MRSI.is_density_weighted(protocol(0, equidist))
    @test MRSI.is_density_weighted(protocol(0))

    # ASCCONV omits unset entries; the parser's padding must not read as a circle count
    prot = Dict()
    MRSI.parse_ascconv!(prot, "sWipMemBlock.alFree[1] = 252\n")
    twix = Dict("MeasYaps" => prot)
    @test isnothing(MRSI.wip_mem_block_free(twix, 1))
    @test MRSI.wip_mem_block_free(twix, 2) == 252
    @test isnothing(MRSI.wip_mem_block_free(twix, 59))
    @test isnothing(MRSI.wip_mem_block_free(Dict("MeasYaps" => Dict()), 1))
end

@testitem "density weighted: values in the kz field alone are not density weighting" begin
    using MRSI
    # equidistant multi-average scans were reconstructed as density weighted because
    # of what their sequence left in ice_param[10..12]
    scan = read_scan_info("$(@__DIR__)/data/test.dat")[:ONLINE]
    with_kz(kz_field) = begin
        heads = deepcopy(scan[:headers])
        for (i, h) in enumerate(heads)
            h.ice_param[10:12] .= kz_field(i)
        end
        MRSI.ScanInfo(scan.general, merge(scan.individual, Dict(:headers => heads)))
    end
    without_protocol(info) = MRSI.ScanInfo(delete!(copy(info.general), :wipMemBlock_alFree_1), info.individual)

    counters = with_kz(i -> Int16[0, mod1(i, 12), 0])
    non_integer = with_kz(i -> Int16[1, 5, isodd(i) ? 7209 : 1957])   # kz -5.7209 and -5.1957
    @test scan[:wipMemBlock_alFree_1] == scan[:n_frequency] ÷ 2
    for info in (counters, non_integer)
        @test !MRSI.is_density_weighted(info)
        @test !MRSI.is_density_weighted(without_protocol(info))
    end

    # more partition slots than the protocol's partitions is density weighting
    slots = deepcopy(scan[:headers])
    for (i, h) in enumerate(slots)
        h.dims[MRSI.SEG] = mod(i, scan[:n_part] + 2) + 1
    end
    more_slots = MRSI.ScanInfo(scan.general, merge(scan.individual, Dict(:headers => slots)))
    @test MRSI.n_partitions_acquired(more_slots) == scan[:n_part] + 2
    @test MRSI.is_density_weighted(without_protocol(more_slots))
    @test !MRSI.is_density_weighted(more_slots)   # the protocol still decides when it is set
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

@testitem "density weighted: n_fid precedence" begin
    using MRSI
    protocol = MRSI.ScanInfo(Dict{Symbol,Any}(), Dict{Symbol,Any}(:n_fid => 96))
    unset = MRSI.ScanInfo(Dict{Symbol,Any}(), Dict{Symbol,Any}(:n_fid => 0))
    @test MRSI.determine_n_fid(protocol, nothing) == 96
    @test MRSI.determine_n_fid(protocol, 42) == 42   # explicit argument wins
    @test MRSI.determine_n_fid(unset, 66) == 66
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
    MRSI.density_compensation!(with_area, info; do_hamming_filter=false, do_hamming_filter_z=false, ice=true)
    MRSI.density_compensation!(without_area, info; do_hamming_filter=false, do_hamming_filter_z=false, ice=true, effective_area=false)

    # skipping the effective area leaves only the 1/n_points_on_circle normalisation,
    # which is exactly what ICE applies for a density-weighted scan
    @test all(without_area .≈ 1 / 526)
    @test !all(with_area .≈ 1 / 526)
end
