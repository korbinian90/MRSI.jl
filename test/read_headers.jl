using TestItemRunner
@testitem "read_headers" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = read_scan_info(file)[:mrsi]
    headers = info[:headers]


    @test length(headers) == 96 # n_adcs in scan
    @test info[:n_fid] == 144
    @test headers[1] isa MRSI.Readout

    @test MRSI.max_n_circles(info) == 8
    @test info[:position] == [4.0, 10.0, 17.0]
end

@testitem "old header layout detection" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = read_scan_info(file)[:mrsi]
    headers = MRSITwix.read_scan_headers(file)[:mrsi]

    # The bundled dat uses the newer layout, so :auto must leave it alone.
    @test MRSITwix.uses_old_headers(:auto, headers, info) == false
    @test maximum(h -> h[:circle], headers) <= MRSI.max_n_circles(info)

    # An explicit setting short-circuits detection in both directions.
    @test MRSITwix.uses_old_headers(true, headers, info) == true
    @test MRSITwix.uses_old_headers(false, headers, info) == false

    # A counter past max_n_circles is not on its own the old layout: the bundled dat
    # is 2D, where there is no slab for a slab-wide counter to run across. The next
    # testitem covers what does and does not qualify.
    over = deepcopy(headers)
    over[1].dims[MRSITwix.LIN] = MRSI.max_n_circles(info) + 1
    @test MRSITwix.uses_old_headers(:auto, over, info) == false

    @test MRSITwix.uses_old_headers(:auto, MRSITwix.ScanHeaderVD[], info) == false
end


@testitem "old header layout: what the counter alone gets wrong" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    base = read_scan_info(file)[:mrsi]
    raw = MRSITwix.read_scan_headers(file)[:mrsi]

    # variants of the same headers, so only the property under test differs
    function variant(; n_part, over_bound=true, seg_constant=true)
        hs = deepcopy(raw)
        info = MRSI.ScanInfo(base.general, merge(base.individual, Dict(:headers => hs, :n_part => n_part)))
        bound = MRSI.max_n_circles(info)
        for (i, h) in enumerate(hs)
            h.dims[MRSITwix.LIN] = over_bound ? bound + i : 1
            h.dims[MRSITwix.SEG] = seg_constant ? 0 : i
        end
        return hs, info
    end

    # the real thing: a slab, a counter past the per-partition bound, SEG unused
    hs, info = variant(n_part=13)
    @test MRSITwix.uses_old_headers(:auto, hs, info) == true

    # a scan whose circle count simply is not the nominal one still writes SEG.
    # This is the density-weighted acquisition and the 3D prescan.
    hs, info = variant(n_part=13, seg_constant=false)
    @test MRSITwix.uses_old_headers(:auto, hs, info) == false

    # 2D has no slab for a slab-wide counter to run across, and SEG is constant
    # there whatever the layout, so the SEG test cannot speak for it
    hs, info = variant(n_part=1)
    @test MRSITwix.uses_old_headers(:auto, hs, info) == false

    # and a counter inside the bound is the current layout regardless
    hs, info = variant(n_part=13, over_bound=false)
    @test MRSITwix.uses_old_headers(:auto, hs, info) == false

    # an explicit setting still short-circuits all of it
    hs, info = variant(n_part=1)
    @test MRSITwix.uses_old_headers(true, hs, info) == true
    @test MRSITwix.uses_old_headers(false, hs, info) == false
end

@testitem "old header layout: the setting reaches the DMI path, and is recorded" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"

    # reconstruct_deuterium used to drop its keywords before read_scan_info, so
    # old_headers was accepted and silently ignored
    @test isempty(read_scan_info(file; old_headers=false)[:mrsi][:old_headers_applied])
    @test length(read_scan_info(file; old_headers=true)[:mrsi][:old_headers_applied]) == 1
    @test isempty(read_scan_info(file)[:mrsi][:old_headers_applied])

    # the noise scan is left alone whatever the setting
    info = read_scan_info(file; old_headers=true)
    haskey(info, :noise) && @test isempty(info[:noise][:old_headers_applied])
end

@testsnippet OldBuildHeaders begin
    using MRSITwix
    using MRSI
    # One 2D scan carrying only the header and protocol values the build fixes read:
    # `n_circles` circles of `n_adcs` ADCs of `samples` samples each. Dwell times in ns.
    function old_build_scan(; type=:mrsi, n_circles=2, n_adcs=20, samples=3780, points=90, idc=0,
            os=1.0, n_fid=840, dwelltime=360_000.0, adc_dwell=4000, acquisition_ms=302,
            sequence="%CustomerSeq%\\csi_fid_ViennaCrt")
        headers = MRSITwix.ScanHeaderVD[]
        for circle in 1:n_circles, adc in 1:n_adcs
            dims = zeros(Int, 16)
            dims[Int(MRSITwix.COL)] = samples
            dims[Int(MRSITwix.LIN)] = circle
            dims[Int(MRSITwix.SEG)] = 1
            dims[Int(MRSITwix.REP)] = 1
            dims[Int(MRSITwix.IDA)] = adc
            dims[Int(MRSITwix.IDB)] = 1
            dims[Int(MRSITwix.IDC)] = idc + 1
            online = zeros(Int16, 24)
            online[6] = points
            push!(headers, MRSITwix.ScanHeaderVD(0, type, dims, online, (0, 0)))
        end
        general = Dict{Symbol,Any}(:oversampling_factor => os, :wipMemBlock_alFree_59 => adc_dwell,
            :wipMemBlock_alFree_2 => acquisition_ms, :sequence_file_name => sequence,
            :density_selection => 1, :protocol_n_circles => n_circles)
        individual = Dict{Symbol,Any}(:headers => headers, :n_fid => n_fid, :dwelltime => dwelltime,
            :n_part => 1, :n_frequency => 2n_circles)
        return headers, MRSI.ScanInfo(general, individual)
    end
end

@testitem "old builds: n_fid unset in the protocol" setup = [OldBuildHeaders] begin
    using MRSITwix
    # the points per circle only in Idc: 60 x OS 2, on 18 ADCs of 5600 samples
    headers, info = old_build_scan(n_adcs=18, samples=5600, points=0, idc=60, os=2.0, n_fid=0)
    @test MRSITwix.fix_old_headers!(headers, info) == ["points per circle from Idc, ice_param[6] unset",
        "n_fid unset in the protocol, 840 from the acquired samples"]
    @test info[:n_fid] == 840

    # a protocol value is kept
    headers, info = old_build_scan(n_fid=840)
    @test isempty(MRSITwix.fix_old_headers!(headers, info))
    @test info[:n_fid] == 840

    # not a single FID point on the first circle
    headers, info = old_build_scan(n_adcs=1, samples=50, n_fid=0)
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)
end

@testitem "old builds: points per circle in Idc" setup = [OldBuildHeaders] begin
    using MRSITwix
    points(headers) = [h.ice_param[6] for h in headers]

    headers, info = old_build_scan(points=0, idc=90)
    @test MRSITwix.fix_old_headers!(headers, info) == ["points per circle from Idc, ice_param[6] unset"]
    @test all(==(90), points(headers))

    # both set and equal, as the DMI builds write them
    headers, info = old_build_scan(points=90, idc=90)
    @test isempty(MRSITwix.fix_old_headers!(headers, info))

    # both set and different, or neither set
    headers, info = old_build_scan(points=90, idc=60)
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)
    headers, info = old_build_scan(points=0, idc=0)
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)

    # ice_param[6] holding the partition, -n_part/2 to n_part/2, rather than points
    headers, info = old_build_scan(points=0, idc=180, n_circles=3)
    info[:n_part] = 3
    for (h, partition) in zip(headers, repeat(-1:1; inner=20))
        h.ice_param[6] = partition
    end
    @test MRSITwix.fix_old_headers!(headers, info)[1] == "points per circle from Idc, ice_param[6] holds the partition"
    @test all(==(180), points(headers))

    # scans that are not sampled on circles have neither
    headers, info = old_build_scan(type=:freqdrift, points=0, idc=0)
    @test isempty(MRSITwix.fix_old_headers!(headers, info))
end

@testitem "old builds: comm1818 points per circle" setup = [OldBuildHeaders] begin
    using MRSITwix
    comm1818(; kw...) = old_build_scan(; sequence="%CustomerSeq%/csi_fidesi_crt_comm1818", os=2.0, points=45,
        samples=7560, n_adcs=10, kw...)
    points(headers) = [h.ice_param[6] for h in headers]

    # sampled at 12000 ns: 45 x 12000 ns is 540 us per FID point, not the protocol 360 us
    headers, info = comm1818(adc_dwell=12000)
    headers[end].ice_param[6] = 54
    @test MRSITwix.fix_old_headers!(headers, info) ==
          ["points per circle scaled by 2/3 to the ADC dwell alFree[58] = 12000 ns (csi_fidesi_crt_comm1818)"]
    @test points(headers)[1] == 30 && points(headers)[end] == 36
    @test MRSI.get_n_points_on_circle(headers[1], info[:oversampling_factor]) == 60
    @test info[:n_fid] == 840 && info[:dwelltime] == 360_000

    # at 8000 ns the counts are right
    headers, info = comm1818(adc_dwell=8000)
    @test isempty(MRSITwix.fix_old_headers!(headers, info))
    @test all(==(45), points(headers))

    # the same values from another build are left alone: alFree[58] may mean something else there
    headers, info = old_build_scan(os=2.0, points=45, samples=7560, n_adcs=10, adc_dwell=12000)
    MRSITwix.fix_old_headers!(headers, info)
    @test all(==(45), points(headers))

    # an unset prescan has no protocol dwell, so there is nothing to scale from
    headers, info = comm1818(type=:prescan, dwelltime=0.0, adc_dwell=12000)
    @test isnothing(MRSITwix.fix_comm1818_points_on_circle!(headers, info))
    @test all(==(45), points(headers))

    # a scaling that leaves a fraction of a point is an error
    headers, info = comm1818(adc_dwell=16000)
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)
end

@testitem "old builds: protocol dwell" setup = [OldBuildHeaders] begin
    using MRSITwix
    # a 3T DMI build: 80 points x 50000 ns sample 4 ms per FID point, the protocol states 3.28 ms,
    # and 66 points x 4 ms are the 264 ms acquisition time
    dmi(; kw...) = old_build_scan(; os=2.0, points=80, adc_dwell=50000, dwelltime=3.28e6, n_fid=0, n_adcs=2,
        samples=5280, acquisition_ms=264, kw...)
    headers, info = dmi()
    @test MRSITwix.fix_old_headers!(headers, info) == ["n_fid unset in the protocol, 66 from the acquired samples",
        "FID dwell 4000.0 us from the ADC dwell alFree[58], not the protocol 3280.0 us"]
    @test info[:dwelltime] == 4.0e6

    # the acquisition time belongs to the imaging scan, so a reference scan cannot confirm it
    headers, info = dmi(type=:reference)
    MRSITwix.fix_old_headers!(headers, info)
    @test info[:dwelltime] == 3.28e6

    # alFree[58] holds something else, and the acquisition time confirms the protocol
    headers, info = old_build_scan(os=2.0, points=120, adc_dwell=9000, n_fid=144, n_adcs=12, samples=2880, acquisition_ms=51)
    @test isempty(MRSITwix.fix_old_headers!(headers, info))
    @test info[:dwelltime] == 360_000

    # the acquisition time fits neither
    headers, info = old_build_scan(points=120, adc_dwell=9000, n_fid=72, n_adcs=12, samples=1440, acquisition_ms=51)
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)

    # or is unset
    headers, info = dmi(acquisition_ms=nothing)
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)

    # or fits both, for too short an FID to tell them apart
    headers, info = old_build_scan(points=37, adc_dwell=10000, n_fid=12, n_adcs=1, samples=444, acquisition_ms=4)
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)
end

@testitem "old builds: unset coil-compression prescan" setup = [OldBuildHeaders] begin
    using MRSITwix
    function prescan(; points=90, kw...)
        headers, info = old_build_scan(; type=:prescan, n_circles=4, n_adcs=1, samples=480, points,
            n_fid=0, dwelltime=0.0, kw...)
        info[:n_frequency] = 0
        info[:n_part] = 0
        return headers, info
    end

    # 480 samples hold 5 revolutions of 90 points
    headers, info = prescan()
    @test MRSITwix.fix_old_headers!(headers, info) == ["prescan unset in the protocol: 8 x 8 x 1 and 5 FID points " *
                                                   "from the headers, dwell 1080 us for the 90-point ADC table"]
    @test (info[:n_fid], info[:n_frequency], info[:n_part], info[:dwelltime]) == (5, 8, 1, 1_080_000)
    @test !haskey(info.individual, :left_out)

    # the partitions come from SEG: 3 partitions of 2, 4 and 2 circles
    headers, info = prescan()
    h1 = headers[1]
    function header(seg, circle)
        dims = copy(h1.dims)
        dims[Int(MRSITwix.SEG)], dims[Int(MRSITwix.LIN)] = seg + 1, circle
        return MRSITwix.ScanHeaderVD(h1.mask, h1.type, dims, copy(h1.ice_param), h1.data_position)
    end
    headers = [header(seg, circle) for (seg, n) in ((-1, 2), (0, 4), (1, 2)) for circle in 1:n]
    info[:headers] = headers
    MRSITwix.fix_old_headers!(headers, info)
    @test (info[:n_fid], info[:n_frequency], info[:n_part]) == (5, 8, 3)

    # a protocol that sets them is left alone
    headers, info = old_build_scan(type=:prescan, n_circles=4, n_adcs=1, samples=440, points=110,
        n_fid=4, dwelltime=1.43e6)
    @test isempty(MRSITwix.fix_old_headers!(headers, info))

    # what the headers cannot settle leaves the prescan out, with the reason
    headers, info = prescan(points=100)
    @test MRSITwix.fix_old_headers!(headers, info) == ["prescan left out: no known dwell for 100 points on the first circle"]
    @test info.individual[:left_out] == "no known dwell for 100 points on the first circle"
    @test !haskey(info.general, :left_out)

    headers, info = prescan()
    info[:n_part] = 1
    MRSITwix.fix_old_headers!(headers, info)
    @test info.individual[:left_out] == "alICEProgramPara[18..21] are only partly set"

    headers, info = prescan()
    filter!(h -> h[:circle] != 3, headers)
    MRSITwix.fix_old_headers!(headers, info)
    @test info.individual[:left_out] == "the circles per partition are not the concentric ring layout"

    headers, info = prescan()
    headers[end].ice_param[6] = 97
    MRSITwix.fix_old_headers!(headers, info)
    @test info.individual[:left_out] == "the points per circle do not fit the 90-point ADC table"

    headers, info = prescan(samples=60)
    MRSITwix.fix_old_headers!(headers, info)
    @test info.individual[:left_out] == "the first circle holds less than one revolution"
end

@testitem "old builds: no density selection in alFree[4]" setup = [OldBuildHeaders] begin
    using MRSITwix
    # byte 0 holds 20 in these builds; the circle count decides
    headers, info = old_build_scan(n_circles=2)
    info[:density_selection] = 20
    @test MRSITwix.fix_old_headers!(headers, info) ==
          ["alFree[4] byte 0 = 20 is no density selection: equidistant from the circle count alFree[0] = 2"]
    @test !MRSI.is_density_weighted(info)

    headers, info = old_build_scan(n_circles=2)
    info[:density_selection] = 20
    info[:protocol_n_circles] = 5
    MRSITwix.fix_old_headers!(headers, info)
    @test MRSI.is_density_weighted(info)

    # without a circle count there is nothing to decide from
    headers, info = old_build_scan(n_circles=2)
    info[:density_selection] = 20
    info[:protocol_n_circles] = nothing
    @test_throws ErrorException MRSITwix.fix_old_headers!(headers, info)

    # a selection is left alone, and so are the other scans
    headers, info = old_build_scan(n_circles=2)
    @test isempty(MRSITwix.fix_old_headers!(headers, info))
    headers, info = old_build_scan(type=:reference, n_circles=2)
    info[:density_selection] = 20
    @test isempty(MRSITwix.fix_old_headers!(headers, info))

    # with a stated k-space window the selection is not read, so nothing is replaced
    headers, info = old_build_scan(n_circles=2)
    info[:density_selection] = 20
    info[:protocol_kspace_window] = :none
    @test isempty(MRSITwix.fix_old_headers!(headers, info))
    @test info[:density_selection] == 20
    @test !MRSI.is_density_weighted(info)
end

@testitem "dwell rounds half up to the 10 us raster" begin
    using MRSITwix
    @test MRSITwix.round_to_raster(729_900) == 730_000
    @test MRSITwix.round_to_raster(1_063_800) == 1_060_000
    @test MRSITwix.round_to_raster(745_200) == 750_000
    @test MRSITwix.round_to_raster(725_000) == 730_000
    @test MRSITwix.round_to_raster(360_000) == 360_000
end

@testitem "protocol echo time, repetition time and flip angle" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = read_scan_info(file)
    @test (info[:echo_time], info[:repetition_time], info[:flip_angle]) == (1.3, 600.0, 42.0)

    # a value the protocol does not state, or states as 0, is left out
    twix = MRSITwix.read_twix_protocol(file)
    @test MRSITwix.protocol_contrast(twix) == Dict(:echo_time => 1.3, :repetition_time => 600.0, :flip_angle => 42.0)
    delete!(twix["MeasYaps"], "alTE")
    twix["MeasYaps"]["alTR"] = [0]
    delete!(twix["MeasYaps"], "adFlipAngleDegree")
    @test isempty(MRSITwix.protocol_contrast(twix))
end
