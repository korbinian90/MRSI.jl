using TestItemRunner
@testitem "read_data" begin
    file = "$(@__DIR__)/data/test.dat"
    info = read_scan_info(file)[:ONLINE]

    # arrange all headers by circles
    all_circles = MRSI.initialize_circle_array(info)
    for h in info[:headers]
        MRSI.store!(all_circles, h, info)
    end

    # read k-space data for all circles
    kdata = [vcat((MRSI.read_data(c) for c in part_circles)...) for part_circles in all_circles]

    @test size(kdata) == (1,) # one slice
    @test size(kdata[1]) == (960, 144, 1) # (points_per_slice, n_fid, n_channels)
end

@testitem "circles per partition come from the headers" begin
    # a 3-partition scan of up to 4 circles, labelled as the MDH labels it
    function scan(layout)
        headers = MRSI.ScanHeaderVD[]
        for (seg, n) in zip(-1:1, layout), circle in 1:n
            dims = zeros(Int, 16)
            dims[Int(MRSI.LIN)] = circle
            dims[Int(MRSI.SEG)] = seg + 1
            dims[Int(MRSI.REP)] = dims[Int(MRSI.SET)] = dims[Int(MRSI.IDB)] = 1
            push!(headers, MRSI.ScanHeaderVD(0, :ONLINE, dims, zeros(Int16, 24), (0, 0)))
        end
        return MRSI.ScanInfo(Dict{Symbol,Any}(), Dict{Symbol,Any}(:headers => headers, :n_part => 3, :n_frequency => 8))
    end

    spherical = scan([2, 4, 2])
    @test MRSI.circles_per_part(spherical) == [2, 4, 2]
    @test length.(MRSI.initialize_circle_array(spherical)) == [2, 4, 2]

    # every circle in every partition, acquired in any order
    cylindrical = scan([4, 4, 4])
    reverse!(cylindrical[:headers])
    @test length.(MRSI.initialize_circle_array(cylindrical)) == [4, 4, 4]
    circles = MRSI.sort_into_circles(cylindrical)
    @test length(circles) == 12
    @test sort([(c[:part], c[:circle]) for c in circles]) == [(p, c) for p in 1:3 for c in 1:4]

    outside = scan([2, 4, 2])
    outside[:headers][1].dims[Int(MRSI.SEG)] = 3
    @test_throws r"partition 2 is outside the 3 partitions" MRSI.initialize_circle_array(outside)
    beyond = scan([2, 5, 2])
    @test_throws r"circle 5 is beyond the 4 circles" MRSI.initialize_circle_array(beyond)
    @test length.(MRSI.initialize_circle_array(scan([0, 4, 1]))) == [0, 4, 1]
end

@testitem "circles per partition: any layout reconstructs, gaps with a warning" begin
    using Test: TestLogger
    using Logging
    base = read_scan_info("$(@__DIR__)/data/test.dat")[:ONLINE]   # 2D, circles 1 to 8
    # the same circles in 3 partitions, `layout[p]` of them in partition p, without the (SEG, circle) in `skip`.
    # What read_scan_info derives from the headers is derived again from these, unless `radii` are given.
    function partitions(layout; skip=(), radii=nothing)
        headers = MRSI.ScanHeaderVD[]
        for (seg, n) in zip(-1:1, layout), h in base[:headers]
            (h[:circle] > n || (seg, h[:circle]) in skip) && continue
            h = deepcopy(h)
            h.dims[Int(MRSI.SEG)] = seg + 1
            push!(headers, h)
        end
        info = MRSI.ScanInfo(base.general, merge(base.individual, Dict{Symbol,Any}(:headers => headers, :n_part => 3)))
        info[:radii] = isnothing(radii) ? MRSI.read_radii(info) : radii
        info[:max_n_points_on_circle] = MRSI.get_max_points_on_circle(info)
        return info
    end
    function logs_of(f)
        logger = TestLogger()
        value = with_logger(f, logger)
        return value, [(r.level, r.message) for r in logger.logs if occursin(r"circles|partition", string(r.message))]
    end
    reco_logs(info) = logs_of(() -> MRSI.reconstruct(info))

    csi, logs = reco_logs(partitions([8, 8, 8]))
    @test size(csi)[1:4] == (16, 16, 3, 144)
    @test logs == [(Logging.Info, "ONLINE: circles per partition (SEG -1 to 1): [8, 8, 8]")]

    # a partition with fewer circles than its neighbour is a shape, not a gap
    csi, logs = reco_logs(partitions([2, 8, 1]))
    @test logs == [(Logging.Info, "ONLINE: circles per partition (SEG -1 to 1): [2, 8, 1]"),
                   (Logging.Warn, "ONLINE: circles per partition [2, 8, 1] match neither the spherical layout [2, 8, 2] " *
                                  "nor the cylindrical layout of 8 per partition, continuing with the acquired circles")]

    # a circle acquired in no partition has no radius for the density compensation
    @test_throws r"circle 1 is acquired in no partition" partitions([0, 0, 2]; skip=((1, 1),))
    # kernel test: every circle adds its own term, so leaving one out removes exactly that term.
    # The isolated circle keeps the complete scan's radii, which on its own it could not have.
    single, _ = reco_logs(partitions([0, 0, 2]; skip=((1, 1),), radii=base[:radii]))
    @test csi + single ≈ first(reco_logs(partitions([2, 8, 2])))

    csi, logs = reco_logs(partitions([8, 8, 8]; skip=((0, 3), (1, 7))))
    @test size(csi)[1:4] == (16, 16, 3, 144)
    @test logs == [(Logging.Info, "ONLINE: circles per partition (SEG -1 to 1): [8, 7, 7]"),
                   (Logging.Warn, "ONLINE: circles per partition [8, 7, 7] match neither the spherical layout [2, 8, 2] " *
                                  "nor the cylindrical layout of 8 per partition, continuing with the acquired circles"),
                   (Logging.Warn, "ONLINE repetition 1: circles not acquired, continuing without them: SEG 0: [3]; SEG 1: [7]")]

    csi, logs = reco_logs(partitions([0, 8, 8]))
    @test size(csi)[1:4] == (16, 16, 3, 144)
    @test (Logging.Warn, "ONLINE: no circles in partition(s) SEG [-1], continuing without them") in logs

    # the coil compression sorts the circles too and reports the same, once per scan
    info = partitions([0, 8, 8])
    _, logs = logs_of(() -> MRSI.calculate_coil_compression_matrix(info))
    @test logs == [(Logging.Info, "ONLINE: circles per partition (SEG -1 to 1): [0, 8, 8]"),
                   (Logging.Warn, "ONLINE: no circles in partition(s) SEG [-1], continuing without them"),
                   (Logging.Warn, "ONLINE: circles per partition [0, 8, 8] match neither the spherical layout [2, 8, 2] " *
                                  "nor the cylindrical layout of 8 per partition, continuing with the acquired circles")]
    @test isempty(last(reco_logs(info)))
end

@testitem "circles per partition: warn once when neither spherical nor cylindrical" begin
    using Test: TestLogger
    using Logging
    # `layout[p]` circles in partition p, SEG -n_part÷2 upwards, of up to 8 circles
    function scan(layout)
        n_part = length(layout)
        headers = MRSI.ScanHeaderVD[]
        for (p, n) in enumerate(layout), circle in 1:n
            dims = zeros(Int, 16)
            dims[Int(MRSI.LIN)] = circle
            dims[Int(MRSI.SEG)] = p - n_part ÷ 2   # h[:SEG] = dims[SEG] - 1
            dims[Int(MRSI.REP)] = dims[Int(MRSI.SET)] = dims[Int(MRSI.IDB)] = 1
            push!(headers, MRSI.ScanHeaderVD(0, :ONLINE, dims, zeros(Int16, 24), (0, 0)))
        end
        return MRSI.ScanInfo(Dict{Symbol,Any}(), Dict{Symbol,Any}(:headers => headers, :n_part => n_part, :n_frequency => 16))
    end
    # warnings of sorting the scan twice, as for two repetitions
    function warnings(layout)
        info, logger = scan(layout), TestLogger()
        with_logger(() -> (MRSI.sort_into_circles(info); MRSI.sort_into_circles(info)), logger)
        return [r.message for r in logger.logs if r.level == Logging.Warn]
    end

    @test MRSI.circles_per_part(scan(zeros(Int, 5))) == [2, 7, 8, 7, 2]
    @test isempty(warnings([2, 7, 8, 7, 2]))   # spherical
    @test isempty(warnings([8, 8, 8, 8, 8]))   # cylindrical
    @test isempty(warnings([8]))               # 2D, both at once
    @test isempty(warnings([2, 7, 8, 7]))      # even: SEG -2 to 1 of the spherical [2, 7, 8, 7, 2]
    @test isempty(warnings([8, 8, 8, 8]))
    @test warnings([2, 8, 8, 8, 2]) == ["ONLINE: circles per partition [2, 8, 8, 8, 2] match neither the spherical layout " *
                                        "[2, 7, 8, 7, 2] nor the cylindrical layout of 8 per partition, continuing with the acquired circles"]
    @test warnings([7]) == ["ONLINE: circles per partition [7] match neither the spherical layout [8] " *
                            "nor the cylindrical layout of 8 per partition, continuing with the acquired circles"]
end
