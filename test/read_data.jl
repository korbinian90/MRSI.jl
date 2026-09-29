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
    @test_throws r"no circles in partition\(s\) \[-1\]" MRSI.initialize_circle_array(scan([0, 4, 4]))
end
