using TestItemRunner
@testitem "read_headers" begin
    file = "$(@__DIR__)/data/test.dat"
    info = read_scan_info(file)[:ONLINE]
    headers = info[:headers]


    @test length(headers) == 96 # n_adcs in scan
    @test info[:n_fid] == 144
    @test headers[1] isa MRSI.ScanHeaderVD

    @test MRSI.max_n_circles(info) == 8
    @test info[:position] == [4.0, 10.0, 17.0]
end

@testitem "old header layout detection" begin
    file = "$(@__DIR__)/data/test.dat"
    info = read_scan_info(file)[:ONLINE]
    headers = info[:headers]

    # The bundled dat uses the newer layout, so :auto must leave it alone.
    @test MRSI.uses_old_headers(:auto, headers, info) == false
    @test maximum(h -> h[:circle], headers) <= MRSI.max_n_circles(info)

    # An explicit setting short-circuits detection in both directions.
    @test MRSI.uses_old_headers(true, headers, info) == true
    @test MRSI.uses_old_headers(false, headers, info) == false

    # A circle counter running past max_n_circles is the old, slab-wide one.
    over = deepcopy(headers)
    over[1].dims[MRSI.LIN] = MRSI.max_n_circles(info) + 1
    @test MRSI.uses_old_headers(:auto, over, info) == true

    @test MRSI.uses_old_headers(:auto, MRSI.ScanHeaderVD[], info) == false
end
