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

    # A counter past max_n_circles is not on its own the old layout: the bundled dat
    # is 2D, where there is no slab for a slab-wide counter to run across. The next
    # testitem covers what does and does not qualify.
    over = deepcopy(headers)
    over[1].dims[MRSI.LIN] = MRSI.max_n_circles(info) + 1
    @test MRSI.uses_old_headers(:auto, over, info) == false

    @test MRSI.uses_old_headers(:auto, MRSI.ScanHeaderVD[], info) == false
end


@testitem "old header layout: what the counter alone gets wrong" begin
    file = "$(@__DIR__)/data/test.dat"
    base = read_scan_info(file)[:ONLINE]

    # variants of the same headers, so only the property under test differs
    function variant(; n_part, over_bound=true, seg_constant=true)
        hs = deepcopy(base[:headers])
        info = MRSI.ScanInfo(base.general, merge(base.individual, Dict(:headers => hs, :n_part => n_part)))
        bound = MRSI.max_n_circles(info)
        for (i, h) in enumerate(hs)
            h.dims[MRSI.LIN] = over_bound ? bound + i : 1
            h.dims[MRSI.SEG] = seg_constant ? 0 : i
        end
        return hs, info
    end

    # the real thing: a slab, a counter past the per-partition bound, SEG unused
    hs, info = variant(n_part=13)
    @test MRSI.uses_old_headers(:auto, hs, info) == true

    # a scan whose circle count simply is not the nominal one still writes SEG.
    # This is the density-weighted acquisition and the 3D PATREFANDIMASCAN.
    hs, info = variant(n_part=13, seg_constant=false)
    @test MRSI.uses_old_headers(:auto, hs, info) == false

    # 2D has no slab for a slab-wide counter to run across, and SEG is constant
    # there whatever the layout, so the SEG test cannot speak for it
    hs, info = variant(n_part=1)
    @test MRSI.uses_old_headers(:auto, hs, info) == false

    # and a counter inside the bound is the current layout regardless
    hs, info = variant(n_part=13, over_bound=false)
    @test MRSI.uses_old_headers(:auto, hs, info) == false

    # an explicit setting still short-circuits all of it
    hs, info = variant(n_part=1)
    @test MRSI.uses_old_headers(true, hs, info) == true
    @test MRSI.uses_old_headers(false, hs, info) == false
end

@testitem "old header layout: the setting reaches the DMI path, and is recorded" begin
    file = "$(@__DIR__)/data/test.dat"

    # reconstruct_deuterium used to drop its keywords before read_scan_info, so
    # old_headers was accepted and silently ignored
    @test isempty(read_scan_info(file; old_headers=false)[:ONLINE][:old_headers_applied])
    @test length(read_scan_info(file; old_headers=true)[:ONLINE][:old_headers_applied]) == 1
    @test isempty(read_scan_info(file)[:ONLINE][:old_headers_applied])

    # the NOISADJSCAN is left alone whatever the setting
    info = read_scan_info(file; old_headers=true)
    haskey(info, :NOISADJSCAN) && @test isempty(info[:NOISADJSCAN][:old_headers_applied])
end
