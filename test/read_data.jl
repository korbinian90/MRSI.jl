using TestItemRunner
@testitem "read_data" begin
    f_old16 = "path/to/data"
    scaninfo = ScanInfo(f_old16, :ONLINE)

    sliceinfo = first(scaninfo)
    slice = open(f_old16) do io
        read_slice(io, sliceinfo)
    end

    re = rearrange(slice, sliceinfo)
    @test size(re) == (8,)
    @test size(re[1]) == (120, 840, 1) # (points_per_slice, n_fid, n_channels)
end