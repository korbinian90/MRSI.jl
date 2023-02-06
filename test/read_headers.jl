using TestItemRunner
@testitem "read_headers" begin
    f_old16 = "path/to/data"
    scaninfo = ScanInfo(f_old16, :ONLINE)
    @test length(scaninfo[1]) == 8 # n_circles
    @test size(scaninfo[1][1]) == (26, 1, 1) # ()
    @test scaninfo[1][1][1] isa MRSI.ScanHeaderVD
end
