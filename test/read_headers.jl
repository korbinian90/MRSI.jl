using TestItemRunner
@testitem "read_headers" begin
    f_old16 = "path/to/data"
    headers, info = read_scan_info(f_old16, :ONLINE)

    @test length(headers) == 208 # n_adcs in scan
    @test info[:n_fid] == 840
    @test headers[1] isa MRSI.ScanHeaderVD
end
