using TestItemRunner
@testitem "read_headers" begin
    f_old16 = "path/to/data"
    channels = 1
    headers = read_data_headers(f_old16, channels)
    @test length(headers[:ONLINE][1]) == 8 # n_circles
    @test size(headers[:ONLINE][1][1]) == (1, 1, 26) # ()
    @test headers[:ONLINE][1][1][1] isa MRSI.ScanHeaderVD
end
