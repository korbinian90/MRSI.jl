using MRSI
using Test
using TestItemRunner

@run_package_tests

include("read_headers.jl")

@testitem "MRSI.jl" begin
    f_old16 = "path/to/data"
    channels = 1
    headers = read_data_headers(f_old16, channels)


    h = headers[:ONLINE][1]
    slice = open(f_old16) do io
        read_slice(io, h, 1)
    end
    rearrange(slice[1], h[1], 1)
    @test 1 == 1
end
