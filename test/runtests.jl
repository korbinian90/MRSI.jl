using MRSI
using Test
using TestItemRunner

@run_package_tests

include("read_headers.jl")

@testitem "MRSI.jl" begin
    f_old16 = "path/to/data"
    scaninfo = ScanInfo(f_old16, :ONLINE)

    sliceinfo = first(scaninfo)
    slice = open(f_old16) do io
        read_slice(io, sliceinfo)
    end
    rearrange(slice, sliceinfo)


end

@testitem "Fourier Transform" begin
    f_old16 = "path/to/data"
    scaninfo = ScanInfo(f_old16, :ONLINE)
    n_grid = scaninfo.twix[:n_frequency]

    sliceinfo = first(scaninfo)
    slice = open(f_old16) do io
        read_slice(io, sliceinfo)
    end

    ordered_kspace = rearrange(slice, sliceinfo)

    kspace_points = MRSI.kspace_coordinates(sliceinfo)
    ft = fourier_transform(ordered_kspace, kspace_points, n_grid)
    @test size(ft) == (16, 16, 1, 840, 1, 1) # (n_grid, n_grid, slice, n_fid, part, n_channels)
end
