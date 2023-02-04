using TestItemRunner
@testitem "reconstruct" begin
    f_old16 = "path/to/data"
    n_channels = 1
    fov_read = 220
    image = reconstruct(f_old16; n_channels, fov_read)
    @test size(image) == (16, 16, 1, 840, 1, 1)
end
