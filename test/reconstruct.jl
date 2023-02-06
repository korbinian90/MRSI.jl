using TestItemRunner
@testitem "reconstruct" begin
    f_old16 = "path/to/data"
    image = reconstruct(f_old16)
    @test size(image) == (16, 16, 1, 840, 1, 1)
end
