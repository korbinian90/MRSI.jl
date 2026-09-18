using TestItemRunner

@testitem "memory mapping: temporary files and the auto decision" begin
    sz = (4, 4, 2, 8, 3)
    image = MRSI.mmaped_image(sz, ComplexF32, true)
    @test size(image) == sz
    @test all(iszero, image)
    image[2, 3, 1, 5, 2] = 1 + 2im
    @test image[2, 3, 1, 5, 2] == 1 + 2im
    @test MRSI.mmaped_image(sz, ComplexF32, false) isa Array{ComplexF32,5}

    @test MRSI.is_temporary(true)
    @test MRSI.is_temporary(:auto)
    @test MRSI.is_temporary(tempdir())
    @test !MRSI.is_temporary(joinpath(tempdir(), "csi.bin"))

    named = joinpath(mktempdir(), "csi.bin")
    kept = MRSI.mmaped_image(sz, ComplexF32, named)
    kept[1] = 3im
    finalize(kept)
    @test isfile(named)

    # Compared with the free memory: an array larger than all memory never fits.
    @test MRSI.is_enough_RAM_available(sz, ComplexF32)
    @test !MRSI.is_enough_RAM_available((cld(Sys.total_memory(), 8), 1, 1, 1, 1), ComplexF32)
end

@testitem "memory mapped reconstruction equals the in-memory one" begin
    file = "$(@__DIR__)/data/test.dat"
    @test reconstruct(file; mmap=true) == reconstruct(file; mmap=false)
end
