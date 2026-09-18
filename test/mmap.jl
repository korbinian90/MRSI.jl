using TestItemRunner

@testitem "memory mapping: shared temporary files" begin

    sz = (4, 4, 2, 8, 3)
    image = MRSI.mmaped_image(sz, ComplexF32, true)
    @test size(image) == sz
    @test all(iszero, image)
    image[2, 3, 1, 5, 2] = 1 + 2im
    @test image[2, 3, 1, 5, 2] == 1 + 2im
    @test MRSI.mmaped_image(sz, ComplexF32, false) isa Array{ComplexF32,5}

    # Written values reach the file: this is what makes the mapping shared.
    folder = mktempdir()
    kept, name = MRSI.map_temporary_file(folder, sz, ComplexF32; keep=true)
    kept[1] = 3im
    kept[end] = 7
    MRSI.Mmap.sync!(kept)
    stored = read!(name, Vector{ComplexF32}(undef, prod(sz)))
    @test stored[1] == 3im && stored[end] == 7

    # A folder or a file name only chooses where temporary files go; each array gets its own,
    # and on Linux it is deleted right away.
    dir = mktempdir()
    first = MRSI.mmaped_image(sz, ComplexF32, joinpath(dir, "csi.bin"))
    second = MRSI.mmaped_image(sz, ComplexF32, joinpath(dir, "csi.bin"))
    first[1] = 1
    second[1] = 2
    @test first[1] == 1 && second[1] == 2
    Sys.iswindows() || @test isempty(readdir(dir))
end

@testitem "memory mapping: where the file may go" begin
    mounts = "overlay / overlay rw 0 0\ntmpfs /tmp tmpfs rw 0 0\n/dev/sdb1 /scratch ext4 rw 0 0\n"
    if !Sys.iswindows()
        @test MRSI.filesystem_type("/tmp/run1"; mounts) == "tmpfs"
        @test MRSI.filesystem_type("/scratch/run1"; mounts) == "ext4"
        @test MRSI.filesystem_type("/data"; mounts) == "overlay"
        @test MRSI.filesystem_type("/tmpdata"; mounts) == "overlay"
    end
    @test isnothing(MRSI.backing_problem(tempdir(), 1024))
    @test occursin("GB free", MRSI.backing_problem(tempdir(), typemax(Int)))
    @test_throws ErrorException MRSI.mmaped_image((cld(typemax(Int), 16), 1, 1, 1, 1), ComplexF32, true)
end

@testitem "memory mapping: the auto decision uses free memory" begin
    @test MRSI.is_enough_RAM_available((4, 4, 2, 8, 3), ComplexF32)
    @test !MRSI.is_enough_RAM_available((cld(Sys.total_memory(), 8), 1, 1, 1, 1), ComplexF32)
end

@testitem "memory mapped reconstruction equals the in-memory one" begin
    file = "$(@__DIR__)/data/test.dat"
    @test reconstruct(file; mmap=true) == reconstruct(file; mmap=false)
end
