using TestItemRunner

@testitem "memory mapping: shared temporary files" begin
    sz = (4, 4, 2, 8, 3)
    @test MRSI.mmaped_image(sz, ComplexF32, false) isa Array{ComplexF32,5}

    # Written values reach the file: this is what makes the mapping shared.
    folder = mktempdir()
    kept, name = MRSI.map_temporary_file(folder, sz, ComplexF32; keep=true)
    @test all(iszero, kept)
    kept[1] = 3im
    kept[end] = 7
    MRSI.sync_mapped!(kept, true)
    stored = read!(name, Vector{ComplexF32}(undef, prod(sz)))
    @test stored[1] == 3im && stored[end] == 7

    # Each array of a reconstruction gets its own file in the chosen folder (created if missing,
    # dots allowed), deleted right away on Linux. Skipped where the temporary folder is a tmpfs.
    dir = joinpath(mktempdir(), "2026.09.18")
    if isnothing(MRSI.backing_problem(dirname(dir), 0))
        first, first_mapped = MRSI.allocate_image(sz, ComplexF32, dir)
        second, _ = MRSI.allocate_image(sz, ComplexF32, dir)
        first[1] = 1
        second[1] = 2
        @test first_mapped && first[1] == 1 && second[1] == 2
        Sys.iswindows() || @test isempty(readdir(dir))
    end

    existing_file = touch(joinpath(mktempdir(), "csi.bin"))
    @test_throws ArgumentError MRSI.mmaped_image(sz, ComplexF32, existing_file)
end

@testitem "memory mapping: where the file may go" begin
    mounts = "overlay / overlay rw 0 0\ntmpfs /tmp tmpfs rw 0 0\n/dev/sdb1 /scratch ext4 rw 0 0\ntmpfs /mnt/ram\\040disk tmpfs rw 0 0\n"
    if !Sys.iswindows()
        @test MRSI.filesystem_type("/tmp/run1"; mounts) == "tmpfs"
        @test MRSI.filesystem_type("/scratch/run1"; mounts) == "ext4"
        @test MRSI.filesystem_type("/data"; mounts) == "overlay"
        @test MRSI.filesystem_type("/tmpdata"; mounts) == "overlay"
        @test MRSI.filesystem_type("/mnt/ram disk/x"; mounts) == "tmpfs"
    end
    folder = mktempdir()
    if isnothing(MRSI.backing_problem(folder, 1024)) # not on a tmpfs
        @test occursin("GB free", MRSI.backing_problem(folder, typemax(Int)))
        huge = (cld(typemax(Int), 16), 1, 1, 1, 1)
        @test_throws ErrorException MRSI.mmaped_image(huge, ComplexF32, folder)
    end
end

@testitem "memory mapping: the auto decision uses free memory" begin
    @test MRSI.is_enough_RAM_available((4, 4, 2, 8, 3), ComplexF32)
    @test !MRSI.is_enough_RAM_available((cld(Sys.total_memory(), 8), 1, 1, 1, 1), ComplexF32)
end

@testitem "memory mapped reconstruction equals the in-memory one" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    folder = mktempdir()
    if isnothing(MRSI.backing_problem(folder, 0)) # not on a tmpfs
        @test reconstruct(file; mmap=folder) == reconstruct(file; mmap=false)
    end
end
