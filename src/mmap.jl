# A memory mapped object behaves as normal objects stored in RAM, however,
# it is dynamically stored to disk when the RAM limit is reached.
# This allows working with extremely large objects as if they would fit in memory
function mmaped_image(sz, datatype, arg)
    if arg == false || (arg == :auto && is_enough_RAM_available(sz, datatype)) # no mmap
        return zeros(datatype, sz)
    end

    folder = mmap_folder(arg)
    problem = backing_problem(folder, prod(sz) * sizeof(datatype))
    if !isnothing(problem)
        arg == :auto || error("Cannot memory map the result array: $problem. Pass `mmap` a folder on a disk with enough space.")
        @warn "The result array does not fit into free memory, and memory mapping is not possible: $problem. Computing in memory; pass `mmap` a folder on a disk with enough space."
        return zeros(datatype, sz)
    end
    return map_temporary_file(folder, sz, datatype)
end

# Each array gets its own temporary file: several arrays of one reconstruction share the argument.
mmap_folder(_) = tempdir()
function mmap_folder(arg::AbstractString)
    folder = isempty(splitext(arg)[2]) ? arg : dirname(arg) # a file name only chooses the folder
    folder = isempty(folder) ? pwd() : folder
    mkpath(folder)
    return folder
end

# `keep=true` leaves the file in place for inspection.
function map_temporary_file(folder, sz, datatype; keep=false)
    name = tempname(folder; cleanup=false)
    # Shared, so written pages belong to the file and the kernel can write them out under memory
    # pressure; a private mapping keeps every written page in memory. "w+" starts empty and writable.
    image = open(io -> mmap(io, Array{datatype,length(sz)}, sz; shared=true), name, "w+")
    if keep
        return image, name
    elseif Sys.iswindows() # a mapped file cannot be deleted on Windows
        remove_at_exit(name)
    else # the mapping keeps the data; the file disappears with the array
        rm(name)
    end
    return image
end

const MMAP_FILES = String[]
function remove_at_exit(name)
    isempty(MMAP_FILES) && atexit(() -> foreach(f -> rm(f; force=true), MMAP_FILES))
    push!(MMAP_FILES, name)
end

# Why a folder cannot back the mapping, or nothing if it can.
function backing_problem(folder, nbytes)
    fs = filesystem_type(folder)
    fs in ("tmpfs", "ramfs") && return "$folder is on $fs, which keeps the file in memory"
    available = Base.Filesystem.diskstat(folder).available
    available < nbytes && return "$folder has $(round(available / 2^30; digits=1)) GB free, the array needs $(round(nbytes / 2^30; digits=1)) GB"
    return nothing
end

# The type of the file system holding `folder` (longest matching mount point), or "" if unknown.
function filesystem_type(folder; mounts=isfile("/proc/mounts") ? read("/proc/mounts", String) : "")
    path = rstrip(abspath(folder), '/') * "/"
    best, fs = "", ""
    for line in split(mounts, '\n')
        fields = split(line)
        length(fields) >= 3 || continue
        point = rstrip(fields[2], '/') * "/"
        if startswith(path, point) && length(point) > length(best)
            best, fs = point, fields[3]
        end
    end
    return fs
end

# Against the memory that is available now, not the total: other arrays of the same
# reconstruction and other processes already use part of it.
function is_enough_RAM_available(sz, datatype)
    ram_required = prod(sz) * sizeof(datatype) * 1.5
    return ram_required < Sys.free_memory()
end
