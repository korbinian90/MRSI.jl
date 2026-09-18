# A memory mapped object behaves as normal objects stored in RAM, however,
# it is dynamically stored to disk when the RAM limit is reached.
# This allows working with extremely large objects as if they would fit in memory.
#
# `mmap` argument of the reconstruction: `:auto` maps when 1.5 times the array exceeds the
# free memory, `false` never maps, `true` always maps, a folder (created if missing) holds the
# temporary files. The mapping is shared with its file, so the kernel can write the array out
# under memory pressure. The folder must not be a tmpfs and needs space for the array; if it
# cannot back the mapping, `true` or a folder is an error and `:auto` computes in RAM with a
# warning. The file is deleted at once on Linux; on Windows once the array is released (a file
# still in use at exit is only retried after exit on Julia 1.12 or later).
mmaped_image(sz, datatype, arg) = first(allocate_image(sz, datatype, arg))

# The array and whether it is memory mapped.
function allocate_image(sz, datatype, arg)
    if arg == false || (arg == :auto && is_enough_RAM_available(sz, datatype)) # no mmap
        return zeros(datatype, sz), false
    end

    folder = mmap_folder(arg)
    problem = backing_problem(folder, prod(sz) * sizeof(datatype))
    if !isnothing(problem)
        # An explicit request to map is an error; only :auto falls back to memory.
        arg === :auto || error("Cannot memory map the result array: $problem. Pass `mmap` a folder on a disk with enough space.")
        @warn "Memory mapping is not possible: $problem. Computing in memory; pass `mmap` a folder on a disk with enough space."
        return zeros(datatype, sz), false
    end
    return map_temporary_file(folder, sz, datatype), true
end

# Writes a mapped array out, so that a full disk fails here instead of losing data silently.
sync_mapped!(image, mapped) = mapped && Mmap.sync!(image)

# Each array gets its own temporary file: several arrays of one reconstruction share the argument.
mmap_folder(_) = tempdir()
function mmap_folder(arg::AbstractString)
    isfile(arg) && throw(ArgumentError("`mmap` takes a folder for the temporary files, not a file ($arg): one reconstruction maps several arrays"))
    mkpath(arg)
    return arg
end

# `keep=true` leaves the file in place for inspection.
function map_temporary_file(folder, sz, datatype; keep=false)
    name = tempname(folder) # removed at exit if still there (on Windows, after the array is released)
    # Shared, so written pages belong to the file and the kernel can write them out under memory
    # pressure; a private mapping keeps every written page in memory. "w+" starts empty and writable.
    image = open(io -> mmap(io, Array{datatype,length(sz)}, sz; shared=true), name, "w+")
    keep && return image, name
    # The mapping keeps the data; the file disappears with the array. A mapped file cannot be
    # deleted on Windows.
    Sys.iswindows() || rm(name)
    return image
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
    path = rstrip(ispath(folder) ? realpath(folder) : abspath(folder), '/') * "/"
    best, fs = "", ""
    for line in split(mounts, '\n')
        fields = split(line)
        length(fields) >= 3 || continue
        point = rstrip(unescape_mount_point(fields[2]), '/') * "/"
        if startswith(path, point) && length(point) > length(best)
            best, fs = point, fields[3]
        end
    end
    return fs
end

# /proc/mounts writes space, tab, newline and backslash in mount points as octal escapes.
unescape_mount_point(s) = replace(s, "\\040" => " ", "\\011" => "\t", "\\012" => "\n", "\\134" => "\\")

# Against the memory that is available now, not the total: other arrays of the same
# reconstruction and other processes already use part of it.
function is_enough_RAM_available(sz, datatype)
    ram_required = prod(sz) * sizeof(datatype) * 1.5
    return ram_required < Sys.free_memory()
end
