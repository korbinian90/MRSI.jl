# A memory mapped object behaves as normal objects stored in RAM, however,
# it is dynamically stored to disk when the RAM limit is reached.
# This allows working with extremely large objects as if they would fit in memory
function mmaped_image(sz, datatype, arg)
    if arg == false || (arg == :auto && is_enough_RAM_available(sz, datatype)) # no mmap
        return zeros(datatype, sz)
    end

    name = get_name(arg)
    # Shared, so written pages belong to the file and the kernel can write them out under
    # memory pressure; a private mapping would keep every written page in memory.
    image = mmap(name, Array{datatype,5}, sz; shared=true)
    # The mapping keeps the data reachable; without a name the file disappears with the array.
    # Windows cannot delete a mapped file, so a temporary file stays there until cleaned up.
    is_temporary(arg) && !Sys.iswindows() && rm(name)
    return image
end

get_name(_) = tempname() # default: temporary file
function get_name(arg::AbstractString)
    parts = splitext(arg)
    isfolder = isempty(parts[2])
    if isfolder
        mkpath(arg)
        return tempname(arg)
    end
    mkpath(splitdir(arg)[1])
    return arg
end

# A file named by the caller is kept; a generated name in a temporary folder is not.
is_temporary(arg) = !(arg isa AbstractString) || isempty(splitext(arg)[2])

# Against the memory that is free now, not the total: other arrays of the same
# reconstruction and other processes already use part of it.
function is_enough_RAM_available(sz, datatype)
    ram_required = prod(sz) * sizeof(datatype) * 1.5
    return ram_required < Sys.free_memory()
end
