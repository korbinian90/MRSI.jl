# A memory mapped object behaves as normal objects stored in RAM, however, 
# it is dynamically stored to disk when the RAM limit is reached.
# This allows working with extremely large objects as if they would fit in memory
function mmaped_image(sz, datatype, arg)
    if arg == false || (arg == :auto && is_enough_RAM_available(sz, datatype)) # no mmap
        return zeros(datatype, sz)
    end

    name = get_name(arg)
    return mmap(name, Array{datatype,5}, sz; shared=false)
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

function is_enough_RAM_available(sz, datatype)
    ram_available = Sys.total_memory() # in bytes
    ram_required = prod(sz) * sizeof(datatype) * 1.5
    return ram_required < ram_available
end
