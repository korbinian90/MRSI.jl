function read_scan_headers(filename; scan=nothing)
    scan_headers = Dict()
    open(filename) do io
        next_header_position, scan_end = read_scan_positions!(io; scan)

        while next_header_position + 128 < scan_end # stop reading without ACQEND
            seek(io, next_header_position)
            head, next_header_position = read(io, ScanHeaderVD)            
            if head.mask[1] # signals ACQEND
                break
            end
            store_header!(scan_headers, head)
        end

    end
    return scan_headers
end

function read_scan_positions!(io; scan=nothing)
    file_header = read(io, HeaderInfo)
    
    # default to last scan if not specified
    if isnothing(scan)
        offset = file_header.meas_offset[end]
        scan_end = offset + file_header.meas_length[end]
    else
        offset = file_header.meas_offset[scan]
        scan_end = offset + file_header.meas_length[scan]
    end
    
    seek(io, offset)
    # skip twix header
    twix_length = read(io, UInt32)
    first_header = offset + twix_length

    return first_header, scan_end
end

function store_header!(headers, head)
    if haskey(headers, head.type)
        push!(headers[head.type], head)
    else
        headers[head.type] = [head]
    end
end

function checkVD(filename)
    startints = zeros(UInt32, 2)
    read!(filename, startints)
    return startints[1] < 10_000 && startints[2] <= 64
end

function get_scan_mask(bytes)
    str = join(reverse.(bitstring.(bytes)))
    return [c == '1' for c in str]
end

function scan_info(mask)
    if mask[26]
        return :NOISADJSCAN
    elseif mask[24]
        return :PATREFANDIMASCAN
    elseif mask[23]
        return :PATREFSCAN
    elseif mask[22]
        return :PHASCOR
    elseif mask[6]
        return :SYNCDATA
    elseif mask[2]
        return :RTFEEDBACK
    elseif mask[4]
        return :ONLINE
    elseif mask[1]
        return :ACQEND
    end
    return :OTHER
end
