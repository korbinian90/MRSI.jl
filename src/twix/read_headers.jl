"""
    headers, ended = read_scan_headers_with_end(filename; scan=nothing)

The scan headers by type, and whether the measurement ends regularly: with an ACQEND scan
that follows on from the last scan, its scan counter being the largest one plus one.
Otherwise the acquisition stopped early (user stop, failure, cut file). A scan that the
file cuts off in the middle of its data is not a header: it was never acquired completely.
"""
function read_scan_headers_with_end(filename; scan=nothing)
    scan_headers = Dict()
    ended = false
    max_counter = 0
    open(filename) do io
        next_header_position, scan_end = read_scan_positions!(io; scan)
        scan_end = min(scan_end, filesize(filename))

        while next_header_position + 192 <= scan_end # stop reading without ACQEND, 192 bytes are the shortest scan
            header_start = next_header_position
            seek(io, header_start)
            head, next_header_position = read(io, ScanHeaderVD)
            next_header_position > scan_end && break
            seek(io, header_start + 8)
            counter = Int(read(io, UInt32))
            if head.mask[1] # signals ACQEND
                ended = counter == max_counter + 1
                break
            end
            store_header!(scan_headers, head)
            max_counter = max(max_counter, counter)
        end

    end
    return scan_headers, ended
end

read_scan_headers(filename; scan=nothing) = first(read_scan_headers_with_end(filename; scan))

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
