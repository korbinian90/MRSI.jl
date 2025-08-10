function read_scan_headers(filename, n_channels; scan=nothing)
    scan_headers = Dict()
    open(filename) do io
        seek_to_first_scan_header!(io; scan)
        while true
            scan = read(io, ScanHeaderVD)
            if scan.mask[1] # signals ACQEND
                break
            end
            store_header!(scan_headers, scan)
            seek_to_next_header!(io, scan.data_position, n_channels)
        end
    end
    return scan_headers
end

function seek_to_first_scan_header!(io; scan=nothing)
    file_header = read(io, HeaderInfo)
    # default to last scan if not specified
    if isnothing(scan)
        offset = file_header.meas_offset[end]
    else
        offset = file_header.meas_offset[scan]
    end
    seek(io, offset)
    # skip twix header
    header_length = read(io, UInt32)
    seek(io, offset + header_length)
end

function store_header!(headers, head)
    if haskey(headers, head.type)
        push!(headers[head.type], head)
    else
        headers[head.type] = [head]
    end
end

function seek_to_next_header!(io, (start, n_adc), n_channels)
    n_bytes = n_adc * n_channels * 8
    seek(io, start + n_bytes)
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
