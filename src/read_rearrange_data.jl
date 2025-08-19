# Create a global lock for file I/O operations
const io_lock = Base.ReentrantLock()

# output: [n_points_on_circle, n_fid, n_channels]
function read_data(c::Circle, channel_mixing_matrix=I, frequency_drift=nothing, datatype=ComplexF32)
    data = zeros(datatype, (c[:n_points_on_circle]), (c[:n_fid]), get_n_compressed_coils(c.info, channel_mixing_matrix))
    
    # Acquire the lock before file operations (faster to allow only one thread to access the file at a time)
    Base.lock(io_lock) do
        open(c[:filename]) do io
            for (TI, heads) in enumerate(c.headers) # c.headers [TI][average][adc]
                data[:, TI:c[:n_TI]:end, :] .= read_reshape_one_TI(io, heads, c, channel_mixing_matrix, frequency_drift, c.headers)
            end
        end
    end
    
    return data
end

function read_reshape_one_TI(io, heads, info, channel_mixing_matrix, frequency_drift, allHeads)
    if isnothing(frequency_drift)
        data = read_one_TI(io, heads, info)
    else
        data = read_one_TI_with_frequency_drift_correction(io, heads, info, frequency_drift, allHeads)
    end

    data = @view data[1:info[:n_useful_adc_points], :]
    data *= channel_mixing_matrix

    data = reshape(data, info[:n_points_on_circle], :, get_n_compressed_coils(info, channel_mixing_matrix))
    return data
end

function get_n_compressed_coils(info, channel_mixing_matrix)
    if channel_mixing_matrix == I
        return info[:n_channels]
    end
    return size(channel_mixing_matrix, 2)
end

# headers [average][adc]
read_one_TI(io, headers, info) = sum(read_all_adcs.(io, headers, Ref(info))) ./ length(headers)

# headers [average][adc]
function read_one_TI_with_frequency_drift_correction(io, headers, info, frequency_drift, allHeads)
    (mode, drifts) = frequency_drift

    get_frequency_drift(head) = 
    if mode == :per_TI
        get_frequency_drift_for_adc(drifts, head)
    elseif mode == :per_circle_mean
        sum([get_frequency_drift_for_adc(drifts, allHeads[ti][ave][1]) for ti in eachindex(allHeads) for ave in eachindex(allHeads[ti])]) / length(allHeads)
    elseif mode == :per_circle
        get_frequency_drift_for_adc(drifts, allHeads[1][1][1])
    else
        error("Unknown frequency drift mode: $mode")
    end

    # heads [adc]
    function read_adcs_for_one_average(io, heads)
        data = read_all_adcs(io, heads, info)

        head = first(heads)
        freq_drift = -get_frequency_drift(head) # zb 300Hz
        frequency_drift_correction!(data, freq_drift, head, info)

        return data
    end

    data = sum(read_adcs_for_one_average.(io, headers)) ./ length(headers) # average over all averages

    return data
end

# headers [adc]
read_all_adcs(io, headers, info) = vcat((read_adc(io, head.data_position, info[:n_channels]) for head in headers)...)

function read_adc(io::IO, (start, adc_length), channels)
    adc = zeros(ComplexF32, adc_length, channels)
    seek(io, start)
    read!(io, adc)
    return @view adc[5:adc_length, :] # TODO check in ICE
end

# flat headers, output: [kxt,cha]
function read_flat(info::ScanInfo)
    open(info[:filename], "r") do io
        vcat((read_adc(io, head.data_position, info[:n_channels]) for head in info[:headers])...)
    end
end

# flat headers, output: array of [kxt,cha]
function read_direct(info::ScanInfo)
    open(info[:filename], "r") do io
        return [read_adc(io, head.data_position, info[:n_channels]) for head in info[:headers]]
    end
end

function read_circles_flat(info::ScanInfo)
    circles = sort_into_circles(info);
    reshape2D(d) = reshape(d, (size(d,1) * size(d,2), size(d,3)))
    return vcat((reshape2D(read_data(c)) for cs in circles for c in cs)...)
end
