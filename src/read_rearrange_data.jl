# Create a global lock for file I/O operations
const io_lock = Base.ReentrantLock()

# output: [n_points_on_circle, n_fid, n_channels]
function read_data(c::Circle, channel_mixing_matrix=I, frequency_drift=nothing, datatype=ComplexF32)
    data = zeros(datatype, (c[:n_points_on_circle]), (c[:n_fid]), get_n_compressed_coils(c.info, channel_mixing_matrix))
    
    # Acquire the lock before file operations (faster to allow only one thread to access the file at a time)
    Base.lock(io_lock) do
        open_source(c[:filename]) do io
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
read_one_TI(io, headers, info) = sum(read_all_adcs.(io, headers)) ./ length(headers)

"""
Drift in Hz that the ADCs of average `ave` of one TI are corrected by. `head` is the first
head of that average, `allHeads` is [TI][average][adc]. The `mode` picks the navigator value:
- `:per_circle`: that of the first TI of the same average, for every TI of it, so the TIs of one acquisition share a frequency
- `:per_TI`: that of the TI itself
- `:per_circle_mean`: the mean over all TIs and averages of the circle
With a single TI, `:per_circle` and `:per_TI` are the same.
"""
function frequency_drift_for_average(mode, drifts, head, allHeads, ave)
    if mode == :per_circle
        get_frequency_drift_for_adc(drifts, allHeads[1][ave][1])
    elseif mode == :per_TI
        get_frequency_drift_for_adc(drifts, head)
    elseif mode == :per_circle_mean
        mean([get_frequency_drift_for_adc(drifts, allHeads[ti][a][1]) for ti in eachindex(allHeads) for a in eachindex(allHeads[ti])])
    else
        error("Unknown frequency drift mode: $mode")
    end
end

# headers [average][adc]
function read_one_TI_with_frequency_drift_correction(io, headers, info, frequency_drift, allHeads)
    (mode, drifts) = frequency_drift

    # heads [adc]
    function read_adcs_for_one_average(io, heads, ave)
        data = read_all_adcs(io, heads)

        head = first(heads)
        freq_drift = -frequency_drift_for_average(mode, drifts, head, allHeads, ave) # zb 300Hz
        frequency_drift_correction!(data, freq_drift, head, info)

        return data
    end

    data = sum(read_adcs_for_one_average.(io, headers, eachindex(headers))) ./ length(headers) # average over all averages

    return data
end

# headers [adc]
read_all_adcs(io, headers) = vcat((read_samples(io, head) for head in headers)...)

# flat headers, output: [kxt,cha]
function read_flat(info::ScanInfo)
    open_source(info[:filename]) do io
        vcat((read_samples(io, head) for head in info[:headers])...)
    end
end

# flat headers, output: array of [kxt,cha]
function read_direct(info::ScanInfo)
    open_source(info[:filename]) do io
        return [read_samples(io, head) for head in info[:headers]]
    end
end

function read_circles_flat(info::ScanInfo)
    circles = sort_into_circles(info);
    reshape2D(d) = reshape(d, (size(d,1) * size(d,2), size(d,3)))
    return vcat((reshape2D(read_data(c)) for c in circles)...)
end
