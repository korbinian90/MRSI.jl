function coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils=:from_dat, do_noise_decorrelation=true, old_headers=false)
    if n_compressed_coils isa Number
        scan_info[:n_compressed_coils] = n_compressed_coils
    end

    channel_mixing_matrix = if 0 < scan_info[:n_compressed_coils] < scan_info[:ONLINE][:n_channels]
        haskey(scan_info, :PATREFANDIMASCAN) || error("Coil compression needs a PATREFANDIMASCAN, and the measurement has none")
        calculate_coil_compression_matrix(scan_info[:PATREFANDIMASCAN])
    else
        I(scan_info[:ONLINE][:n_channels])
    end

    # The NOISADJSCAN is optional: a short water-reference acquisition can be
    # measured without one, and then there is nothing to decorrelate against.
    if do_noise_decorrelation && haskey(scan_info, :NOISADJSCAN)
        noise_matrix_cholesky = noise_decorrelation(scan_info, channel_mixing_matrix)
        channel_mixing_matrix /= noise_matrix_cholesky
    elseif do_noise_decorrelation
        @warn "No NOISADJSCAN in this measurement: skipping the noise decorrelation"
    end

    return channel_mixing_matrix
end

function noise_decorrelation(scan_info, channel_mixing_matrix)
    noise = read_flat(scan_info[:NOISADJSCAN]) * channel_mixing_matrix

    noise_correlation = calculate_noise_correlation(noise)

    noise_matrix_cholesky = cholesky(noise_correlation * noise_scaling_factor(scan_info) / 2).U

    return noise_matrix_cholesky
end

function calculate_noise_correlation(data, start_at_point=19)
    start_at_point = min(max(start_at_point, 1), size(data, 1)) # between 1 and size(data, 1)
    data = @view data[start_at_point:end, :]

    correlation = (1 / size(data, 1)) * (data' * data)

    return correlation
end

# This is not required for the combined scan, since it is applied in refscan and image scan and is divided out in the end
function noise_scaling_factor(scan_info)
    return 1
    # header = header_first_circle(scan_info)

    # noise_dwelltime = 10000 # currently hard-coded since it is not written in sequence
    # n_TI = max(header[:n_TI], 1) # workaround: n_TI is not set in header for old sequences
    
    # online_dwelltime = scan_info[:ONLINE][:dwelltime]
    # points = get_n_points_on_circle(header, scan_info[:ONLINE][:oversampling_factor])    

    # return  noise_dwelltime / (online_dwelltime * n_TI / points)
end

function header_first_circle(scan_info)
    for head in scan_info[:ONLINE][:headers]
        if head[:circle] == 1
            return head
        end
    end
end
