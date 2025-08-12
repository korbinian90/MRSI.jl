"""
    csi = reconstruct(filename; datatype=ComplexF32, mmap=true, combine=true, ref_point_for_combine=5, do_noise_decorrelation=true, zero_fill=false, lipid_decon=nothing, old_headers=false, do_hamming_filter_z=true, noise_matrix_cholesky=nothing, ice=false, do_fov_shift=true, do_freq_cor=true, do_dens_comp=true, do_hamming_filter=true, conj_in_beginning=true, gradient_delay_us=[0, 0, 0])

Reconstructs a SIEMENS dat file

Set `mmap` to `false` to compute in RAM or a filename or folder for storing the temporary result array.
Coil combine is performed automatically for AC datasets.
Set `combine` to `false`|`true` to force coil combination (including normalization by the patrefscan).
Set `ice` to `true` to use calculated radii for density compensation instead of reading them from the headers.
Set `old_headers` to `true` for older dat files with part and circle stored in LIN
Set `lipid_decon` to `:L1` or `:L2` to perform lipid decontamination.
Set `n_compressed_coils` to `:from_dat` or the number of compressed coils. `0` to disable coil compression. 
Set `gradient_delay` to [[x1,y1], [x2,y2], [x3,y3]] to apply a gradient delay correction
For lipid decontamination, pass the filenames of Float32 raw files via `lipid_mask` and `brain_mask`.
Alternatively, use `lipid_mask=:from_spectrum`. If nothing is provided, a full mask is used.
Set settings for lipid decontamination: `L2_beta=0.1f0`, `L1_n_loops=5`

    csi, info = reconstruct(filename, type; options...)

Reconstruction without coil combination.
`type` can be `:ONLINE` or `:PATREFSCAN`
`info` is a `Dict` containing scan information.
"""
function reconstruct(file::AbstractString; combine=true, ref_point_for_combine=5, do_noise_decorrelation=true, zero_fill=false, lipid_decon=nothing, old_headers=false, do_hamming_filter_z=true, n_compressed_coils=:from_dat, frequency_drift_correction=:per_TI, kw...)
    kw = Dict{Symbol,Any}(kw...) # required to modify kw
    scan_info = read_scan_info(file, old_headers)

    if !isnothing(frequency_drift_correction) && haskey(scan_info, :PHASCOR)
        kw[:frequency_drift] = (frequency_drift_correction, get_frequency_drift_with_positions(scan_info))
    end

    if !haskey(kw, :channel_mixing_matrix)
        kw[:channel_mixing_matrix] = coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils, do_noise_decorrelation, old_headers)
    end

    csi_list = []
    for i_rep = 1:scan_info[:ONLINE][:n_rep]
        csi = reconstruct_repetition(scan_info, i_rep; lipid_decon, combine, ref_point_for_combine, do_hamming_filter_z, zero_fill, kw...)
        push!(csi_list, csi)
    end

    if length(csi_list) == 1
        return csi_list[1]
    else
        return csi_list
    end
end

function reconstruct_repetition(scan_info, i_rep; lipid_decon=nothing, combine=true, ref_point_for_combine=5, zero_fill=false, brain_mask=nothing, do_B0_correction=false, kw...)
    csi = reconstruct(scan_info[:ONLINE]; i_rep, kw...)
    refscan = reconstruct(scan_info[:PATREFSCAN]; i_rep, kw...)

    if !isnothing(lipid_decon)
        if isnothing(brain_mask)
            brain_mask = brain_mask_from_csi(csi, refscan, scan_info[:ONLINE])
        end
        lipid_suppression!(csi, brain_mask, scan_info[:ONLINE]; type=lipid_decon, kw...)
    end

    if combine == true
        csi = coil_combine(csi, refscan; ref_point_for_combine)
        GC.gc() # Garbage collection should delete the temporary mmap file
    end

    if do_B0_correction
        B0 = calculate_B0(refscan, scan_info[:PATREFSCAN][:dwelltime])
        B0_correction_fids!(csi, B0, scan_info[:ONLINE][:dwelltime])
    end

    if zero_fill
        filled_size = (size(csi)[1:3]..., scan_info[:ONLINE][:vec_size], size(csi, 5))
        csi = PaddedView(0, csi, filled_size)
    end
    return csi
end

function reconstruct(info::ScanInfo; datatype=ComplexF32, mmap=:auto, i_rep=1, kw...)
    sz = (info[:n_frequency], info[:n_frequency], info[:n_part], info[:n_fid], get_channel_size(info, kw))
    csi = mmaped_image(sz, datatype, mmap)
    circle_array = sort_into_circles(info, i_rep)

    slice_lock = ReentrantLock()

    p = Progress(sum(length.(circle_array))) # Progress bar
    for part in circle_array
        for circle in part

            rec = reconstruct(circle; datatype, kw...)
            Base.lock(slice_lock) do
                selectdim(csi, 3, circle[:part]) .+= rec
            end

            next!(p) # Progress bar
        end
    end

    fft_slice_dim!(csi)

    return csi
end

# Returns [n_freq, n_phase, n_points, n_channels]
function reconstruct(c::Circle; datatype=ComplexF32, channel_mixing_matrix=I(c[:n_channels]), ice=false, do_fov_shift=true, do_freq_cor=true, do_dens_comp=true, do_hamming_filter=true, do_hamming_filter_z=true, conj_in_beginning=true, gradient_delay_us=[12.42+10.27im, 12.38+10.75im, 10.14+8.99im], frequency_offset_correction_fill_factor=2, frequency_drift=nothing, kw...)
    kdata = read_data(c, channel_mixing_matrix, frequency_drift, datatype)

    if do_fov_shift
        fov_shift!(kdata, c, gradient_delay_us)
    end
    if conj_in_beginning
        kdata = conj.(kdata)
    end
    if do_freq_cor
        frequency_offset_correction!(kdata, c; fill_factor=frequency_offset_correction_fill_factor)
    end
    if do_dens_comp
        density_compensation!(kdata, c; do_hamming_filter, do_hamming_filter_z, ice)
    end

    csi = fourier_transform(kdata, c, gradient_delay_us)

    return csi
end

function get_channel_size(info::ScanInfo, kw)
    if haskey(kw, :channel_mixing_matrix) && kw[:channel_mixing_matrix] != I
        return size(kw[:channel_mixing_matrix], 2)
    end
    return info[:n_channels]
end

function reconstruct_all(file::AbstractString; options...)
    scan_info = read_scan_info(file)
    options = Dict{Symbol, Any}(options...)
    do_noise_decorrelation = !haskey(options, :do_noise_decorrelation) || options[:do_noise_decorrelation]
    n_compressed_coils = if haskey(options, :n_compressed_coils)
        options[:n_compressed_coils]
    else
        scan_info[:n_compressed_coils]
    end
    options[:channel_mixing_matrix] = MRSI.coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils, do_noise_decorrelation)

    csi_list = []
    refscan_list = []
    for i_rep in 1:scan_info[:ONLINE][:n_rep]
        csi = reconstruct(scan_info[:ONLINE]; i_rep, options...)
        refscan = reconstruct(scan_info[:PATREFSCAN]; i_rep, options...)
        push!(csi_list, csi)
        push!(refscan_list, refscan)
    end
    if length(csi_list) == 1
        csi = csi_list[1]
        refscan = refscan_list[1]
    else
        csi = csi_list
        refscan = refscan_list
    end

    combined = reconstruct(file; options...) * 1e5

    return csi, refscan, combined
end

function reconstruct_uncombined(scan_info::MeasurementInfo; scans=[:ONLINE, :PATREFSCAN], options...)
    options = Dict{Symbol, Any}(options...)
    do_noise_decorrelation = !haskey(options, :do_noise_decorrelation) || options[:do_noise_decorrelation]
    n_compressed_coils = if haskey(options, :n_compressed_coils)
        options[:n_compressed_coils]
    else
        scan_info[:n_compressed_coils]
    end
    options[:channel_mixing_matrix] = MRSI.coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils, do_noise_decorrelation)

    reco_scans = Dict{Symbol, Any}()
    for scan in scans
        reco_scans[scan] = []
        for i_rep in 1:scan_info[:ONLINE][:n_rep]
            csi = reconstruct(scan_info[scan]; i_rep, options...)
            push!(reco_scans[scan], csi)
        end
        if length(reco_scans[scan]) == 1
            reco_scans[scan] = reco_scans[scan][1]
        end
    end

    return reco_scans
end
