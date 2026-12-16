"""
    csi = reconstruct(scan_info::MeasurementInfo; datatype=ComplexF32, mmap=:auto, combine=true, ref_point_for_combine=5, do_noise_decorrelation=:auto, zero_fill=false, lipid_decon=nothing, do_hamming_filter_z=true, online=false, do_fov_shift=true, do_freq_cor=true, do_dens_comp=true, do_hamming_filter=true, conj_in_beginning=true, gradient_delay_us=[12.42+10.27im, 12.38+10.75im, 10.14+8.99im])

Reconstructs a CRT-MRSI measurement, for example `reconstruct(read_mrd(filename))` for an MRD stream file. The raw
file adapter package adds `reconstruct(filename; options...)` for raw files, which also takes the options of its
`read_scan_info`.

Set `mmap` to `:auto` (default: map to a temporary file if the array does not fit into free memory), `false` (RAM), `true` (always map), or a folder for the temporary file.
Set `datatype` to the desired output type (default: `ComplexF32`).
Coil combine is performed automatically for AC datasets. Set `combine=true` (default) to combine the channels (including normalization by the reference scan), or `false` to keep them separate.
Set `ref_point_for_combine=5` (default) to choose the reference point for coil combination.
Set `coil_weights` to the result of `coil_combine_weights(refscan)` to combine with those instead of deriving new ones from the reference scan.
Set `coil_reference=:auto` (default) to take the coil reference as the online reconstruction does: the reference scan, else the prescan at FID point 2 brought onto the MRSI grid (see `prescan_coil_reference`), else a single channel is passed on unchanged, and several channels without a reference are an error. `:refscan` and `:prescan` insist on one of them.
Set `combine_method=:musical` (default) for sensitivity-corrected MUSICAL, or `:phase_only` to apply only the refscan phase (`|weights|=1`), which matches the MATLAB reference `MRSI_Reconstruction.m` single-channel "Phase VC" branch.
Set `online=false` (default) to read radii for density compensation from headers, or `true` to use calculated radii.
Set `old_headers=:auto` (default) to detect the header layout from the data; `false` forces the newer layout, `true` the older one with part and circle stored in LIN.
Set `strict=false` (default) to leave out circles the acquisition did not finish and to zero-fill an incomplete last repetition, with a warning; `true` raises instead. A last repetition of a measurement that did not end regularly (stopped, failed or cut) is dropped with a warning either way.
Set `lipid_decon=nothing` (default), or `:L1`/`:L2` to perform lipid decontamination.
Set `n_compressed_coils=:from_dat` (default), or specify the number of compressed coils. Use `0` to disable coil compression.
Set `do_noise_decorrelation=:auto` (default) to decorrelate when the measurement has a noise scan, `true` to require one, or `false` to skip it.
Set `gradient_delay_us=[12.42+10.27im, 12.38+10.75im, 10.14+8.99im]` (default, length-3) to apply gradient delay correction, or deactivate with `[0,0,0]`. Pass a complex vector of length `n_circles` to apply a per-ring delay.
Set `do_hamming_filter=true` (default) to apply a Hamming filter in-plane.
Set `do_hamming_filter_z` to `true`/`:online` (default, per-partition scalar in k-space), `:matlab` (post-FT, pre-coil-combine), or `false` to disable.
Set `kspace_window=:hamming`, `:hann` or `:none` to choose the window of both filters; the default is the window the protocol states (`stated_kspace_window`), Hamming where it states none. `:hann` is Hann in plane, zero at the edge of k-space, with the Hamming kernel along z; `:none` is no window.
Set `do_fov_shift=true` (default) to apply FOV shift correction.
Set `fov_shift_rotation=:siemens` (default) or `:matlab_legacy` (Part1 MATLAB parity); see `fov_shift!`.
Set `do_freq_cor=true` (default) to apply frequency correction.
Set `unalias_lipids=true` (default) to roll lipids that alias above water at their true frequency; only acts when the spectrum does not reach 1.3 ppm.
Set `larmor_frequency` to reconstruct as if measured at that Larmor frequency in Hz (a test hook: 7 T data with the 10.5 T frequency gets the 10.5 T ppm scale).
Set `do_dens_comp=true` (default) to apply density compensation.
Set `conj_in_beginning=true` (default) to conjugate k-space data at the beginning.
Set `zero_fill=false` (default) to disable zero-filling; set to `true` to enable.
For lipid decontamination the lipid mask is derived from the spectra. Pass a `brain_mask` array, or leave it out to derive one from the reference scan; without a reference scan `brain_mask` is required.
Set settings for lipid decontamination: `L2_beta=0.2f0`, `L1_n_loops=5`.

    csi = reconstruct(filename; options...)
"""
function reconstruct(scan_info::MeasurementInfo; larmor_frequency=nothing, kw...)
    kw = renamed_options(kw)
    override_larmor_frequency!(scan_info, larmor_frequency)

    kw = handle_prescans(scan_info; kw...)

    csi_list = [reconstruct_repetition(scan_info, i_rep; kw...) for i_rep in 1:scan_info[:mrsi][:n_rep]]

    if length(csi_list) == 1
        return csi_list[1]
    else
        return csi_list
    end
end

"""
Reconstruct as if the measurement had this Larmor frequency, in Hz. Every scan
type shares the general info, so one write reaches every circle.
"""
function override_larmor_frequency!(scan_info::MeasurementInfo, larmor_frequency)
    isnothing(larmor_frequency) && return scan_info
    @warn "Larmor frequency overridden: $(scan_info[:larmor_frequency]) Hz in the header, using $(larmor_frequency) Hz"
    scan_info[:larmor_frequency] = Float64(larmor_frequency)
    return scan_info
end

# What a stream reconstruction finished before the stream ended, each part checked to be what the whole
# measurement gives: the channel mixing matrix and frequency drift of `handle_prescans`, the prescan images, per
# repetition the MRSI grid (see `reconstruct(::ScanInfo)`), and per finished repetition its entries of the result
Base.@kwdef struct EarlyResults
    channel_mixing_matrix::Any = nothing
    frequency_drift::Any = nothing
    prescan::Any = nothing
    grids::Dict{Int,Any} = Dict{Int,Any}()
    repetitions::Dict{Int,Dict{Symbol,Any}} = Dict{Int,Dict{Symbol,Any}}()
end

function handle_prescans(scan_info::MeasurementInfo, early=EarlyResults(); frequency_drift_correction=FREQUENCY_DRIFT_DEFAULTS.correction, n_compressed_coils=:from_dat, do_noise_decorrelation=:auto, old_headers=false, kw...)
    kw = Dict{Symbol,Any}(kw...) # required to modify kw
    haskey(kw, :frequency_drift_reference) && (kw[:frequency_drift_reference] = renamed_reference(kw[:frequency_drift_reference]))
    kw[:frequency_drift_correction] = frequency_drift_correction # stays in kw, where the provenance reads the options used
    check_frequency_drift_options(; correction=frequency_drift_correction,
        estimator=get(kw, :frequency_drift_estimator, FREQUENCY_DRIFT_DEFAULTS.estimator),
        reference=get(kw, :frequency_drift_reference, FREQUENCY_DRIFT_DEFAULTS.reference))

    if haskey(scan_info, :freqdrift) && !isnothing(frequency_drift_correction)
        @info "Using frequency drift correction: $frequency_drift_correction"
        kw[:frequency_drift] = isnothing(early.frequency_drift) ?
            (frequency_drift_correction, get_frequency_drift_with_positions(scan_info; kw...)) : early.frequency_drift
    else
        @info "No frequency drift correction"
    end

    if !haskey(kw, :channel_mixing_matrix)
        kw[:channel_mixing_matrix] = isnothing(early.channel_mixing_matrix) ?
            coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils, do_noise_decorrelation, old_headers) :
            early.channel_mixing_matrix
    end

    return kw
end

function reconstruct_repetition(scan_info, i_rep; lipid_decon=nothing, combine=true, ref_point_for_combine=5, combine_method=:musical, coil_reference=:auto, coil_weights=nothing, zero_fill=false, brain_mask=nothing, do_B0_correction=false, do_hamming_filter_z=true, kspace_window=default_kspace_window(scan_info), mrsi_grid=nothing, kw...)
    # The reference scan is optional: a short water-reference acquisition can be
    # measured without one.
    has_refscan = haskey(scan_info, :reference)
    check_B0_reference(do_B0_correction, has_refscan)
    weight_source = resolved_coil_weight_source(scan_info, combine, coil_weights, coil_reference, get_channel_size(scan_info[:mrsi], kw))
    weight_source === :single_channel &&
        @warn "No reference scan in this measurement: the single channel needs no coil reference and is passed on"
    weight_source === :prescan && !has_refscan && reference_scan_expected(scan_info) &&
        @warn "The protocol announces a reference scan that was not acquired: the prescan is the coil reference"

    refscan = has_refscan ? reconstruct(scan_info[:reference]; i_rep, do_hamming_filter_z, kspace_window, kw...) : nothing
    csi = reconstruct(scan_info[:mrsi]; i_rep, grid=mrsi_grid, do_hamming_filter_z, kspace_window, kw...)

    if !isnothing(lipid_decon)
        if isnothing(brain_mask)
            # The mask is derived from the water reference, so without a
            # reference scan the caller has to supply `brain_mask` itself.
            has_refscan || throw(ArgumentError("lipid_decon needs a brain_mask when the measurement has no reference scan"))
            brain_mask = brain_mask_from_csi(csi, refscan, scan_info[:mrsi])
        end
        lipid_suppression!(csi, brain_mask, scan_info[:mrsi]; type=lipid_decon, kw...)
    end

    if applies_matlab_z_apodization(do_hamming_filter_z, size(csi, 3))
        kspace_window_z!(csi, kspace_window)
    end

    if weight_source === :supplied
        # Weights from another pass (a water reference), so no refscan is needed.
        csi = apply_coil_weights_and_combine(csi, coil_weights)
        GC.gc() # Garbage collection should delete the temporary mmap file
    elseif weight_source === :prescan
        reference = prescan_coil_reference(scan_info; do_hamming_filter_z, kspace_window, kw...)
        csi = coil_combine(csi, reference; ref_point_for_combine=PRESCAN_REFERENCE_POINT, combine_method)
        GC.gc() # Garbage collection should delete the temporary mmap file
    elseif weight_source === :single_channel
        csi = dropdims(csi; dims=5)
    elseif !isnothing(weight_source)
        csi = coil_combine(csi, refscan; ref_point_for_combine, combine_method)
        GC.gc() # Garbage collection should delete the temporary mmap file
    end

    if do_B0_correction
        B0 = calculate_B0(refscan, scan_info[:reference][:dwelltime])
        B0_correction_fids!(csi, B0, scan_info[:mrsi][:dwelltime])
    end

    return zero_fill ? zero_filled(csi, scan_info[:mrsi]) : csi
end

# The FIDs zero-filled to the spectral points of the scan
zero_filled(csi, info) = PaddedView(0, csi, (size(csi)[1:3]..., info[:vec_size], size(csi, 5))[1:ndims(csi)])

function resolved_coil_weight_source(scan_info, combine, coil_weights, coil_reference, n_channels)
    source = coil_weight_source(scan_info, combine == true, !isnothing(coil_weights), coil_reference, n_channels)
    source === :unavailable && throw(no_coil_reference_error(scan_info, n_channels))
    return source
end

"""
    reconstruct(info::ScanInfo; i_rep=1, grid=nothing, kw...)

One repetition of a scan. `grid` holds the repetition's circles already added by `add_circles!` into an
`allocate_grid`, as a stream reconstruction collects them while the scan runs.
"""
function reconstruct(info::ScanInfo; i_rep=1, grid=nothing, kw...)
    kw = renamed_options(kw)
    check_fov_shift_rotation(get(kw, :fov_shift_rotation, :siemens))
    check_kspace_window(get(kw, :kspace_window, :hamming))
    if isnothing(grid)
        grid = allocate_grid(info; kw...)
        add_circles!(first(grid), sort_into_circles(info, i_rep); kw...)
    end
    csi, mapped = grid
    fft_slice_dim!(csi)
    sync_mapped!(csi, mapped)

    return csi
end

# The image of one repetition before the slice FFT, with its memory map (see `allocate_image`)
allocate_grid(info::ScanInfo; datatype=ComplexF32, mmap=:auto, kw...) =
    allocate_image((info[:n_frequency], info[:n_frequency], info[:n_part], info[:n_fid], get_channel_size(info, kw)),
                   datatype, mmap)

"""
    add_circles!(grid, circles; datatype=ComplexF32, show_progress=true, kw...)

Reconstruct each circle and add it into its partition of `grid`. The circles of one partition are added in the
order given, which fixes the floating-point sum.
"""
add_circles!(grid, circles; datatype=ComplexF32, show_progress=true, kw...) =
    accumulate_into_grid!(grid, [circle[:part] for circle in circles], circles; show_progress) do circle
        reconstruct(circle; datatype, kw...)
    end

"""
    accumulate_into_grid!(reconstruct_circle, target, slices, circles; budget)

Reconstruct each circle and add it into `selectdim(target, 3, slice)`. Summing the
per-circle transforms is where the regridding onto the Cartesian grid happens.

Circles are reconstructed a chunk at a time over `Threads.nthreads()`, and the
chunk is sized to keep the circles held between accumulations inside `budget`;
one circle larger than that falls back to one at a time.
"""
function accumulate_into_grid!(reconstruct_circle, target, slices, circles;
        budget=256 * 1024^2, desc="reconstruct: ", show_progress=true)
    isempty(circles) && return target

    sz = size(target)
    per_circle = prod(sz[1:2]) * prod(sz[4:end]) * sizeof(eltype(target))
    chunk = clamp(cld(budget, max(per_circle, 1)), 1, 8 * Threads.nthreads())
    buffers = Vector{Any}(undef, chunk)

    progress = Progress(length(circles); desc, enabled=show_progress)
    for chunk_start in 1:chunk:length(circles)
        chunk_stop = min(chunk_start + chunk - 1, length(circles))

        # chunked rather than one @threads loop with a lock: several circles land on
        # the same slice, and summing them in a fixed order makes the output exactly
        # reproducible instead of thread-count dependent. A lock would be simpler if
        # that ever stops mattering.
        Threads.@threads for k in chunk_start:chunk_stop
            buffers[k-chunk_start+1] = reconstruct_circle(circles[k])
        end
        for k in chunk_start:chunk_stop
            selectdim(target, 3, slices[k]) .+= buffers[k-chunk_start+1]
        end

        ProgressMeter.update!(progress, chunk_stop)
    end
    finish!(progress)
    return target
end

# Gradient delays in us, calibrated at 7 T; the only calibration, used at every field and nucleus.
const GRADIENT_DELAY_US = [12.42 + 10.27im, 12.38 + 10.75im, 10.14 + 8.99im]
const NO_GRADIENT_DELAY_US = [0.0 + 0.0im, 0.0 + 0.0im, 0.0 + 0.0im]

# Returns [n_freq, n_phase, n_points, n_channels]
function reconstruct(c::Circle; datatype=ComplexF32, channel_mixing_matrix=I(c[:n_channels]), online=false, do_fov_shift=true, do_freq_cor=true, do_dens_comp=true, do_hamming_filter=true, do_hamming_filter_z=true, kspace_window=default_kspace_window(c.info), effective_area=true, conj_in_beginning=true, gradient_delay_us=GRADIENT_DELAY_US, frequency_offset_correction_fill_factor=2, unalias_lipids=true, frequency_drift=nothing, fov_shift_rotation::Symbol=:siemens, resample=nothing, kw...)
    online = first(renamed_options(online, kw))
    do_hamming_filter_z = renamed_mode(do_hamming_filter_z)
    kdata = read_data(c, channel_mixing_matrix, frequency_drift, datatype)

    if do_fov_shift
        fov_shift!(kdata, c, gradient_delay_us; fov_shift_rotation)
    end
    if conj_in_beginning
        kdata = conj.(kdata)
    end
    if do_freq_cor
        frequency_offset_correction!(kdata, c; fill_factor=frequency_offset_correction_fill_factor, unalias_lipids)
    end
    if do_dens_comp
        density_compensation!(kdata, c; do_hamming_filter, do_hamming_filter_z, kspace_window, online, effective_area)
    end

    csi = fourier_transform(kdata, c, gradient_delay_us, resample)

    return csi
end

function get_channel_size(info::ScanInfo, kw)
    if haskey(kw, :channel_mixing_matrix) && kw[:channel_mixing_matrix] != I
        return size(kw[:channel_mixing_matrix], 2)
    end
    return info[:n_channels]
end

function reconstruct_uncombined(scan_info::MeasurementInfo; scans=[:mrsi, :reference, :prescan], kw...)
    kw = handle_prescans(scan_info; renamed_options(kw)...)

    reco_scans = Dict{Symbol, Any}()
    for scan in scans
        if haskey(scan_info, scan)
            reco_scans[scan] = [reconstruct(scan_info[scan]; i_rep, kw...) for i_rep in 1:scan_info[scan][:n_rep]]
        end
    end

    return reco_scans
end

# The prescan goes to FIRE without the Hamming windows, as on the scanner; they only shape the MRSI data.
unfiltered_prescan_kw(kw) = merge(kw, Dict{Symbol,Any}(:do_hamming_filter => false, :do_hamming_filter_z => false))

reconstruct_online(scan_info::MeasurementInfo; kw...) = reconstruct_online(scan_info, EarlyResults(); kw...)

function reconstruct_online(scan_info::MeasurementInfo, early::EarlyResults; prescan=true,
        provenance=nothing, hash_input=false, larmor_frequency=nothing, kw...)
    online, kw = online_options(scan_info; larmor_frequency, kw...)
    # handle_prescans consumes these, but the record and the replay need them
    prescan_options = (; (k => kw[k] for k in (:n_compressed_coils, :do_noise_decorrelation, :old_headers) if haskey(kw, k))...)
    kw = handle_prescans(scan_info, early; kw...)

    reco_scans = Dict{Symbol, Any}()
    if haskey(scan_info, :prescan) && prescan
        reco_scans[:prescan] = isnothing(early.prescan) ? prescan_images(scan_info, online, kw) : early.prescan
    end
    # combine_patrefscan takes an RSOS over channels and discards the phase, so
    # the uncombined scans are kept as well: B0 estimation needs the phase.
    # The reference scan is optional, so both keys stay absent without one.
    haskey(scan_info, :reference) || @warn "No reference scan in this measurement: no reference scan is returned"
    n_rep = maximum(scan_info[scan][:n_rep] for scan in (:reference, :mrsi) if haskey(scan_info, scan))
    repetitions = [get(early.repetitions, i_rep) do
                       online_repetition(scan_info, i_rep, online, kw; grid=get(early.grids, i_rep, nothing))
                   end for i_rep in 1:n_rep]
    for (key, scan) in (:reference_uncombined => :reference, :reference => :reference, :mrsi => :mrsi)
        haskey(scan_info, scan) && (reco_scans[key] = [repetitions[i_rep][key] for i_rep in 1:scan_info[scan][:n_rep]])
    end

    if !isnothing(provenance)
        # kw has already been through handle_prescans, so drop the two entries that
        # are computed data rather than settings
        passed = merge(Base.structdiff(NamedTuple(kw), (; frequency_drift=0, channel_mixing_matrix=0)), prescan_options)
        # An explicit keyword, so it is not in kw; the replay needs it.
        isnothing(larmor_frequency) || (passed = merge(passed, (; larmor_frequency)))
        plan = reconstruction_plan(:online, scan_info; online, data_channels=get_channel_size(scan_info[:mrsi], kw), passed...)
        write_provenance(provenance, online_provenance(plan, scan_info, reco_scans[:mrsi];
            call=reproduce_block("reconstruct_online", replay_source(scan_info), merge((; online), passed)),
            hash_input))
    end

    return reco_scans
end

# The entries of repetition `i_rep` in the result of `reconstruct_online`, from the options it passes on
function online_repetition(scan_info, i_rep, online, kw; grid=nothing)
    entries = Dict{Symbol,Any}()
    if haskey(scan_info, :reference) && i_rep <= scan_info[:reference][:n_rep]
        entries[:reference_uncombined] = reconstruct(scan_info[:reference]; i_rep, online, kw...)
        entries[:reference] = combine_patrefscan(entries[:reference_uncombined])
    end
    if i_rep <= scan_info[:mrsi][:n_rep]
        entries[:mrsi] = reconstruct_repetition(scan_info, i_rep; online, mrsi_grid=grid, kw...)
    end
    return entries
end

# The prescan images, one per repetition. Acquired before the first drift readout, so there is no drift to correct.
prescan_images(scan_info, online, kw) =
    [combine_prescan(reconstruct(scan_info[:prescan]; i_rep, online, unfiltered_prescan_kw(kw)..., frequency_drift=nothing))
     for i_rep in 1:scan_info[:prescan][:n_rep]]

"""
    online, options = online_options(scan_info; online=true, larmor_frequency=nothing, kw...)

The options of `reconstruct_online` for this measurement: the caller's, and where the caller does not choose, the
protocol's. Fails before any data is read when several channels have no coil reference.
"""
function online_options(scan_info::MeasurementInfo; online=true, larmor_frequency=nothing, kw...)
    online, kw = renamed_options(online, kw)
    is_density_weighted(scan_info[:mrsi]) &&
        error("This scan is density weighted: `reconstruct_online` transforms equidistant partitions only")
    override_larmor_frequency!(scan_info, larmor_frequency)
    # The protocol's correction switches are the defaults, where the caller
    # does not choose: frequency offset, frequency drift and gradient delay.
    kw = Dict{Symbol,Any}(kw...)
    if !haskey(kw, :frequency_drift_correction) && !scan_info[:protocol_do_freq_drift_correction]
        kw[:frequency_drift_correction] = nothing
    end
    # requested by the protocol, or by the caller, without a drift readout to fit
    !isnothing(get(kw, :frequency_drift_correction, :protocol)) && !haskey(scan_info, :freqdrift) &&
        @warn "Frequency drift correction requested, but no drift readouts arrived: no drift correction"
    if !haskey(kw, :do_freq_cor) && !scan_info[:protocol_do_freq_offset_correction]
        kw[:do_freq_cor] = false
    end
    if !haskey(kw, :gradient_delay_us) && !scan_info[:protocol_do_grad_delay_correction]
        kw[:gradient_delay_us] = NO_GRADIENT_DELAY_US
    end
    if !haskey(kw, :do_hamming_filter_z)
        kw[:do_hamming_filter_z] = :online
    end
    # The channels are combined as the protocol asks (combination mode, uncombined images, an expected patref).
    if !haskey(kw, :combine)
        kw[:combine] = default_combine(scan_info; kw...)
        warn_no_combination(scan_info, kw[:combine], data_channels(scan_info; kw...))
    end
    # fail before the drift fit and the coil compression when several channels have no coil reference
    resolved_coil_weight_source(scan_info, kw[:combine], get(kw, :coil_weights, nothing), get(kw, :coil_reference, :auto),
                                data_channels(scan_info; kw...))
    return online, kw
end

"""
    reco = reconstruct_deuterium(scan_info; n_fid=nothing, gyromagnetic_ratio=:auto, density_weighted=:auto,
                                 gradient_delay_us=:protocol, datatype=ComplexF32, mmap=false, kw...)

Reconstruct a CRT-MRSI measurement of a nucleus other than 1H, such as 2H (DMI) or 31P
(`reconstruct_deuterium(filename; ...)` for a raw file). Every nucleus takes the same steps: those of
the online reconstruction (FOV shift, density compensation, in-plane DFT, slice FFT), with the
gyromagnetic ratio of the nucleus scaling the k-space radii, for protocols that (a) have no reference
scan, so the channels are kept separate, (b) may not state their FID points (so `n_fid` is derived
from the ADC data), and (c) have no frequency drift correction. 1H data are taken too, for testing.

Returns `Dict(:mrsi => csi_list)` with one `csi` of shape `(nx, ny, nz, n_fid, n_channels)`
per repetition, matching `reconstruct_online`'s `:mrsi` entry so it is a drop-in
sibling. A single-repetition file therefore gives a one-element list.

Density-weighted acquisitions (non-uniform partition sampling, selected in the
protocol, see `is_density_weighted`) are dispatched to
`reconstruct_density_weighted`.

- `n_fid=nothing` (default) takes the FID length of the measurement info, which the raw
  file reader derives from the ADC data where the protocol leaves it unset; pass an integer to override.
- `strict=false` (default, read with the measurement) leaves out circles the acquisition did not
  finish and zero-fills an incomplete last repetition, with a warning; `true` raises instead. After
  a stop or failure (no regular end) the unfinished last repetition is dropped with a warning.
- `old_headers=:auto` (default, raw files) detects the header layout from the data; `false`
  forces the newer layout, `true` the older one.
- `gyromagnetic_ratio=:auto` (default) preserves the nucleus gyromagnetic ratio
  auto-detected from the protocol (e.g. 6.536 for 2H, 17.235 for 31P, or 42.577 for 1H phantom tests);
  pass an explicit number to override.
- `density_weighted=:auto` (default) takes density-weighted partition sampling from
  the protocol's density selection, or from its circle count where it states its
  k-space window; pass `true` or `false` to override.
- `gradient_delay_us=:protocol` (default) applies the gradient delay calibration unless
  the protocol switches it off, as the online reconstruction does. `[0,0,0]` disables it; pass a complex
  vector to apply your own.
- `do_freq_cor=true` (default) applies the frequency-offset correction;
- `do_noise_decorrelation=:auto` (default) noise-decorrelates with the noise scan where the
  measurement has one, and `n_compressed_coils=:from_dat` compresses as the protocol asks, both
  as the online reconstruction does; see `reconstruct`.
- `denoise=false` (default) skips denoising, so the output stays comparable with
  the online reconstruction, which does not denoise. `denoise=true`
  applies tensor MP-PCA with the settings of the MATLAB reference MRSI_Reconstruction.m
  (a `nx/4` cubic patch, modes `{t, rep, xy, z}`, all repetitions denoised
  together); pass a NamedTuple to override any `denoise_tmppca` keyword.
  Denoising needs the package TensorMPPCA loaded next to MRSI.
"""
function reconstruct_deuterium(scan_info::MeasurementInfo, early::EarlyResults=EarlyResults();
        gyromagnetic_ratio = :auto,
        density_weighted = :auto,
        n_fid = nothing,
        n_compressed_coils = :from_dat,
        do_noise_decorrelation = :auto,
        zero_fill = false,
        denoise = false,
        provenance = nothing,
        hash_input = false,
        kw...)
    denoise === false || tmppca_loaded() || error(TMPPCA_NOT_LOADED)
    o = deuterium_options!(scan_info, early; gyromagnetic_ratio, density_weighted, n_fid, n_compressed_coils,
                           do_noise_decorrelation, kw...)
    main_scan = scan_info[:mrsi]

    if denoise === false
        csi_list = [get(() -> deuterium_repetition(main_scan, i_rep, o; zero_fill), early.repetitions, i_rep)[:mrsi]
                    for i_rep in 1:main_scan[:n_rep]]
        denoise_record = nothing
    else
        # denoise the acquired FIDs, all repetitions together, before any spectral zero fill
        csi_list = denoise_reconstruction([deuterium_volume(main_scan, i_rep, o) for i_rep in 1:main_scan[:n_rep]], denoise)
        # the record's tensor modes are those of the denoised FIDs, not of the zero-filled output
        denoise_record = isnothing(provenance) ? nothing : denoise_provenance(csi_list, denoise)
        zero_fill && (csi_list = [zero_filled(csi, main_scan) for csi in csi_list])
    end

    if !isnothing(provenance)
        (; online, kw) = o
        (; do_freq_cor, gradient_delay_us) = o.shared
        plan = with_denoise_options(
            reconstruction_plan(:deuterium, scan_info; online, do_freq_cor, do_noise_decorrelation,
                data_channels=get_channel_size(main_scan, o.shared),
                gradient_delay_us, zero_fill, density_weighted=o.density_weighted, kw...),
            denoise_record)
        kw_call = merge((; online, do_freq_cor, gradient_delay_us, zero_fill, denoise),
                        gyromagnetic_ratio === :auto ? (;) : (; gyromagnetic_ratio),
                        density_weighted === :auto ? (;) : (; density_weighted),
                        isnothing(n_fid) ? (;) : (; n_fid),
                        n_compressed_coils === :from_dat ? (;) : (; n_compressed_coils),
                        do_noise_decorrelation === :auto ? (;) : (; do_noise_decorrelation),
                        NamedTuple(kw))
        write_provenance(provenance, deuterium_provenance(plan, scan_info, csi_list;
            call=reproduce_block("reconstruct_deuterium", replay_source(scan_info), kw_call;
                denoised=!isnothing(plan.denoise_options)),
            hash_input))
    end

    return Dict{Symbol,Any}(:mrsi => csi_list)
end

"""
    options = deuterium_options!(scan_info, early=EarlyResults(); kw...)

The options of `reconstruct_deuterium` for this measurement, as `(; online, shared, density_weighted, kw)`. An explicit
gyromagnetic ratio or FID length is set on `scan_info`, and the radii follow it.
"""
function deuterium_options!(scan_info::MeasurementInfo, early::EarlyResults=EarlyResults();
        gyromagnetic_ratio = :auto,
        density_weighted = :auto,
        n_fid = nothing,
        gradient_delay_us = :protocol,
        gradient_delay = nothing,
        online = true,
        do_freq_cor = true,
        n_compressed_coils = :from_dat,
        do_noise_decorrelation = :auto,
        kw...)
    online, kw = renamed_options(online, kw)
    main_scan = scan_info[:mrsi]

    # The radii scale with the gyromagnetic ratio, which measurement_info detects from the protocol;
    # an explicit one replaces it and the radii are recomputed.
    if gyromagnetic_ratio !== :auto && gyromagnetic_ratio != MRSI.gyromagnetic_ratio(main_scan)
        scan_info[:gyromagnetic_ratio] = gyromagnetic_ratio
        main_scan[:radii] = read_radii(main_scan)
    end

    isnothing(n_fid) || (main_scan[:n_fid] = n_fid)
    isnothing(gradient_delay) || throw(ArgumentError("gradient_delay was renamed to gradient_delay_us"))
    if gradient_delay_us === :protocol
        gradient_delay_us = scan_info[:protocol_do_grad_delay_correction] ? GRADIENT_DELAY_US : NO_GRADIENT_DELAY_US
    end

    # Noise decorrelation and coil compression as on the 1H path, and as the online reconstruction applies them
    # to every nucleus. No drift readouts, so no frequency drift correction.
    channel_mixing_matrix = !isnothing(early.channel_mixing_matrix) ? early.channel_mixing_matrix :
        get(kw, :channel_mixing_matrix) do
            coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils, do_noise_decorrelation)
        end
    shared = (; do_fov_shift=true, do_freq_cor, gradient_delay_us, channel_mixing_matrix, frequency_drift=nothing)

    is_dw = density_weighted === :auto ? is_density_weighted(main_scan) : Bool(density_weighted)
    if is_dw
        # The nominal n_frequency/2 circles and the analytic circles-per-partition
        # layout do not hold here, so the radii have to cover every acquired circle.
        main_scan[:radii] = read_radii(main_scan, n_circles_acquired(main_scan))
    end
    return (; online, shared, density_weighted=is_dw, kw)
end

# One repetition of `reconstruct_deuterium`, before denoising and zero filling
deuterium_volume(main_scan, i_rep, o) = o.density_weighted ?
    reconstruct_density_weighted(main_scan; i_rep, o.shared..., o.kw...) :
    reconstruct(main_scan; i_rep, o.online, o.shared..., o.kw...)

# The entries of repetition `i_rep` in the result of `reconstruct_deuterium` without denoising
function deuterium_repetition(main_scan, i_rep, o; zero_fill=false)
    csi = deuterium_volume(main_scan, i_rep, o)
    return Dict{Symbol,Any}(:mrsi => zero_fill ? zero_filled(csi, main_scan) : csi)
end

"""
    denoise_reconstruction(csi, denoise)

Apply tensor MP-PCA to a reconstructed `(nx, ny, nz, n_fid, n_channels)` volume.
`false` is a no-op, `true` uses the settings of MRSI_Reconstruction.m,
and a NamedTuple overrides individual `denoise_tmppca` keywords.

Given the list of per-repetition volumes, the repetitions are denoised together
as one `(nx, ny, nz, n_fid, n_channels * n_rep)` array rather than one at a time,
which is what `MRSI_Reconstruction.m` does and where most of the denoising power
comes from: the repetitions carry the same spectra at a different noise draw, so
they are the most redundant axis in the data. For the single 2H channel the
fifth axis is then the repetitions exactly as in MATLAB, so `indices` keeps its
meaning there.
"""
denoise_reconstruction(csi, denoise::Bool) = denoise ? denoise_reconstruction(csi, (;)) : csi
function denoise_reconstruction(csi, denoise::NamedTuple)
    options = denoise_options(csi, denoise)
    return first(denoise_tmppca(csi, options.window; Base.structdiff(options, (; window=0))...))
end

"""The tMPPCA settings of MRSI_Reconstruction.m, with `denoise` overriding individual keywords. The
provenance record resolves its numbers through here rather than restating them."""
function denoise_options(csi, denoise::NamedTuple)
    patch = size(csi, 1) ÷ 4   # shape recommended by Christensen et al. 2023, doi:10.1002/mrm.29817
    defaults = (; window=(patch, patch, patch), indices=[[4], [5], [1, 2], [3]])
    return merge(defaults, denoise)
end

denoise_reconstruction(csi_list::AbstractVector, denoise::Bool) =
    denoise ? denoise_reconstruction(csi_list, (;)) : csi_list
function denoise_reconstruction(csi_list::AbstractVector, denoise::NamedTuple)
    length(csi_list) == 1 && return [denoise_reconstruction(only(csi_list), denoise)]

    volume = size(first(csi_list))
    all(==(volume) ∘ size, csi_list) || error("repetitions differ in size, cannot denoise them together")

    stacked = cat(csi_list...; dims=6)   # (nx, ny, nz, n_fid, n_channels, n_rep)
    merged = reshape(stacked, volume[1:4]..., :)
    denoised = reshape(denoise_reconstruction(merged, denoise), volume..., length(csi_list))

    return [copy(selectdim(denoised, 6, i)) for i in eachindex(csi_list)]
end

"""
    reconstruct_like_MATLAB_full(scan_info; ref_point_for_combine=4, do_hamming_filter_z=:matlab, combine_method=:matlab, final_scale=1.0e5, fov_shift_rotation=:matlab_legacy, kspace_window=:hamming, ...)

Reconstruct using defaults that match the full Part1 of the MATLAB reference `MRSI_Reconstruction.m`
output (the pipeline that produces `CombinedCSI.mat`), which windows with Hamming
whatever the protocol states. `combine_method=:matlab` takes `:phase_only` for a single
channel and `:musical` otherwise.

Warning: For single-channel there is a scale difference, since AutoScale is not implemented.
"""
function reconstruct_like_MATLAB_full(scan_info::MeasurementInfo;
        ref_point_for_combine = 4,
        do_hamming_filter_z = :matlab,
        combine_method = :matlab,
        final_scale = 1.0e5,
        fov_shift_rotation = :matlab_legacy,
        kspace_window = :hamming,
        kw...)
    if combine_method === :matlab
        combine_method = scan_info[:mrsi][:n_channels] == 1 ? :phase_only : :musical
    end
    do_hamming_filter_z = renamed_mode(do_hamming_filter_z)
    kw = handle_prescans(scan_info; renamed_options(kw)...)
    csi_list = [reconstruct_repetition(scan_info, i_rep;
                    ref_point_for_combine, do_hamming_filter_z, combine_method, fov_shift_rotation, kspace_window, kw...)
                for i_rep in 1:scan_info[:mrsi][:n_rep]]
    if final_scale != 1
        csi_list = [csi .* eltype(csi)(final_scale) for csi in csi_list]
    end
    return length(csi_list) == 1 ? csi_list[1] : csi_list
end
