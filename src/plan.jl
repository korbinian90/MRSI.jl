# The decisions of a reconstruction, resolved for the provenance record.
#
# Two kinds of thing get settled here. What the caller asked for, and what the
# measurement allows: whether the headers use the old layout, whether the
# acquisition is density weighted, how many FID points were really acquired,
# which prescans exist. Both end up as plain fields on a `ReconstructionPlan`.
#
# The entry points build the plan after the reconstruction, from the options it
# resolved, and the provenance record prints it. To keep the two in step, the plan
# calls the same predicate the recon calls rather than restating the rule: see
# `applies_z_apodization` below, and `uses_old_headers`, `is_density_weighted`,
# `denoise_options`, `applies_noise_decorrelation`, `coil_weight_source`,
# `check_B0_reference`. A rule restated in two places can drift apart.

"""
    applies_z_apodization(do_hamming_filter_z, n_part)

Whether the Hamming window along z is applied in k-space, alongside the density
compensation. Needs the mode to ask for it *and* a slab to apply it to: on a
single-partition acquisition there is no z to filter.
"""
applies_z_apodization(do_hamming_filter_z, n_part) =
    (do_hamming_filter_z === true || do_hamming_filter_z === :online) && n_part > 1

"""
    applies_matlab_z_apodization(do_hamming_filter_z, n_part)

Whether the z window is instead applied after the transform and before coil
combination, which is what `MRSI_Reconstruction.m` does.
"""
applies_matlab_z_apodization(do_hamming_filter_z, n_part) =
    do_hamming_filter_z === :matlab && n_part > 1

"""
    coil_weight_source(combine, has_weights, has_refscan, coil_reference, prescan_problem, n_channels)

Where the coil-combine weights come from, in the online reconstruction's order: `:supplied` by the caller, the
`:refscan` (the reference scan), the `:prescan` brought onto the MRSI grid, or for a single channel
that needs none `:single_channel`, passed on unchanged. `:unavailable` for several channels
without any of these, which the online reconstruction does not reconstruct. `nothing` when the channels are not combined.

`coil_reference` is `:auto` for that order, or `:refscan` or `:prescan` to insist on one.
`prescan_problem` is `prescan_choice_problem` of the measurement, `nothing` when the prescan may be the
reference.
"""
function coil_weight_source(combine, has_weights, has_refscan, coil_reference, prescan_problem, n_channels)
    combine || return nothing
    has_weights && return :supplied
    coil_reference === :prescan && return :prescan
    (coil_reference === :refscan || has_refscan) && return :refscan
    isnothing(prescan_problem) && return :prescan
    return n_channels == 1 ? :single_channel : :unavailable
end

function coil_weight_source(scan_info::MeasurementInfo, combine, has_weights, coil_reference, n_channels)
    check_coil_reference(coil_reference)
    has_refscan = haskey(scan_info, :reference)
    prescan_problem = combine && !has_weights && !has_refscan ? prescan_choice_problem(scan_info) : nothing
    source = coil_weight_source(combine, has_weights, has_refscan, coil_reference, prescan_problem, n_channels)
    check_reference_source(source, haskey(scan_info, :prescan), has_refscan)
    return source
end

"""The error for several channels that have no coil reference: the online reconstruction drops such a measurement with a warning."""
function no_coil_reference_error(scan_info::MeasurementInfo, n_channels)
    return ArgumentError("the measurement has no reference scan and the prescan is no replacement " *
                         "($(prescan_choice_problem(scan_info))), so the $n_channels channels have no coil reference. " *
                         "Pass combine=false to keep the channels, or coil_weights derived from another scan")
end

"""The coil reference is `:auto`, the reference scan (`:refscan`) or the prescan (`:prescan`)."""
function check_coil_reference(coil_reference)
    coil_reference in (:auto, :refscan, :prescan) ||
        throw(ArgumentError("coil_reference must be :auto, :refscan or :prescan, got $(repr(coil_reference))"))
    return nothing
end

"""A `:refscan` or `:prescan` source needs its scan."""
function check_reference_source(weight_source, has_prescan, has_refscan)
    weight_source === :refscan && !has_refscan &&
        throw(ArgumentError("coil_reference=:refscan needs a reference scan, and the measurement has none"))
    weight_source === :prescan && !has_prescan &&
        throw(ArgumentError("coil_reference=:prescan needs a prescan, and the measurement has none"))
    return nothing
end

"""
    coil_combine_mode(setting)

The coil combination mode of the protocol: 0 auto, 1 combine, 2 no combination, 3 combine with the prescan as
reference where no patref is acquired. Anything else is an error.
"""
function coil_combine_mode(setting)
    setting in 0:3 || throw(ArgumentError("The coil combination mode $setting is none of " *
                                          "0 auto, 1 combine, 2 no combination, 3 prescan reference without patref"))
    return setting
end

"""
    coil_combination_requested(; proton, uncombined_images, mode, patref_expected, n_channels, prescan_usable=false)

Whether the protocol asks for the channels to be combined: not for another nucleus than 1H, not when
uncombined images are requested or the mode is 2, and otherwise when a patref is expected. Without one
(MUSICAL off) the prescan is the expected reference; a single channel in auto mode is combined when the
prescan can be its reference (`prescan_usable`), and else needs none and is passed on.
"""
function coil_combination_requested(; proton, uncombined_images, mode, patref_expected, n_channels, prescan_usable=false)
    proton || return false
    uncombined_images && return false
    mode == 2 && return false
    patref_expected && return true
    return !(mode == 0 && n_channels == 1) || prescan_usable
end

"""
    protocol_combines_channels(scan_info)

`coil_combination_requested` for a measurement. A patref is expected when the protocol announces its FID
points, or when the measurement has one.
"""
function protocol_combines_channels(scan_info::MeasurementInfo)
    setting(key, default) = haskey(scan_info, key) ? scan_info[key] : default
    online = scan_info[:mrsi]
    proton = is_proton(online)
    proton || return false # the combination mode is not read for another nucleus
    return coil_combination_requested(;
        proton,
        uncombined_images=setting(:uncombined_images, false),
        mode=coil_combine_mode(setting(:coil_combine_setting, 0)),
        patref_expected=reference_scan_expected(scan_info),
        n_channels=online[:n_channels],
        prescan_usable=isnothing(prescan_choice_problem(scan_info)))
end

reference_scan_expected(scan_info::MeasurementInfo) =
    haskey(scan_info, :reference) || (haskey(scan_info, :protocol_n_fid_patref) && scan_info[:protocol_n_fid_patref] > 0)

"""
    no_combination_cause(scan_info)

Why the protocol asks for the channels to stay uncombined, as the online reconstruction logs it: uncombined images are requested,
or the combination mode 2 for 1H (another nucleus is never combined). `nothing` otherwise.
"""
function no_combination_cause(scan_info::MeasurementInfo)
    setting(key, default) = haskey(scan_info, key) ? scan_info[key] : default
    setting(:uncombined_images, false) && return "uncombined images are requested"
    proton = is_proton(scan_info[:mrsi])
    proton && setting(:coil_combine_setting, 0) == 2 && return "the protocol's combination mode 2 asks for no combination"
    return nothing
end

# Several channels the protocol keeps uncombined get no maps from FIRE
function warn_no_combination(scan_info::MeasurementInfo, combine, n_channels)
    cause = no_combination_cause(scan_info)
    !combine && !isnothing(cause) && n_channels > 1 &&
        @warn "Coil combination off: $cause. The $n_channels channels stay uncombined, and FIRE maps coil-combined data only"
    return nothing
end

"""
    default_combine(scan_info; coil_weights=nothing, coil_reference=:auto, ...)

The `combine` of `reconstruct_online` when the caller gives none: what the protocol asks, except that
supplied weights or a named reference are a request to combine.
"""
function default_combine(scan_info::MeasurementInfo; coil_weights=nothing, coil_reference=:auto, _...)
    (!isnothing(coil_weights) || coil_reference in (:refscan, :prescan)) && return true
    return protocol_combines_channels(scan_info)
end

# The channels `reconstruct_online` will reconstruct, before `handle_prescans` has made the channel mixing matrix: those
# of a given matrix, all acquired for `I`, else all acquired or the compression's
function data_channels(scan_info::MeasurementInfo; channel_mixing_matrix=nothing, n_compressed_coils=:from_dat, _...)
    channel_mixing_matrix isa AbstractMatrix && return size(channel_mixing_matrix, 2)
    n_channels = scan_info[:mrsi][:n_channels]
    channel_mixing_matrix isa UniformScaling && return n_channels
    n_compressed = n_compressed_coils isa Number ? n_compressed_coils : scan_info[:n_compressed_coils]
    return 0 < n_compressed < n_channels ? n_compressed : n_channels
end

"""B0 correction estimates its field map on the reference scan, so it needs one."""
function check_B0_reference(do_B0_correction, has_refscan)
    do_B0_correction && !has_refscan &&
        throw(ArgumentError("do_B0_correction=true needs a reference scan, and the measurement has none"))
    return nothing
end

"""Reject an unknown `fov_shift_rotation` before the threaded per-circle loop runs."""
function check_fov_shift_rotation(fov_shift_rotation)
    fov_shift_rotation in (:siemens, :matlab_legacy) ||
        throw(ArgumentError("fov_shift_rotation must be :siemens or :matlab_legacy, got $(repr(fov_shift_rotation))"))
    return nothing
end

"""
    applies_noise_decorrelation(do_noise_decorrelation, has_noise)

Whether noise decorrelation runs. The noise scan is optional, so `:auto` decorrelates
when the measurement has one; `true` insists on it and is an error without one.
"""
function applies_noise_decorrelation(do_noise_decorrelation, has_noise)
    do_noise_decorrelation === :auto && return has_noise
    do_noise_decorrelation && !has_noise &&
        throw(ArgumentError("do_noise_decorrelation=true needs a noise scan, and the measurement has none"))
    return do_noise_decorrelation
end

"""The entry point a plan belongs to, named as the record and the docs name it."""
function pipeline_name(pipeline::Symbol)
    pipeline === :deuterium && return "reconstruct_deuterium"
    pipeline === :online && return "reconstruct_online"
    throw(ArgumentError("unknown pipeline $(repr(pipeline)), expected :deuterium or :online"))
end

"""
    plan = reconstruction_plan(pipeline, scan_info; options...)

Resolve `options` against what `scan_info` actually contains, and complain now
about combinations that cannot work, rather than part way through a
reconstruction.

`pipeline` is `:deuterium` or `:online`. The result is inert: building it reads
headers and protocol only, so it is cheap and can be inspected before committing
to a reconstruction.
"""
Base.@kwdef struct ReconstructionPlan
    pipeline::String
    # what the measurement is
    grid::Tuple{Int,Int,Int}
    n_fid::Int
    n_rep::Int
    n_channels::Int
    vec_size::Int
    field_strength::Union{Nothing,Float64}   # tesla, from the transmit frequency; nothing without one
    proton::Bool
    nucleus::Union{Nothing,String}   # from the gyromagnetic ratio, see `nucleus_name`
    density_weighted::Bool
    old_headers_applied::Vector{String}
    has_freqdrift::Bool
    has_reference::Bool
    has_prescan::Bool
    has_noise::Bool
    # what will be done to it
    online::Bool
    do_fov_shift::Bool
    fov_shift_rotation::Symbol
    gradient_delay::Vector{ComplexF64}
    conj_in_beginning::Bool
    do_freq_cor::Bool
    frequency_offset_correction_fill_factor::Int
    unalias_lipids::Bool
    lipids_alias::Bool           # resolved: the spectrum folds the lipids, so the un-aliasing acts
    do_dens_comp::Bool
    effective_area::Bool
    do_hamming_filter::Bool
    do_hamming_filter_z::Any
    kspace_window::Any           # the window both filters apply: :hamming, :hann or :none
    kspace_window_source::String # the option, the stated window or the density selection it came from
    stated_kspace_window::Union{Nothing,Symbol}   # the window the protocol states, see `protocol_kspace_window`
    z_apodization::Bool          # resolved: mode and geometry both allow it
    matlab_z_apodization::Bool   # resolved: the post-transform variant
    n_compressed_coils::Int
    do_noise_decorrelation::Bool
    frequency_drift_correction::Any
    frequency_drift_estimator::Union{Nothing,Symbol}   # nothing without a drift correction
    frequency_drift_reference::Union{Nothing,Symbol}
    lipid_decon::Any
    combine::Bool
    combine_method::Symbol
    coil_reference::Symbol
    coil_source::Union{Nothing,Symbol}   # resolved: where the coil weights come from, see `coil_weight_source`
    ref_point_for_combine::Int
    external_weights::Bool
    do_B0_correction::Bool
    denoise_options::Any
    zero_fill::Bool
end

# Mirrors the keyword defaults of `reconstruct(c::Circle)` and
# `reconstruct_repetition`. Kept here because the plan is now the one place that
# has to know them; covered by a test that reconstructs with and without them.
const RECON_DEFAULTS = (; online=false, do_fov_shift=true, fov_shift_rotation=:siemens, do_freq_cor=true, do_dens_comp=true,
    do_hamming_filter=true, do_hamming_filter_z=true, kspace_window=:hamming, effective_area=true,
    conj_in_beginning=true, frequency_offset_correction_fill_factor=2, unalias_lipids=true)

# Where `kspace_window` came from when no option chose it
const STATED_WINDOW_SOURCE = "stated by the protocol"
const DENSITY_SELECTION_SOURCE = "density selection"

"""The `kspace_window` without that option: the one the protocol states, else Hamming."""
default_kspace_window(scan_info) = something(protocol_kspace_window(scan_info), RECON_DEFAULTS.kspace_window)

"""B0 in tesla from the transmit frequency and the nucleus, `nothing` without a frequency in the header."""
field_strength_tesla(scan_info) = haskey(scan_info, :larmor_frequency) ?
    scan_info[:larmor_frequency] / 1e6 / gyromagnetic_ratio(scan_info[:mrsi]) : nothing

is_proton(scan) = abs(gyromagnetic_ratio(scan) - GYRO_MAGNETIC_RATIO_OVER_TWO_PI) < 0.05

function reconstruction_plan(pipeline::Symbol, scan_info::MeasurementInfo; denoise=false, kw...)
    pipeline = renamed_pipeline(pipeline)
    kw = renamed_options(kw)
    scan = scan_info[:mrsi]
    opt(key, default) = get(kw, key, default)

    n_part = scan[:n_part]
    density_weighted = haskey(kw, :density_weighted) ? kw[:density_weighted] : is_density_weighted(scan)
    deuterium = pipeline === :deuterium   # single nucleus, no coil combination or drift correction

    # reconstruct_online takes its defaults from the protocol's correction switches: a
    # correction is on when its switch is 0. The plan applies the same rule for the record.
    protocol(key) = !deuterium && haskey(scan_info, key) && scan_info[key]
    online_default(key, on, off) = deuterium ? off : (protocol(key) ? on : off)
    # the gradient delay switch holds for both pipelines
    grad_delay_switch_on = haskey(scan_info, :protocol_do_grad_delay_correction) &&
        scan_info[:protocol_do_grad_delay_correction]

    mode_z = opt(:do_hamming_filter_z, deuterium ? RECON_DEFAULTS.do_hamming_filter_z : :online)
    combine = deuterium ? false : haskey(kw, :combine) ? kw[:combine] : default_combine(scan_info; kw...)
    external_weights = !deuterium && !isnothing(opt(:coil_weights, nothing))
    coil_reference = opt(:coil_reference, :auto)
    n_data_channels = opt(:data_channels, data_channels(scan_info))
    coil_source = coil_weight_source(scan_info, combine, external_weights, coil_reference, n_data_channels)
    coil_source === :unavailable && throw(no_coil_reference_error(scan_info, n_data_channels))
    has_freqdrift = haskey(scan_info, :freqdrift)
    # needs both a drift readout to fit and a protocol that asked for the correction
    drift_correction = has_freqdrift ?
                       opt(:frequency_drift_correction,
                           online_default(:protocol_do_freq_drift_correction, FREQUENCY_DRIFT_DEFAULTS.correction, nothing)) :
                       nothing
    fill_factor = opt(:frequency_offset_correction_fill_factor,
        RECON_DEFAULTS.frequency_offset_correction_fill_factor)
    stated_window = protocol_kspace_window(scan_info)
    kspace_window = opt(:kspace_window, default_kspace_window(scan_info))
    windowed = kspace_window !== :none

    plan = ReconstructionPlan(;
        pipeline=pipeline_name(pipeline),
        grid=(scan[:n_frequency], scan[:n_frequency], n_part),
        n_fid=scan[:n_fid], n_rep=scan[:n_rep], n_channels=scan[:n_channels],
        vec_size=scan[:vec_size],
        field_strength=field_strength_tesla(scan_info),
        proton=is_proton(scan),
        nucleus=nucleus_name(gyromagnetic_ratio(scan)),
        density_weighted,
        old_headers_applied=old_headers_applied(scan),
        has_freqdrift,
        has_reference=haskey(scan_info, :reference),
        has_prescan=haskey(scan_info, :prescan),
        has_noise=haskey(scan_info, :noise),

        online=opt(:online, deuterium ? true : RECON_DEFAULTS.online),
        do_fov_shift=opt(:do_fov_shift, RECON_DEFAULTS.do_fov_shift),
        fov_shift_rotation=opt(:fov_shift_rotation, RECON_DEFAULTS.fov_shift_rotation),
        gradient_delay=ComplexF64.(opt(:gradient_delay_us,
            grad_delay_switch_on ? GRADIENT_DELAY_US : NO_GRADIENT_DELAY_US)),
        conj_in_beginning=opt(:conj_in_beginning, RECON_DEFAULTS.conj_in_beginning),
        do_freq_cor=deuterium ? opt(:do_freq_cor, RECON_DEFAULTS.do_freq_cor) :
                    opt(:do_freq_cor, protocol(:protocol_do_freq_offset_correction)),
        frequency_offset_correction_fill_factor=fill_factor,
        unalias_lipids=opt(:unalias_lipids, RECON_DEFAULTS.unalias_lipids),
        lipids_alias=lipids_alias(scan, fill_factor),

        # density weighting is its own apodization, so the compensation and the
        # z filter are off on that path whatever the caller asked for; in plane a
        # window applies as the protocol states or do_hamming_filter asks, within
        # the per-circle step that do_dens_comp=false skips
        do_dens_comp=!density_weighted && opt(:do_dens_comp, RECON_DEFAULTS.do_dens_comp),
        effective_area=!density_weighted && opt(:effective_area, RECON_DEFAULTS.effective_area),
        do_hamming_filter=windowed && (density_weighted ?
            opt(:do_dens_comp, RECON_DEFAULTS.do_dens_comp) && opt(:do_hamming_filter, stated_window in (:hamming, :hann)) :
            opt(:do_hamming_filter, RECON_DEFAULTS.do_hamming_filter)),
        do_hamming_filter_z=density_weighted ? false : mode_z,
        kspace_window,
        kspace_window_source=haskey(kw, :kspace_window) ? "kspace_window option" :
                             isnothing(stated_window) ? DENSITY_SELECTION_SOURCE : STATED_WINDOW_SOURCE,
        stated_kspace_window=stated_window,
        z_apodization=!density_weighted && windowed && applies_z_apodization(mode_z, n_part),
        matlab_z_apodization=!density_weighted && windowed && applies_matlab_z_apodization(mode_z, n_part),

        n_compressed_coils=n_data_channels,
        do_noise_decorrelation=applies_noise_decorrelation(opt(:do_noise_decorrelation, :auto),
                                                           haskey(scan_info, :noise)),
        frequency_drift_correction=drift_correction,
        frequency_drift_estimator=isnothing(drift_correction) ? nothing :
                                  opt(:frequency_drift_estimator, FREQUENCY_DRIFT_DEFAULTS.estimator),
        frequency_drift_reference=isnothing(drift_correction) ? nothing :
                                  opt(:frequency_drift_reference, FREQUENCY_DRIFT_DEFAULTS.reference),
        lipid_decon=deuterium ? nothing : opt(:lipid_decon, nothing),
        combine, combine_method=opt(:combine_method, :musical),
        coil_reference, coil_source,
        ref_point_for_combine=opt(:ref_point_for_combine, 5),
        external_weights,
        do_B0_correction=!deuterium && opt(:do_B0_correction, false),
        denoise_options=nothing,   # needs the reconstructed size; filled in afterwards
        zero_fill=opt(:zero_fill, false),
    )
    validate(plan)
    return plan
end

"""Refuse the combinations that would otherwise fail somewhere inside the recon."""
function validate(plan::ReconstructionPlan)
    plan.combine_method in (:musical, :phase_only) ||
        throw(ArgumentError("combine_method must be :musical or :phase_only, got $(repr(plan.combine_method))"))
    check_fov_shift_rotation(plan.fov_shift_rotation)
    plan.do_hamming_filter_z in (true, false, :online, :matlab) ||
        throw(ArgumentError("do_hamming_filter_z must be true, false, :online or :matlab, got $(repr(plan.do_hamming_filter_z))"))
    check_kspace_window(plan.kspace_window)
    isnothing(plan.lipid_decon) || plan.lipid_decon in (:L1, :L2) ||
        throw(ArgumentError("lipid_decon must be nothing, :L1 or :L2, got $(repr(plan.lipid_decon))"))
    check_B0_reference(plan.do_B0_correction, plan.has_reference)
    isnothing(plan.frequency_drift_correction) ||
        check_frequency_drift_options(; correction=plan.frequency_drift_correction,
            estimator=plan.frequency_drift_estimator, reference=plan.frequency_drift_reference)
    return plan
end

"""Fill in the tMPPCA settings, which need the reconstructed volume size."""
with_denoise_options(plan::ReconstructionPlan, options) =
    ReconstructionPlan(; (f => f === :denoise_options ? options : getfield(plan, f)
                          for f in fieldnames(ReconstructionPlan))...)
