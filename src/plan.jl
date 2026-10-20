# Every decision a reconstruction makes, resolved once before it starts.
#
# Two kinds of thing get settled here. What the caller asked for, and what the
# measurement allows: whether the headers use the old layout, whether the
# acquisition is density weighted, how many FID points were really acquired,
# which prescans exist. Both end up as plain fields on a `ReconstructionPlan`.
#
# The point is that the plan is what the pipeline branches on and what the
# provenance record prints, so the two cannot disagree. Where a decision still
# lives inside the recon, the plan calls the same predicate the recon calls
# rather than restating the rule: see `applies_z_apodization` below, and
# `uses_old_headers`, `is_density_weighted`, `denoise_options`, `applies_noise_decorrelation`,
# `coil_weight_source`, `check_B0_reference`.
#
# A rule restated in two places is the bug this file exists to prevent. Six of
# them reached the provenance record before it did.

"""
    applies_z_apodization(do_hamming_filter_z, n_part)

Whether the Hamming window along z is applied in k-space, alongside the density
compensation. Needs the mode to ask for it *and* a slab to apply it to: on a
single-partition acquisition there is no z to filter.
"""
applies_z_apodization(do_hamming_filter_z, n_part) =
    (do_hamming_filter_z === true || do_hamming_filter_z === :ice) && n_part > 1

"""
    applies_matlab_z_apodization(do_hamming_filter_z, n_part)

Whether the z window is instead applied after the transform and before coil
combination, which is what `MRSI_Reconstruction.m` does.
"""
applies_matlab_z_apodization(do_hamming_filter_z, n_part) =
    do_hamming_filter_z === :matlab && n_part > 1

"""
    coil_weight_source(combine, has_weights, has_refscan, coil_reference=:refscan)

Where the coil-combine weights come from: `:supplied` by the caller, the
`:prescan` when `coil_reference` asks for it, the `:refscan`, or for a measurement
without one the `:online` data itself at the same FID point, as
`MRSI_Reconstruction.m` does without an image. `nothing` when the channels are not
combined.
"""
function coil_weight_source(combine, has_weights, has_refscan, coil_reference=:refscan)
    combine || return nothing
    has_weights && return :supplied
    coil_reference === :prescan && return :prescan
    return has_refscan ? :refscan : :online
end

"""The coil reference is the PATREFSCAN (`:refscan`) or the PATREFANDIMASCAN (`:prescan`)."""
function check_coil_reference(coil_reference)
    coil_reference in (:refscan, :prescan) ||
        throw(ArgumentError("coil_reference must be :refscan or :prescan, got $(repr(coil_reference))"))
    return nothing
end

"""A `:prescan` source needs a PATREFANDIMASCAN."""
function check_prescan_source(weight_source, has_prescan)
    weight_source === :prescan && !has_prescan &&
        throw(ArgumentError("coil_reference=:prescan needs a PATREFANDIMASCAN, and the measurement has none"))
    return nothing
end

"""B0 correction estimates its field map on the PATREFSCAN, so it needs one."""
function check_B0_reference(do_B0_correction, has_refscan)
    do_B0_correction && !has_refscan &&
        throw(ArgumentError("do_B0_correction=true needs a PATREFSCAN, and the measurement has none"))
    return nothing
end

"""Reject an unknown `fov_shift_rotation` before the threaded per-circle loop runs."""
function check_fov_shift_rotation(fov_shift_rotation)
    fov_shift_rotation in (:siemens, :matlab_legacy) ||
        throw(ArgumentError("fov_shift_rotation must be :siemens or :matlab_legacy, got $(repr(fov_shift_rotation))"))
    return nothing
end

"""
    applies_noise_decorrelation(do_noise_decorrelation, has_noisadjscan)

Whether noise decorrelation runs. The NOISADJSCAN is optional, so `:auto` decorrelates
when the measurement has one; `true` insists on it and is an error without one.
"""
function applies_noise_decorrelation(do_noise_decorrelation, has_noisadjscan)
    do_noise_decorrelation === :auto && return has_noisadjscan
    do_noise_decorrelation && !has_noisadjscan &&
        throw(ArgumentError("do_noise_decorrelation=true needs a NOISADJSCAN, and the measurement has none"))
    return do_noise_decorrelation
end

"""The entry point a plan belongs to, named as the record and the docs name it."""
function pipeline_name(pipeline::Symbol)
    pipeline === :deuterium && return "reconstruct_deuterium"
    pipeline === :ice && return "reconstruct_like_ICE"
    throw(ArgumentError("unknown pipeline $(repr(pipeline)), expected :deuterium or :ice"))
end

"""
    plan = reconstruction_plan(pipeline, scan_info; options...)

Resolve `options` against what `scan_info` actually contains, and complain now
about combinations that cannot work, rather than part way through a
reconstruction.

`pipeline` is `:deuterium` or `:ice`. The result is inert: building it reads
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
    density_weighted::Bool
    old_headers_applied::Vector{String}
    has_phascor::Bool
    has_patrefscan::Bool
    has_prescan::Bool
    has_noisadjscan::Bool
    # what will be done to it
    ice::Bool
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
    z_apodization::Bool          # resolved: mode and geometry both allow it
    matlab_z_apodization::Bool   # resolved: the post-transform variant
    n_compressed_coils::Int
    do_noise_decorrelation::Bool
    frequency_drift_correction::Any
    lipid_decon::Any
    combine::Bool
    combine_method::Symbol
    coil_reference::Symbol
    ref_point_for_combine::Int
    external_weights::Bool
    do_B0_correction::Bool
    denoise_options::Any
    zero_fill::Bool
end

# Mirrors the keyword defaults of `reconstruct(c::Circle)` and
# `reconstruct_repetition`. Kept here because the plan is now the one place that
# has to know them; covered by a test that reconstructs with and without them.
const RECON_DEFAULTS = (; ice=false, do_fov_shift=true, fov_shift_rotation=:siemens, do_freq_cor=true, do_dens_comp=true,
    do_hamming_filter=true, do_hamming_filter_z=true, effective_area=true,
    conj_in_beginning=true, frequency_offset_correction_fill_factor=2, unalias_lipids=true)

function reconstruction_plan(pipeline::Symbol, scan_info::MeasurementInfo; denoise=false, kw...)
    scan = scan_info[:ONLINE]
    opt(key, default) = get(kw, key, default)

    n_part = scan[:n_part]
    density_weighted = haskey(kw, :density_weighted) ? kw[:density_weighted] : is_density_weighted(scan)
    deuterium = pipeline === :deuterium   # single nucleus, and bypasses the prescan path

    # reconstruct_like_ICE takes its defaults from the protocol, mirroring ICE's
    # `m_b*Correction = !alICEProgramPara[N]`. Resolving that here rather than in the
    # entry point is the point of the plan: one place decides, everything else reads.
    protocol(key) = !deuterium && haskey(scan_info, key) && scan_info[key]
    ice_default(key, on, off) = deuterium ? off : (protocol(key) ? on : off)
    # the gradient delay switch holds for both pipelines
    grad_delay_switch_on = haskey(scan_info, :protocol_do_grad_delay_correction) &&
        scan_info[:protocol_do_grad_delay_correction]

    mode_z = opt(:do_hamming_filter_z, deuterium ? RECON_DEFAULTS.do_hamming_filter_z : :ice)
    combine = deuterium ? false : opt(:combine, true)
    external_weights = !deuterium && !isnothing(opt(:coil_weights, nothing))
    has_phascor = haskey(scan_info, :PHASCOR)
    fill_factor = opt(:frequency_offset_correction_fill_factor,
        RECON_DEFAULTS.frequency_offset_correction_fill_factor)

    plan = ReconstructionPlan(;
        pipeline=pipeline_name(pipeline),
        grid=(scan[:n_frequency], scan[:n_frequency], n_part),
        n_fid=scan[:n_fid], n_rep=scan[:n_rep], n_channels=scan[:n_channels],
        vec_size=scan[:vec_size],
        density_weighted,
        old_headers_applied=old_headers_applied(scan),
        has_phascor,
        has_patrefscan=haskey(scan_info, :PATREFSCAN),
        has_prescan=haskey(scan_info, :PATREFANDIMASCAN),
        has_noisadjscan=haskey(scan_info, :NOISADJSCAN),

        ice=opt(:ice, deuterium ? true : RECON_DEFAULTS.ice),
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
        # filters are off on that path whatever the caller asked for
        do_dens_comp=!density_weighted && opt(:do_dens_comp, RECON_DEFAULTS.do_dens_comp),
        effective_area=!density_weighted && opt(:effective_area, RECON_DEFAULTS.effective_area),
        do_hamming_filter=!density_weighted && opt(:do_hamming_filter, RECON_DEFAULTS.do_hamming_filter),
        do_hamming_filter_z=density_weighted ? false : mode_z,
        z_apodization=!density_weighted && applies_z_apodization(mode_z, n_part),
        matlab_z_apodization=!density_weighted && applies_matlab_z_apodization(mode_z, n_part),

        n_compressed_coils=deuterium ? scan[:n_channels] : scan_info[:n_compressed_coils],
        do_noise_decorrelation=!deuterium && applies_noise_decorrelation(opt(:do_noise_decorrelation, :auto),
                                                                         haskey(scan_info, :NOISADJSCAN)),
        # needs both a navigator to fit and a protocol that asked for the correction
        frequency_drift_correction=has_phascor ?
                                   opt(:frequency_drift_correction,
                                       ice_default(:protocol_do_freq_drift_correction, :per_TI, nothing)) :
                                   nothing,
        lipid_decon=deuterium ? nothing : opt(:lipid_decon, nothing),
        combine, combine_method=opt(:combine_method, :musical),
        coil_reference=opt(:coil_reference, :refscan),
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
    check_coil_reference(plan.coil_reference)
    check_prescan_source(coil_weight_source(plan.combine, plan.external_weights, plan.has_patrefscan, plan.coil_reference),
                         plan.has_prescan)
    check_fov_shift_rotation(plan.fov_shift_rotation)
    plan.do_hamming_filter_z in (true, false, :ice, :matlab) ||
        throw(ArgumentError("do_hamming_filter_z must be true, false, :ice or :matlab, got $(repr(plan.do_hamming_filter_z))"))
    isnothing(plan.lipid_decon) || plan.lipid_decon in (:L1, :L2) ||
        throw(ArgumentError("lipid_decon must be nothing, :L1 or :L2, got $(repr(plan.lipid_decon))"))
    check_B0_reference(plan.do_B0_correction, plan.has_patrefscan)
    return plan
end

"""Fill in the tMPPCA settings, which need the reconstructed volume size."""
with_denoise_options(plan::ReconstructionPlan, options) =
    ReconstructionPlan(; (f => f === :denoise_options ? options : getfield(plan, f)
                          for f in fieldnames(ReconstructionPlan))...)
