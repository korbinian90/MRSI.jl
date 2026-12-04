"""
    coil_combine_weights(refscan; ref_point_for_combine=5, combine_method=:musical)

Per-channel weights from `refscan` at FID point `ref_point_for_combine`, ready for
[`apply_coil_weights_and_combine`](@ref). Deriving them is a function of the
reference scan alone, so they can be computed once and reused: a water reference
can combine a metabolite scan measured without one of its own.

The normalisation belongs to applying the weights, not to deriving them, so what
comes back is the plain `conj(refscan_pt)`. That is the same array the MATLAB reference pipeline's
`MRSI_Reconstruction.m` stores as `weights.Data` in `WaterReference.mat`, so the
two pipelines can read and write each other's weights. Note it uses FID point 4
(`ref_point_for_combine=4`), while the default here is the online reconstruction's point 5.

`combine_method`:
- `:musical` (default): sensitivity-corrected MUSICAL, `data * conj(refscan_pt) / sum_c |refscan_pt|^2`.
- `:phase_only`: weights normalized to unit magnitude before combining, `data * exp(-i*phase(refscan_pt))`,
  then scaled by `1/n_channels`. Matches the "Phase VC" branch of the MATLAB reference `MRSI_Reconstruction.m`, which
  fires for single-channel acquisitions (volume-coil scans). Reproduces a `CombinedCSI.mat`
  written by the MATLAB reference pipeline only when the dataset has `n_channels == 1`.
"""
function coil_combine_weights(refscan; ref_point_for_combine=5, combine_method=:musical)
    n = size(refscan, 4)
    pt = clamp(ref_point_for_combine, 1, n) # the online reconstruction clamps the same way
    pt == ref_point_for_combine ||
        @warn "Coil-combine reference point $ref_point_for_combine is outside the $n FID points of the reference scan, using point $pt"
    coil_weight = conj(refscan[:, :, :, [pt], :])
    if combine_method === :phase_only
        coil_weight = coil_weight ./ abs.(coil_weight)
        coil_weight[.!isfinite.(coil_weight)] .= 0
    elseif combine_method !== :musical
        throw(ArgumentError("combine_method must be :musical or :phase_only, got $(repr(combine_method))"))
    end
    return coil_weight
end

"""
    coil_combine_weights(scan_info::MeasurementInfo; ref_point_for_combine=5, combine_method=:musical, kw...)

The weights a reconstruction of the measurement would derive, from its reference scan and with
the same prescan handling; an error when it has no reference scan. Hands the weights
of a water reference to a metabolite scan measured without one.
"""
function coil_combine_weights(scan_info::MeasurementInfo; ref_point_for_combine=5, combine_method=:musical, kw...)
    haskey(scan_info, :reference) || error("$(scan_info[:filename]) has no reference scan to derive coil weights from")
    kw = handle_prescans(scan_info; kw...)
    refscan = reconstruct(scan_info[:reference]; kw...)
    return coil_combine_weights(refscan; ref_point_for_combine, combine_method)
end

"""
    apply_coil_weights_and_combine(data, weights)

Combine `data` over its channels with `weights` from [`coil_combine_weights`](@ref),
normalising after the channel sum as `MRSI_Reconstruction.m` does.
"""
apply_coil_weights_and_combine(data, weights) = combine(data, weights) .* scaling(weights)

"""
    coil_combine(data, refscan; ref_point_for_combine=5, combine_method=:musical)

Coil-combine `data` against weights derived from `refscan`. Identical to deriving
the weights with [`coil_combine_weights`](@ref) and applying them, so a scan
combined from stored weights matches one combined from its own reference.
"""
coil_combine(data, refscan; kw...) =
    apply_coil_weights_and_combine(data, coil_combine_weights(refscan; kw...))

function scaling(coil_weight)
    scale = 1 ./ sum(abs.(coil_weight) .^ 2; dims=5)
    scale[.!isfinite.(scale)] .= 0
    return dropdims(scale; dims=5)
end

function combine(data, weight)
    combined = zeros(eltype(data), size(data)[1:4])
    for cha in axes(data, 5)
        combined .+= data[:, :, :, :, cha] .* weight[:, :, :, :, cha]
    end
    return combined
end

# RSOS over COL and CHA, not using first col
function combine_prescan(data)
    ncol = size(data, 4)
    return sqrt.(sum(abs.(view(data, :, :, :, 2:ncol, :)) .^ 2; dims=(4,5)))
end

# RSOS over CHA only
function combine_patrefscan(data)
    return sqrt.(sum(abs.(data) .^ 2; dims=5))
end

# As the online reconstruction: the prescan's first FID point is not used
const PRESCAN_REFERENCE_POINT = 2

"""
    prescan_coil_reference(scan_info; kw...)

The prescan as a coil reference on the MRSI's grid, `(n, n, n_part, n_fid, n_channels)`,
to combine at FID point `PRESCAN_REFERENCE_POINT`. `kw` are the MRSI's reconstruction keywords.

The prescan is reconstructed without filters on its own grid and brought onto the MRSI grid
over the same field of view as the online reconstruction does, whether the grids differ or not: along z the central
partitions the MRSI grid holds, in plane a Fourier interpolation onto the MRSI's pixels. Both
are weighted with the MRSI's windows (`kspace_window`) where the MRSI data get them (along z its own
window by partition, in plane separable, approximating the circles' radial window), and the
amplitude is scaled to the MRSI grid's: by the ratio of the two density compensations over the
MRSI's k-space disc (`inplane_gain`), with the settings in `kw`. Only the kept partitions are
reconstructed, straight onto the MRSI grid. An error where `prescan_reference_problem` finds one.
"""
function prescan_coil_reference(scan_info::MeasurementInfo; datatype=ComplexF32, mmap=:auto, do_dens_comp=true,
                                do_hamming_filter=true, do_hamming_filter_z=true, kspace_window=default_kspace_window(scan_info), kw...)
    kw = renamed_options(kw)
    do_hamming_filter_z = renamed_mode(do_hamming_filter_z)
    prescan, mrsi = scan_info[:prescan], scan_info[:mrsi]
    n_in, p_in = prescan[:n_frequency], prescan[:n_part]
    n_out, p_out = mrsi[:n_frequency], mrsi[:n_part]
    problem = prescan_reference_problem(prescan, mrsi)
    isnothing(problem) || throw(ArgumentError("the prescan cannot be the coil reference: $problem"))
    # acquired before the first drift readout, so there is no drift to correct
    kw = (; kw..., datatype, do_dens_comp, frequency_drift=nothing)

    window_xy(s, n) = do_dens_comp && do_hamming_filter ? kspace_window_filter(kspace_window, s / n) : 1.0
    resample = resample_matrix(n_in, n_out, position_in_plane, window_xy)
    # the amplitude of the MRSI grid: the two density compensations compared over the MRSI's k-space disc
    k = sort(circle_radius.(circles_by_index(mrsi)))
    k_edge = length(k) > 1 ? k[end] + (k[end] - k[end-1]) / 2 : 2k[end]
    scale = inplane_gain(mrsi, k_edge; kw...) / inplane_gain(prescan, k_edge; kw...)

    # the MRSI's own z window, by partition
    z_window = do_dens_comp && applies_z_apodization(do_hamming_filter_z, p_out)
    crop = partition_crop(p_in, p_out, z_window ? vec(kspace_window_kernel_z(kspace_window, p_out)) : ones(p_out))
    circles = filter(c -> haskey(crop, c[:part]), sort_into_circles(prescan))
    isempty(circles) && throw(ArgumentError("the prescan holds no circle in the $p_out central partitions of the MRSI grid"))

    sz = (n_out, n_out, p_out, prescan[:n_fid], get_channel_size(prescan, kw))
    reference, mapped = allocate_image(sz, datatype, mmap)
    accumulate_into_grid!(reference, [first(crop[c[:part]]) for c in circles], circles) do circle
        weight = real(datatype)(scale * last(crop[circle[:part]]))
        reconstruct(circle; kw..., do_hamming_filter=false, do_hamming_filter_z=false, resample) .* weight
    end
    fft_slice_dim!(reference)
    sync_mapped!(reference, mapped)
    return reference
end

"""
    prescan_reference_problem(prescan, mrsi)

Why the prescan cannot be brought onto the MRSI's grid as a coil reference, or `nothing`. As the online reconstruction:
a point 2 has to exist, the MRSI needs an odd number of partitions (the z window and crop are
exact only for those), and the prescan grid must be at least the MRSI's.
"""
function prescan_reference_problem(prescan, mrsi)
    n_in, p_in = prescan[:n_frequency], prescan[:n_part]
    n_out, p_out = mrsi[:n_frequency], mrsi[:n_part]
    prescan[:n_fid] >= PRESCAN_REFERENCE_POINT ||
        return "the prescan has $(prescan[:n_fid]) FID points and the reference is its point $PRESCAN_REFERENCE_POINT"
    iseven(p_out) &&
        return "the MRSI data have an even number of partitions ($p_out), which the prescan reference does not support"
    n_in >= n_out && p_in >= p_out ||
        return "the prescan grid $((n_in, n_in, p_in)) is coarser than the MRSI grid $((n_out, n_out, p_out))"
    return nothing
end

"""
    prescan_choice_problem(scan_info, n_channels)

Why the prescan is not the coil reference of a measurement without a reference scan, or `nothing` when it
is. On top of `prescan_reference_problem`, the online reconstruction takes it only on the MRSI's own grid or, for several
channels, resampled from a finer one.
"""
function prescan_choice_problem(scan_info::MeasurementInfo, n_channels)
    haskey(scan_info, :prescan) || return "the measurement has no prescan"
    prescan, mrsi = scan_info[:prescan], scan_info[:mrsi]
    problem = prescan_reference_problem(prescan, mrsi)
    isnothing(problem) || return problem
    on_grid = (prescan[:n_frequency], prescan[:n_part]) == (mrsi[:n_frequency], mrsi[:n_part])
    on_grid || n_channels > 1 ||
        return "the prescan grid $((prescan[:n_frequency], prescan[:n_frequency], prescan[:n_part])) is not the MRSI grid " *
               "$((mrsi[:n_frequency], mrsi[:n_frequency], mrsi[:n_part])), and a single channel is not resampled"
    return nothing
end

"""
    partition_crop(p_in, p_out, kernel)

The Fourier crop along z from `p_in` to `p_out` partitions over the same field of view:
`part_in => (part_out, weight)` for each partition kept, `abs(kz) <= p_out / 2`, weighted
by `kernel[part_out]`, a window over the output partitions as the MRSI data get it.
"""
function partition_crop(p_in, p_out, kernel)
    centre_in, centre_out = p_in ÷ 2 + 1, p_out ÷ 2 + 1
    crop = Dict{Int,Tuple{Int,Float64}}()
    for part in 1:p_in
        kz = part - centre_in
        2abs(kz) <= p_out || continue
        part_out = mod1(kz + centre_out, p_out)
        crop[part] = (part_out, kernel[part_out])
    end
    return crop
end
