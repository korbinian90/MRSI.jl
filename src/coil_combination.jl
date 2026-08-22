"""
    coil_combine_weights(refscan; ref_point_for_combine=5, combine_method=:musical)

Per-channel weights from `refscan` at FID point `ref_point_for_combine`, with the
normalisation folded in, ready for [`apply_coil_weights_and_combine`](@ref).
Deriving them is a function of the reference scan alone, so they can be computed
once and reused: a water reference can combine a metabolite scan measured without
one of its own.

Note this is not bit-identical to [`coil_combine`](@ref), which normalises after
summing over channels rather than folding the factor into the weights. The two
agree to round-off; `coil_combine` keeps the original order so that path stays
comparable with ICE.

`combine_method`:
- `:musical` (default): sensitivity-corrected MUSICAL, `data * conj(refscan_pt) / sum_c |refscan_pt|^2`.
- `:phase_only`: weights normalized to unit magnitude before combining, `data * exp(-i*phase(refscan_pt))`,
  then scaled by `1/n_channels`. Matches `MRSI_Reconstruction.m:966-970` "Phase VC" branch which
  fires for single-channel acquisitions (volume-coil scans). Reproduces a `CombinedCSI.mat`
  written by the full MATLAB pipeline only when the dataset has `n_channels == 1`.
"""
coil_combine_weights(refscan; kw...) =
    (w = raw_coil_weights(refscan; kw...); w .* scaling(w))

# the weights before normalisation. Separate because coil_combine applies the
# normalisation after the channel sum and has to keep doing so, bit for bit.
function raw_coil_weights(refscan; ref_point_for_combine=5, combine_method=:musical)
    pt = max(1, min(ref_point_for_combine, size(refscan, 4))) # between 1 and length of time dimension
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
    apply_coil_weights_and_combine(data, weights)

Combine `data` over its channels with `weights` from [`coil_combine_weights`](@ref).
"""
apply_coil_weights_and_combine(data, weights) = combine(data, weights)

"""
    coil_combine(data, refscan; ref_point_for_combine=5, combine_method=:musical)

Coil-combine `data` against weights derived from `refscan`, normalising after the
channel sum. See [`coil_combine_weights`](@ref) for the form that hands the weights
back for reuse.
"""
function coil_combine(data, refscan; kw...)
    coil_weight = raw_coil_weights(refscan; kw...)
    return combine(data, coil_weight) .* scaling(coil_weight)
end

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
