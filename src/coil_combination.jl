"""
    coil_combine(data, refscan; ref_point_for_combine=5, combine_method=:musical, return_weights=false)

Coil-combine `data` against `refscan` weights taken at FID point `ref_point_for_combine`.

Set `return_weights=true` to get `(combined, weights)` instead of just `combined`, where
`weights` is the per-channel factor that was applied. Pass it to another reconstruction to
combine a second scan with the weights of this one (a water reference for a metabolite scan).

`combine_method`:
- `:musical` (default): sensitivity-corrected MUSICAL, `data * conj(refscan_pt) / sum_c |refscan_pt|^2`.
- `:phase_only`: weights normalized to unit magnitude before combining, `data * exp(-i*phase(refscan_pt))`,
  then scaled by `1/n_channels`. Matches `MRSI_Reconstruction.m:966-970` "Phase VC" branch which
  fires for single-channel acquisitions (volume-coil scans). Reproduces a `CombinedCSI.mat`
  written by the full MATLAB pipeline only when the dataset has `n_channels == 1`.
"""
function coil_combine(data, refscan; ref_point_for_combine=5, combine_method=:musical, return_weights=false)
    pt = max(1, min(ref_point_for_combine, size(refscan, 4))) # between 1 and length of time dimension
    coil_weight = conj(refscan[:, :, :, [pt], :])
    if combine_method === :phase_only
        coil_weight = coil_weight ./ abs.(coil_weight)
        coil_weight[.!isfinite.(coil_weight)] .= 0
    elseif combine_method !== :musical
        throw(ArgumentError("combine_method must be :musical or :phase_only, got $(repr(combine_method))"))
    end
    scale = scaling(coil_weight)
    combined = combine(data, coil_weight) .* scale
    return return_weights ? (combined, coil_weight .* scale) : combined
end

"""
    apply_coil_combine_weights(data, weights)

Combine `data` with `weights` from an earlier `coil_combine(...; return_weights=true)`,
instead of deriving new ones from a refscan.
"""
apply_coil_combine_weights(data, weights) = combine(data, weights)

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
