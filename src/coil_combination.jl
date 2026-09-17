"""
    coil_combine_weights(refscan; ref_point_for_combine=5, combine_method=:musical)

Per-channel weights from `refscan` at FID point `ref_point_for_combine`, ready for
[`apply_coil_weights_and_combine`](@ref). Deriving them is a function of the
reference scan alone, so they can be computed once and reused: a water reference
can combine a metabolite scan measured without one of its own.

The normalisation belongs to applying the weights, not to deriving them, so what
comes back is the plain `conj(refscan_pt)`. That is the same array
`MRSI_Reconstruction.m` stores as `weights.Data` in `WaterReference.mat`, so the
two pipelines can read and write each other's weights. Note it uses FID point 4
(`ref_point_for_combine=4`), while the default here is the ICE point 5.

`combine_method`:
- `:musical` (default): sensitivity-corrected MUSICAL, `data * conj(refscan_pt) / sum_c |refscan_pt|^2`.
- `:phase_only`: weights normalized to unit magnitude before combining, `data * exp(-i*phase(refscan_pt))`,
  then scaled by `1/n_channels`. Matches `MRSI_Reconstruction.m:966-970` "Phase VC" branch which
  fires for single-channel acquisitions (volume-coil scans). Reproduces a `CombinedCSI.mat`
  written by the full MATLAB pipeline only when the dataset has `n_channels == 1`.
"""
function coil_combine_weights(refscan; ref_point_for_combine=5, combine_method=:musical)
    n = size(refscan, 4)
    pt = clamp(ref_point_for_combine, 1, n) # ICE clamps the same way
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
    coil_combine_weights(file::AbstractString; ref_point_for_combine=5, combine_method=:musical, kw...)

The weights a reconstruction of `file` would derive, from its PATREFSCAN and with
the same prescan handling; an error when it has no PATREFSCAN. Hands the weights
of a water reference to a metabolite scan measured without one.
"""
function coil_combine_weights(file::AbstractString; old_headers=:auto,
                              ref_point_for_combine=5, combine_method=:musical, kw...)
    scan_info = read_scan_info(file; old_headers)
    haskey(scan_info, :PATREFSCAN) || error("$file has no PATREFSCAN to derive coil weights from")
    kw = handle_prescans(scan_info; kw...)
    refscan = reconstruct(scan_info[:PATREFSCAN]; kw...)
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
