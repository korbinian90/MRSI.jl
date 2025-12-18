function coil_combine(data, refscan; ref_point_for_combine=5)
    pt = max(1, min(ref_point_for_combine, size(refscan, 4))) # between 1 and length of time dimension
    coil_weight = conj(refscan[:, :, :, [pt], :])
    combined = combine(data, coil_weight)
    return combined .* scaling(coil_weight)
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
