# Density-weighted 3D CRT-MRSI.
#
# In a density-weighted acquisition the partitions are not sampled on the uniform
# k-space grid the slice FFT assumes: each circle carries its own non-integer
# partition coordinate kz, and the sample spacing is smaller near kz=0. The
# sequence transports that coordinate per ADC in the MDH ICE program parameters
# 9/10/11 (sign / pre-decimal / post-decimal), the same split-integer convention
# already used for the in-plane kx/ky at 0..3.
#
# Two consequences for the reconstruction:
#  * the slice transform becomes a non-uniform DFT over the measured kz,
#  * the non-uniform sample density IS the k-space apodization, so neither the
#    effective-area density compensation nor a Hamming filter is applied -- in
#    plane or along z. The same holds radially: this sampling scheme also spaces
#    the circles non-uniformly (31 radii instead of the nominal n_frequency/2,
#    closest together where the intended filter is largest). Pass
#    `effective_area=true, do_hamming_filter=true, z_weighting=:voronoi` to
#    compensate the sampling instead and apodize explicitly.

# ICE MDH IceProgramPara 9/10/11 -> julia 1-based ice_param 10/11/12.
read_z_density_weighted(h::ScanHeaderVD) =
    (h.ice_param[10] == 1 ? -1 : 1) * parse_to_float(h.ice_param[11], h.ice_param[12])

# Equidistant protocols leave the field at |z| < 0.01 (rounding of an unset value),
# a density-weighted one spans about +-n_part/2 partitions.
# However, sequences with averages can store the average index in ice_param[11].
# In a density-weighted 3D acquisition, kz varies across partitions within a single
# average. If |z| simply tracks the average index, it is an equidistant acquisition.
const DENSITY_WEIGHTED_Z_TOLERANCE = 0.5

function is_density_weighted(info::ScanInfo)
    # 1. Primary check: Siemens ICE protocol rule.
    # In equidistant CRT acquisitions, alFree[0] == nGrid / 2.
    # In density-weighted CRT acquisitions, more circles are sampled non-uniformly (alFree[0] != nGrid / 2).
    # This matches ICE's stream-friendly check before any ADC is received.
    if haskey(info, :wipMemBlock_alFree_1) && info[:wipMemBlock_alFree_1] !== nothing
        n_grid = haskey(info, :n_frequency) ? info[:n_frequency] : (haskey(info, :n_phase_encoding) ? info[:n_phase_encoding] : nothing)
        if n_grid !== nothing
            return info[:wipMemBlock_alFree_1] != n_grid ÷ 2
        end
    end

    # 2. Fallback check for synthetic/unit-test headers lacking twix protocol dict:
    headers = info[:headers]
    maximum(abs(read_z_density_weighted(h)) for h in headers) > DENSITY_WEIGHTED_Z_TOLERANCE || return false

    # If z simply matches the uniform integer partition index (h[:SEG]) for all headers,
    # the sequence wrote equidistant slice indices rather than non-uniform kz coordinates.
    if all(h -> isapprox(read_z_density_weighted(h), h[:SEG]), headers)
        return false
    end

    # Guard against sequences that store the average index in ice_param[11]
    if any(h -> h[:ave] > 1, headers)
        rep1_ave1 = filter(h -> h[:REP] == 1 && h[:ave] == 1, headers)
        if !isempty(rep1_ave1) && length(unique(read_z_density_weighted(h) for h in rep1_ave1)) == 1
            if all(h -> (z = abs(read_z_density_weighted(h)); z <= DENSITY_WEIGHTED_Z_TOLERANCE || isapprox(z, h[:ave]) || isapprox(z, h[:ave] - 1)), headers)
                return false
            end
        end
    end

    return true
end

# A density-weighted acquisition also samples more radii than the nominal
# n_frequency/2, so the circle count has to come from the headers.
n_circles_acquired(info::ScanInfo) = maximum(h[:circle] for h in info[:headers])

"""
    kz, circle_groups = sort_into_density_weighted_circles(info, i_rep=1)

Group the headers by their measured partition coordinate. Returns the sorted
distinct `kz` (in partition units) and, per `kz`, the circles acquired there.
Unlike `sort_into_circles` the grouping is driven by the data, not by the
analytic `circles_per_part` layout, which does not hold for density weighting.
"""
function sort_into_density_weighted_circles(info::ScanInfo, i_rep=1)
    heads = filter(h -> h[:REP] == i_rep, info[:headers])
    kz = sort(unique(read_z_density_weighted(h) for h in heads))
    index_of = Dict(z => i for (i, z) in enumerate(kz))

    groups = [[Circle(info) for _ in 1:n_circles_acquired(info)] for _ in kz]
    for h in heads
        store!(groups[index_of[read_z_density_weighted(h)]][h[:circle]], h)
    end

    # not every (circle, kz) combination is acquired -- drop the empty ones
    return kz, [filter(c -> !isnothing(c.headers), g) for g in groups]
end

"""
    weights = z_density_weights(kz, mode)

`:none` (default) leaves the samples unweighted: the acquisition density already
carries the intended k-space apodization. `:voronoi` compensates the non-uniform
spacing instead, which flattens the sampling back to an unapodized DFT.
"""
function z_density_weights(kz, mode)
    mode === :none && return ones(length(kz))
    mode === :voronoi || error("Unknown z weighting mode: $mode")
    length(kz) > 1 || return ones(length(kz))
    widths = [(kz[min(i + 1, end)] - kz[max(i - 1, 1)]) / (i == 1 || i == length(kz) ? 1 : 2) for i in eachindex(kz)]
    return widths ./ (sum(widths) / length(widths))
end

# Index of kz=0 in a centred array, matching fftshift for even and odd lengths.
slice_center(n_slices) = n_slices ÷ 2 + 1

"""
    image = dft_z(kdata, kz, n_slices; weights)

Non-uniform DFT along the 3rd (partition) dimension of a
`(nx, ny, n_kz, n_fid, n_channels)` array. Uses the same sign and centering
convention as `fft_slice_dim`, so uniform integer `kz` reproduce it exactly.
"""
function dft_z(kdata::AbstractArray{T,5}, kz, n_slices; weights=ones(length(kz))) where {T}
    size(kdata, 3) == length(kz) || error("kz length $(length(kz)) does not match data $(size(kdata, 3))")
    z = (1:n_slices) .- slice_center(n_slices)
    matrix = T[cis(-2pi * k * zz / n_slices) * w for zz in z, (k, w) in zip(kz, weights)]

    flat = reshape(permutedims(kdata, (3, 1, 2, 4, 5)), length(kz), :)
    image = reshape(matrix * flat, n_slices, size(kdata, 1), size(kdata, 2), size(kdata, 4), size(kdata, 5))
    return permutedims(image, (2, 3, 1, 4, 5))
end

"""
    csi = reconstruct_density_weighted(info::ScanInfo; z_weighting=:none, kw...)

Reconstruct one density-weighted scan: the in-plane steps are unchanged (each
circle is FOV-shifted, density-compensated and DFT'd as usual), only the
accumulation and the slice transform differ. Returns `(nx, ny, n_part, n_fid, n_channels)`.
"""
function reconstruct_density_weighted(info::ScanInfo; datatype=ComplexF32, mmap=:auto, i_rep=1,
        z_weighting=:none, effective_area=false, do_hamming_filter=false, do_hamming_filter_z=false, kw...)
    if do_hamming_filter_z !== false
        @warn "do_hamming_filter_z is not applicable to a density-weighted acquisition (the sampling density is the apodization); disabling it"
    end

    kz, circle_groups = sort_into_density_weighted_circles(info, i_rep)
    sz = (info[:n_frequency], info[:n_frequency], length(kz), info[:n_fid], get_channel_size(info, kw))
    kz_data = mmaped_image(sz, datatype, mmap)

    circles = [circle for group in circle_groups for circle in group]
    slices = [i for (i, group) in enumerate(circle_groups) for _ in group]

    # `ice` only selects the 1/n_points_on_circle normalisation here (what ICE
    # applies); the opt-in effective-area path needs the measured radii instead.
    # With the default no radius list is used at all, which is what lets ICE
    # reproduce this weighting from a single circle's MDH.
    accumulate_into_grid!(kz_data, slices, circles) do circle
        reconstruct(circle; datatype, ice=!effective_area, effective_area,
                    do_hamming_filter, do_hamming_filter_z=false, kw...)
    end

    return dft_z(kz_data, kz, info[:n_part]; weights=z_density_weights(kz, z_weighting))
end
