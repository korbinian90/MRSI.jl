# Density-weighted 3D CRT-MRSI.
#
# In a density-weighted acquisition the partitions are not sampled on the uniform
# k-space grid the slice FFT assumes: each circle carries its own non-integer
# partition coordinate kz, and the sample spacing is smaller near kz=0. Each readout
# carries that coordinate as sign / integer part / fraction (`Readout.kz`), the same
# split-integer convention as the in-plane start point (`Readout.kstart`).
#
# Two consequences for the reconstruction:
#  * the slice transform becomes a non-uniform DFT over the measured kz,
#  * the non-uniform sample density IS the k-space apodization, so neither the
#    effective-area density compensation nor a Hamming filter is applied -- in
#    plane or along z. The same holds radially: this sampling scheme also spaces
#    the circles non-uniformly (31 radii instead of the nominal n_frequency/2,
#    closest together where the intended filter is largest). Pass
#    `effective_area=true, do_hamming_filter=true, z_weighting=:voronoi` to
#    compensate the sampling instead and apodize explicitly. A Hamming or Hann
#    window the protocol states is applied in plane, on top of the density.

read_z_density_weighted(h::Readout) = (h.kz[1] == 1 ? -1 : 1) * parse_to_float(h.kz[2], h.kz[3])

# The protocol's density selection decides (0 weighted, 1 equidistant). Its circle count
# has to agree: half the grid when equidistant, any other count when weighted. A
# protocol that states its k-space window is decided by the circle count alone. The kz
# field does not decide it, equidistant sequences also leave non-integer values in it.
function is_density_weighted(info::ScanInfo)
    n_circles = something(info[:protocol_n_circles], 0)
    if !isnothing(protocol_kspace_window(info))
        n_circles > 0 || error("The protocol states its k-space window, but no circle count")
        return n_circles != info[:n_frequency] ÷ 2
    end
    selection = info[:density_selection]
    selection in (0, 1) ||
        error("The density selection is $selection, neither 0 (weighted) nor 1 (equidistant)")
    weighted = selection == 0
    weighted == (n_circles != info[:n_frequency] ÷ 2) ||
        error("The protocol is $(weighted ? "density weighted" : "equidistant"), but its circle count " *
              "$n_circles is $(weighted ? "" : "not ")half the grid of $(info[:n_frequency])")
    return weighted
end

"""
    check_stated_kspace_window(info; strict=false)

A Hamming or Hann window the protocol states is meant for equidistant sampling. Where the circle count makes the
scan density weighted, a warning, and the scan is reconstructed density weighted with the window in plane;
`strict=true` raises instead.
"""
function check_stated_kspace_window(info::ScanInfo; strict=false)
    window = protocol_kspace_window(info)
    window in (:hamming, :hann) && is_density_weighted(info) || return nothing
    message = "The protocol states the $(window === :hann ? "Hann" : "Hamming") window of equidistant sampling, " *
              "but its circle count $(info[:protocol_n_circles]) is not half the grid of $(info[:n_frequency])"
    strict ? error(message) : @warn("$message: reconstructed density weighted, with the window in plane")
    return nothing
end

# A density-weighted acquisition also samples more radii than the nominal
# n_frequency/2, so the circle count has to come from the headers.
n_circles_acquired(info::ScanInfo) = maximum(h[:circle] for h in info[:headers])

"""
    kz, circle_groups = sort_into_density_weighted_circles(info, i_rep=1)

Group the headers by their measured partition coordinate. Returns the sorted
distinct `kz` (in partition units) and, per `kz`, the circles acquired there.
Unlike `sort_into_circles` the grouping is by the measured kz, not by the SEG
counter, whose slots are not uniform partitions under density weighting.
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
    csi = reconstruct_density_weighted(info::ScanInfo; i_rep=1, grid=nothing, z_weighting=:none, kw...)

Reconstruct one repetition of a density-weighted scan: the in-plane steps are unchanged (each circle is FOV-shifted,
density-compensated and DFT'd as usual, with `density_weighted_options`), only the accumulation, by measured kz, and
the slice transform differ. `grid` is an `allocate_volume` with the circles already added, as `Reconstruction` collects
them. Returns `(nx, ny, n_part, n_fid, n_channels)`.
"""
function reconstruct_density_weighted(info::ScanInfo; i_rep=1, grid=nothing, z_weighting=:none, kw...)
    if isnothing(grid)
        options = density_weighted_options(info; kw...)
        grid = allocate_volume(info; options...)
        circles = reduce(vcat, last(sort_into_density_weighted_circles(info, i_rep)))
        accumulate_into_grid!(grid.data, [slice!(grid, c) for c in circles], circles) do circle
            reconstruct(circle; options...)
        end
    end
    sync_mapped!(grid.data, grid.mapped)
    order = sortperm(grid.kz)
    kz = grid.kz[order]
    return dft_z(view(grid.data, :, :, order, :, :), kz, info[:n_part]; weights=z_density_weights(kz, z_weighting))
end

# The options of the per-circle step of a density-weighted scan. `online` only selects the 1/n_points_on_circle
# normalisation here (what the online reconstruction applies); the opt-in effective-area path needs the measured radii
# instead. With the default no radius list is used at all, which is what lets the online reconstruction reproduce this
# weighting from a single circle's readout header.
function density_weighted_options(info::ScanInfo; effective_area=false,
        do_hamming_filter=protocol_kspace_window(info) in (:hamming, :hann), do_hamming_filter_z=false, kw...)
    check_fov_shift_rotation(get(kw, :fov_shift_rotation, :siemens))
    check_kspace_window(get(kw, :kspace_window, default_kspace_window(info)))
    do_hamming_filter_z === false ||
        @warn "do_hamming_filter_z is not applicable to a density-weighted acquisition (the sampling density is the apodization); disabling it"
    return Dict{Symbol,Any}(kw..., :online => !effective_area, :effective_area => effective_area,
                            :do_hamming_filter => do_hamming_filter, :do_hamming_filter_z => false, :density_weighted => true)
end
