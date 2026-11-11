density_compensation!(data, info; kw...) = data .*= density_compensation_factor(info; kw...)

"""The scalar `density_compensation!` multiplies a circle's samples with."""
function density_compensation_factor(info; do_hamming_filter=true, do_hamming_filter_z=true, kspace_window=:hamming, ice=false, effective_area=true)
    dcf = number_of_points_correction(info; ice)

    # A density-weighted acquisition varies the radial sample density on purpose,
    # so compensating it (and then re-applying a filter) would undo the intended
    # apodization -- see density_weighted.jl.
    if effective_area
        dcf *= calculate_effective_area_per_circle(get_radii(info; ice))[info[:circle]]
    end

    if do_hamming_filter
        dcf *= kspace_window_filter(kspace_window, radius_normalized(info))
    end

    if applies_z_apodization(do_hamming_filter_z, info[:n_part])
        dcf *= kspace_window_kernel_z(kspace_window, info[:n_part])[info[:part]]
    end

    return dcf
end

"""
    inplane_gain(scan, k_edge; do_dens_comp=true, ice=false, effective_area=true)

The image amplitude a reconstruction of `scan` gives an object that is smooth on the scale
of `1 / k_edge`: the in-plane density compensation of its circles inside the radius
`k_edge`, in cycles per field of view, per unit area of k-space. Two grids of the same
field of view with the same gain give the same amplitude. An error unless it is finite
and positive.
"""
function inplane_gain(scan, k_edge; do_dens_comp=true, ice=false, effective_area=true, _...)
    total = 0.0
    for c in circles_by_index(scan)
        circle_radius(c) < k_edge || continue
        dcf = do_dens_comp ? density_compensation_factor(c; do_hamming_filter=false, do_hamming_filter_z=false, ice, effective_area) : 1.0
        total += c[:n_points_on_circle] * dcf
    end
    gain = total / (pi * k_edge^2)
    isfinite(gain) && gain > 0 ||
        throw(ArgumentError("$(first(scan[:headers]).type): no circle inside the radius $k_edge to scale a reference by"))
    return gain
end

# One circle of each index, from whichever partition holds it: its radius, points and in-plane
# density compensation do not depend on the partition, and a partition may be missing.
circles_by_index(scan) = unique(c -> c[:circle], sort_into_circles(scan))

# in cycles per field of view, the same unit on every grid of one field of view
circle_radius(c) = radius_normalized(c) * c[:n_frequency]

function calculate_effective_area_per_circle(radii)
    n = length(radii)
    radii = radii ./ maximum(radii)
    push!(radii, 2radii[end] - radii[end-1]) # extrapolate one radius

    areas_mid = [areas_to_middle_of_circles(radii, i) for i in 1:n]
    effective_areas = areas_mid .- [0, areas_mid[1:end-1]...]

    return effective_areas
end

function areas_to_middle_of_circles(r, i)
    r_mid = (r[i] + r[i+1]) / 2
    return pi * r_mid^2
end

function points_on_circle_ratio(c::Circle)
    return c[:max_n_points_on_circle] ./ c[:n_points_on_circle]
end

function get_radii(info; ice=false)
    if ice
        collect(range(1; step=2, length=max_n_circles(info)))
    else
        info[:radii]
    end
end

function number_of_points_correction(info; ice=false)
    if ice
        1 / info[:n_points_on_circle]
    else
        points_on_circle_ratio(info)
    end
end

"""
    reconstruction_gain(info::ScanInfo; ice=false, do_hamming_filter_z=true, kspace_window=default_kspace_window(info))

The factor `reconstruct` scales a spin density by, before coil combination. The
keywords are those of `reconstruct` (`reconstruct_like_ICE` uses `ice=true`), with the
same defaults, so `kspace_window` is the window the protocol states.

The density compensation gives each circle the k-space area it stands for, divided by
the area inside the outermost circle, so the in-plane gain is `1 / k_max^2`, with `k_max`
the outermost radius in 1/mm, the nominal one with `ice=true`. The partition FFT is
unnormalised, which adds the partition FOV (the slab thickness for a single partition)
and the z window at kz = 0, none for `kspace_window=:none`. With `ice=false` every circle
is also weighted by the largest number of points on a circle.

The image of a real object carries a further factor from how the inner circles sample its
transform, which grows with the object (about +5 to +20 % for one filling half to most of
the FOV). Scans with the same in-plane FOV share those circles and that factor, so the
ratio of their gains is what their images differ by, and it is the only use: the raw data
also carry the receive gain. Two scans combined with the same coil weights keep that
ratio, which per-scan reference normalisation would otherwise divide out. Not for
density-weighted acquisitions.
"""
function reconstruction_gain(info::ScanInfo; ice=false, do_hamming_filter_z=true, kspace_window=default_kspace_window(info))
    # the outermost radius `get_radii` normalises to: nominal, (2n - 1) / 2 cycles per FOV, with ice=true
    k_max = (ice ? (2max_n_circles(info) - 1) / 2 : maximum(info[:radii]) * info[:n_frequency]) / info[:fov_readout]
    points = ice ? 1 : info[:max_n_points_on_circle]
    n_part = info[:n_part]
    z_window = applies_z_apodization(do_hamming_filter_z, n_part) || applies_matlab_z_apodization(do_hamming_filter_z, n_part)
    window_at_kz0 = z_window ? kspace_window_kernel_z(kspace_window, n_part)[n_part ÷ 2 + 1] : 1.0
    return info[:fov_slice] * window_at_kz0 * points / k_max^2
end
