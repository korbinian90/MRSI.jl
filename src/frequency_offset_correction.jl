function frequency_offset_correction!(data, info; dim=2, fill_factor=2, unalias_lipids=true)
    freq = calculate_frequency(info, fill_factor; unalias_lipids) # size: (nFid,)
    freq = to_dim(freq, dim) # size: (1,nFid)

    timeoffset = 0:info[:n_points_on_circle]-1 # size: (nPoints,)

    correction = exp.(2pi * im .* freq .* timeoffset) # size: (nPoints,nFid)

    filled_data = zeros(eltype(data), size(correction)..., size(data)[3:end]...)
    filled_data[:, 1:size(data, 2), :] .= data

    kdata = ifftshift(ifft(filled_data, dim), dim)
    kdata .*= correction
    data .= fft(fftshift(kdata, dim), dim)[:, 1:size(data, 2), :]
end

function calculate_frequency(info, fill_factor=2; unalias_lipids=true)
    vecsize = round(Int, info[:n_fid] * fill_factor)
    freq = collect(((0:vecsize-1) ./ vecsize .+ 0.5 * (1 / vecsize - 1)) ./ info[:n_points_on_circle] .* info[:n_TI])
    unalias_lipids && unalias_lipid_frequencies!(freq, info, vecsize)
    return freq
end

"""
    lipids_alias(scan, fill_factor)

Whether the un-aliasing acts on this scan: the zero-filled spectrum folds the lipids.
"""
lipids_alias(scan, fill_factor) = !isnothing(chemical_shift_axis(scan, round(Int, scan[:n_fid] * fill_factor)))

"""
    unalias_lipid_frequencies!(freq, info, vecsize)

Give lipids that alias above water the frequency of their true position.

With a small spectral bandwidth at high field the spectrum does not reach down
to the 1.3 ppm lipids; they fold in at the far end, above water, and the
frequency offset correction would roll them as the high-frequency signal they
appear to be. Every bin from the midpoint between water and the folded lipid
position to the end of the spectrum is shifted down by one bandwidth, so the
roll matches the frequency the lipids actually have. Nothing changes when the
spectrum covers the lipids (7 T at 2778 Hz has its lower edge below 0 ppm).
Follows Bernhard Strasser's `op_ReconstructNonCartMRData.m`.
"""
function unalias_lipid_frequencies!(freq, info, vecsize)
    ppm = chemical_shift_axis(info, vecsize)
    isnothing(ppm) && return freq
    lipid_aliased_to = maximum(ppm) - (minimum(ppm) - 1.3)
    boundary = (lipid_aliased_to + 4.65) / 2
    first_bin = argmin(abs.(ppm .- boundary))
    bandwidth = maximum(freq) - minimum(freq) + abs(freq[2] - freq[1])
    freq[first_bin:end] .-= bandwidth
    @info "Lipids alias above water: the spectrum spans $(round(minimum(ppm); digits=2)) to " *
          "$(round(maximum(ppm); digits=2)) ppm, so 1.3 ppm appears at $(round(lipid_aliased_to; digits=2)) ppm. " *
          "The frequency offset correction treats bins above $(round(boundary; digits=2)) ppm as aliased."
    return freq
end

"""
The chemical shift of each bin of the zero-filled spectrum, ascending, in the
ordering the correction is applied in (the spectrum comes from an ifft), or
`nothing` when the spectrum covers the lipids or is not a proton MRSI spectrum.
The condition is the one of the MATLAB reference pipeline: the lower edge lies between 1.1 and 1.95 ppm and the
spectrum has more than 80 points, which leaves MUSICAL alone.
"""
function chemical_shift_axis(info, vecsize; center_around_ppm=4.65)
    isapprox(gyromagnetic_ratio(info), GYRO_MAGNETIC_RATIO_OVER_TWO_PI; rtol=1e-3) || return nothing
    step_frequency = 1e9 / info[:dwelltime] / vecsize
    frequency = (-floor(vecsize / 2):(ceil(vecsize / 2)-1)) .* step_frequency
    ppm = 1e6 .* frequency ./ info[:larmor_frequency] .+ center_around_ppm
    lower = minimum(ppm)
    (1.1 < lower < 1.95 && length(ppm) > 80) || return nothing
    return ppm
end

to_dim(arr, dim) = reshape(arr, ones(Int, dim - 1)..., :)
