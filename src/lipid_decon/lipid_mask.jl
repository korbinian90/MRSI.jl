function lipid_mask_from_mrsi(data, info; fat_range_ppm=[1.65, 0.35], threshold=0.2)
    lipid, all = calculate_spectrum_max_values(data, info; fat_range_ppm)
    ratio = lipid ./ all    
    cut_to_ellipse!(ratio)
    mask = ratio .> threshold
    return mask[:,:,:]
end

function lipid_mask_per_channel_simple(csi, info; fat_range_ppm=[1.65, 0.35])
    lipid, all = calculate_spectrum_max_values(csi, info; fat_range_ppm)

    lipid_mask1 = (lipid ./ all) .> 0.9
    lipid_mask2 = lipid .> (0.8 * mean(lipid[lipid_mask1]))
    combined_mask = lipid_mask1 .& lipid_mask2

    return combined_mask
end

function calculate_spectrum_max_values(data, info; fat_range_ppm=[1.65, 0.35])
    dims = 4
    spectrum = abs.(fftshift(fft(data, dims), dims))
    spectrum = sum(spectrum; dims=5) # combine multi-channel data
    fat_range = ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
    lipid = maximum(selectdim(spectrum, dims, clip_to_spectrum(fat_range, size(spectrum, dims))); dims)
    lipid = dropdims(lipid; dims)
    all = maximum(spectrum; dims)
    all = dropdims(all; dims)
    return lipid, all
end

# Problem: requires brain mask
function lipid_mask_from_mrsi_pipeline(data, brain_mask, info; fat_range_ppm=[1.65, 0.35], threshold=0.3, shrink_mm=5.8, grow_mm=19.693)
    dims = 4
    inplane_res = info[:fov_readout] / info[:n_frequency]

    spectrum = abs.(fftshift(fft(data, dims), dims))
    fat_range = ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
    ftspectramax = maximum(selectdim(spectrum, dims, clip_to_spectrum(fat_range, size(spectrum, dims))); dims)
    
    lipid_mask = ftspectramax .>= threshold * maximum(ftspectramax)
    
    shrinked_brain = shrink2D(brain_mask, shrink_mm / inplane_res)
    corner_mask = grow2D(brain_mask, grow_mm / inplane_res)
    fat_allowed_ring = corner_mask .& .!shrinked_brain

    lipid_mask = lipid_mask .& fat_allowed_ring

    return lipid_mask[:,:,:]
end

function grow2D(mask, r)
    # 0.11 was found in tests to grow the mask by one sigma, which is r
    grow_mask = falses(size(mask))
    for slice in axes(mask, 3)
        grow_mask[:,:,slice] = imfilter(mask[:,:,slice], Kernel.gaussian((r, r))) .> 0.11
    end
    return grow_mask
end

function shrink2D(mask, r)
    shrink_mask = falses(size(mask))
    for slice in axes(mask, 3)
        shrink_mask[:,:,slice] = imfilter(mask[:,:,slice], Kernel.gaussian((r, r))) .> 0.7
    end
    return shrink_mask
end

function strel_disk(r)
    struct_elm = ones(Int, 2 * r + 1, 2 * r + 1)
    for i in 1:(2*r+1)
        for j in 1:(2*r+1)
            if ((i - r - 1)^2 + (j - r - 1)^2) > r^2
                struct_elm[i, j] = 0
            end
        end
    end
    return struct_elm
end

function ppm_to_vecsize_point(info, ppm, center_around_ppm=4.65)
    bandwidth_frequency = 1e9 / info[:dwelltime]
    step_frequency = bandwidth_frequency / info[:n_fid]
    offset = ceil(info[:n_fid] / 2) # k-space definition, where for even matrix sizes, k-space is also not centered around 0, but is (-N/2):1:(N/2-1)

    vecsize_point = -1e-6 * (ppm - center_around_ppm) * info[:larmor_frequency] / step_frequency + offset
    return round(Int, vecsize_point)
end

# The 3 T spectrum ends above 0.35 ppm, so only the acquired part of the fat window is used
function clip_to_spectrum(bins, n_points)
    first_bin, last_bin = max(first(bins), 1), min(last(bins), n_points)
    first_bin <= last_bin || throw(ArgumentError("The fat window (points $(first(bins)) to $(last(bins))) lies outside the acquired spectrum of $n_points points"))
    return first_bin:last_bin
end

function get_masks(csi, info; brain_mask=nothing, lipid_mask=nothing, kw...)
    sz = size(csi)[1:3]
    brain = if ispath(brain_mask)
        read_raw(brain_mask, sz) .!= 0        
    else
        intensity_mask(info[:filename])
    end
    lipid = if ispath(lipid_mask)
        read_raw(lipid_mask, sz) .!= 0
    else
        lipid_mask_from_mrsi(csi, info)
    end
    return brain, lipid
end

function read_raw(fn, sz; datatype=Float32)
    raw = ones(datatype, sz)
    if !isnothing(fn)
        read!(fn, raw)
    end
    return raw
end
