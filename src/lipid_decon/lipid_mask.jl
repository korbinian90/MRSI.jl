function lipid_mask_from_mrsi(data, info; fat_range_ppm=[1.8, 0.5], threshold=0.2, save=nothing)
    lipid, all = calculate_spectrum_max_values(data, info; fat_range_ppm, save)
    ratio = lipid ./ all    
    cut_to_ellipse!(ratio)
    mask = ratio .> threshold
    return mask[:,:,:]
end

function lipid_mask_per_channel_simple(csi, info; fat_range_ppm=[1.8, 0.5])
    lipid, all = calculate_spectrum_max_values(csi, info; fat_range_ppm)

    lipid_mask1 = (lipid ./ all) .> 0.9
    lipid_mask2 = lipid .> (0.8 * mean(lipid[lipid_mask1]))
    combined_mask = lipid_mask1 .& lipid_mask2

    return combined_mask
end

function calculate_spectrum_max_values(data, info; fat_range_ppm=[1.8, 0.5], save=nothing)
    dims = 4
    spectrum = abs.(fftshift(fft(data, dims), dims))
    fat_range = ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
    lipid = maximum(selectdim(spectrum, dims, fat_range[1]:fat_range[2]); dims)
    lipid = dropdims(lipid; dims)
    all = maximum(spectrum; dims)
    all = dropdims(all; dims)
    if !isnothing(save)
        save[1](lipid, "lipid_max.nii", save[2])
        save[1](all, "all_max.nii", save[2])
    end
    return lipid, all
end

# Problem: requires brain mask
function lipid_mask_from_mrsi_pipeline(data, brain_mask, info; fat_range_ppm=[1.8, 0.5], threshold=0.3, shrink_mm=3, grow_mm=21, save=nothing)
    dims = 4
    inplane_res = info[:fov_readout] / info[:n_frequency]

    spectrum = abs.(fftshift(fft(data, dims), dims))
    fat_range = ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
    ftspectramax = maximum(selectdim(spectrum, dims, fat_range[1]:fat_range[2]); dims)
    
    lipid_mask = ftspectramax .>= threshold * maximum(ftspectramax)
    
    shrinked_brain = shrink2D(brain_mask, shrink_mm / inplane_res)
    corner_mask = grow2D(brain_mask, grow_mm / inplane_res)
    fat_allowed_ring = corner_mask .& .!shrinked_brain
    
    if !isnothing(save)
        save[1](ftspectramax, "ftspectramax.nii", save[2])
        save[1](lipid_mask, "lipid_mask_all.nii", save[2])
        save[1](shrinked_brain, "shrinked_brain.nii", save[2])
        save[1](fat_allowed_ring, "fat_allowed_ring.nii", save[2])
    end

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

function get_masks(csi, info; brain_mask=nothing, lipid_mask=nothing, kw...)
    sz = size(csi)[1:3]
    brain = if ispath(brain_mask)
        read_raw(brain_mask, sz) .!= 0        
    else
        watermask(info[:filename])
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
