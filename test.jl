import Pkg
Pkg.activate(@__DIR__)

using Revise, MRSI, LinearAlgebra, MriResearchTools, Mmap, FFTW, Statistics, ImageFiltering
using Statistics
relative_diff(A, B) = mean(abs.(A .- B)) / median(abs.(B))
maximum_diff(A, B) = maximum(abs.(A .- B)) / median(abs.(B))

function show_diff(A, B)
    @show relative_diff(A, B)
    @show maximum_diff(A, B)
end
#

# combined = niread("path/to/data").raw
# uncombined = niread("path/to/data").raw

invivo_datfile = "path/to/data"
scan_info = read_scan_info(invivo_datfile)
info = scan_info[:ONLINE]
reco_channels = 1:2
csi = reconstruct(scan_info[:ONLINE]; reco_channels)
refscan = reconstruct(scan_info[:PATREFSCAN]; reco_channels)

outfolder = "path/to/data"
mkpath(outfolder)
# refscan = reconstruct(scan_info[:PATREFSCAN])

ref_point_for_combine = 5
combined = coil_combine(csi, refscan; ref_point_for_combine)
savenii(combined, "combined.nii.gz", outfolder)
#
brain_mask = MRSI.brain_mask_from_csi(combined, refscan, scan_info[:ONLINE]; save=(savenii, outfolder))
savenii(brain_mask, "brain_mask.nii.gz", outfolder)
##
csi_reg = MRSI.lipid_suppression!(csi, brain_mask, scan_info[:ONLINE]; save=(savenii, outfolder), L2_beta=1e10)

combined_reg = coil_combine(csi_reg, refscan; ref_point_for_combine)
savenii(combined_reg, "combined_reg.nii.gz", outfolder)

#
range = MRSI.ppm_to_vecsize_point.(Ref(info), [4.2, 0]) |> x -> x[1]:x[2]
combined_spec = real.(fftshift(fft(combined, 4), 4))[:,:,:,range]
savenii(combined_spec, "combined_spec.nii.gz", outfolder)
combined_reg_spec = real.(fftshift(fft(combined_reg, 4), 4))[:,:,:,range]
savenii(combined_reg_spec, "combined_reg_spec.nii.gz", outfolder)

#
valid = isfinite.(combined_reg) .& (combined_reg .!= 0)
show_diff(combined[valid], combined_reg[valid])
savenii(combined_spec .- combined_reg_spec, "spec_diff.nii.gz", outfolder)

##
data = uncombined[:,:,:,:,2]
@time brainmask = MRSI.brain_mask_from_csi(data, refscan, info)
@time lipid_mask = MRSI.lipid_mask_from_mrsi_pipeline(data, brainmask, info)

savenii(brainmask, "brain_mask.nii.gz", outfolder)
savenii(lipid_mask, "lipid_mask.nii.gz", outfolder)

##
res = info[:fov_readout] / info[:n_frequency] # y
res = info[:fov_phase] / info[:n_frequency] # x


##
data = uncombined[:,:,:,:,2]
fat_range_ppm=[1.8, 0.5]
threshold=0.3
dims = 4
spectrum = abs.(fftshift(fft(data, dims), dims))
# savenii(spectrum, "spec.nii.gz", outfolder)
fat_range = MRSI.ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
ftspectramax = maximum(selectdim(spectrum, dims, fat_range[1]:fat_range[2]); dims)
savenii(ftspectramax, "ftspectramax.nii.gz", outfolder)

lipid_mask = ftspectramax .>= threshold * @show maximum(ftspectramax);
savenii(lipid_mask, "lipid_mask_1.nii.gz", outfolder)
tumor_mask = MRSI.shrink(brain_mask, 1)
savenii(tumor_mask, "tumor_mask.nii.gz", outfolder)
corner_mask = MRSI.grow(brain_mask, 6)
savenii(corner_mask, "corner_mask.nii.gz", outfolder)
fat_allowed_ring_mask = corner_mask .& .!tumor_mask
savenii(fat_allowed_ring_mask, "fat_allowed_ring_mask.nii", outfolder)

final_lipid_mask = lipid_mask .& fat_allowed_ring_mask
savenii(final_lipid_mask, "final_lipid_mask.nii.gz", outfolder)

##
outfolder = "path/to/data"
mkpath(outfolder)
data = uncombined[:,:,:,:,1]
fat_range_ppm=[1.8, 0.5]
threshold=0.3
shrink_mm=3
grow_mm=21
dims = 4
inplane_res = info[:fov_readout] / info[:n_frequency]

spectrum = abs.(fftshift(fft(data, dims), dims))
fat_range = MRSI.ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
ftspectramax = maximum(selectdim(spectrum, dims, fat_range[1]:fat_range[2]); dims)
savenii(ftspectramax, "ftspectramax.nii", outfolder)

lipid_mask = ftspectramax .>= threshold * maximum(ftspectramax)
savenii(lipid_mask, "lipid_mask_1.nii", outfolder)

savenii(brainmask, "brainmask.nii", outfolder)
shrinked_brain = MRSI.shrink2D(brainmask, shrink_mm / inplane_res)
savenii(shrinked_brain, "shrinked_brain.nii", outfolder)
corner_mask = MRSI.grow2D(brainmask, grow_mm / inplane_res)
savenii(corner_mask, "corner_mask.nii", outfolder)
fat_allowed_ring = corner_mask .& .!shrinked_brain
savenii(fat_allowed_ring, "fat_allowed_ring.nii", outfolder)

final_lipid_mask = lipid_mask .& fat_allowed_ring
savenii(final_lipid_mask, "final_lipid_mask.nii", outfolder)

##
r = grow_mm / inplane_res
grow = ones(size(brainmask))
for slice in axes(brainmask, 3)
    grow[:,:,slice] = imfilter(brainmask[:,:,slice], Kernel.gaussian((r, r)))
end
savenii(grow, "grow.nii", outfolder)
savenii(grow .> 0.11, "grow_mask.nii", outfolder)
##
r = 5
mask = niread("path/to/data")
savenii(imfilter(mask, Kernel.gaussian((r, r, r))), "water_mask_smoothed.nii.gz", "path/to/data")

##
r = 100
x = zeros(200, 200, 200)
x[1:50,:,:] .= 1
savenii(x, "x.nii.gz", "path/to/data")
for slice in axes(x, 3)
    x[:,:,slice] = imfilter(x[:,:,slice], Kernel.gaussian((r, r)))
end
savenii(x, "x_smoothed.nii.gz", "path/to/data")


##

invivo_datfile = "path/to/data"

# reconstruct(invivo_datfile; lipid_decon=:L2, save=savenii)

outfolder = "path/to/data"

scan_info = read_scan_info(invivo_datfile)
info = scan_info[:ONLINE]

csi = reconstruct(scan_info[:ONLINE])

savenii(csi[:,:,:,:,1:2], "csi.nii", outfolder)
##
outfolder = "path/to/data"
cha = 1
csi_cha = niread(joinpath(outfolder, "csi.nii")).raw[:,:,:,:,cha]

brain = sum(abs.(csi_cha[:,:,:,90:110]); dims=4)
savenii(brain, "brain.nii", outfolder)

combined = niread(joinpath(outfolder, "combined.nii.gz")).raw
brain_c = sum(abs.(combined[:,:,:,90:110]); dims=4)
savenii(brain_c, "brain_c.nii", outfolder)

##

##

## single channel
outfolder = "path/to/data"
mkpath(outfolder)
data = csi[:,:,:,:,1]

dims = 4
spectrum = abs.(fftshift(fft(data, dims), dims))

fat_range_ppm = [1.8, 0.5]
fat_range = MRSI.ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
fat_max = maximum(selectdim(spectrum, dims, fat_range[1]:fat_range[2]); dims)
savenii(fat_max, "fat_max_1.nii.gz", outfolder)

water_range_ppm = [5.0, 4.3]
water_range = MRSI.ppm_to_vecsize_point.(Ref(info), water_range_ppm)
water_max = maximum(selectdim(spectrum, dims, water_range[1]:water_range[2]); dims)
savenii(water_max, "water_max_1.nii.gz", outfolder)


all = maximum(spectrum; dims)
savenii(all, "all_1.nii.gz", outfolder)

savenii(water_max ./ all, "water_ratio_1.nii.gz", outfolder)
savenii(fat_max ./ all, "fat_ratio_1.nii.gz", outfolder)
savenii(water_max ./ fat_max, "fat_water_ratio_1.nii.gz", outfolder)

fat_ratio_mask = fat_max ./ all .< 0.1
MRSI.cut_to_ellipse!(fat_ratio_mask)
savenii(fat_ratio_mask, "fat_ratio_mask_1.nii.gz", outfolder)

savenii(sum(spectrum; dims), "all_sum_1.nii.gz", outfolder)

savenii(spectrum, "spec.nii.gz", outfolder)
savenii(abs.(data), "fids.nii.gz", outfolder)


## multi-channels
function easy_combine(csi; time_point=5)
    combined = zeros(eltype(csi), size(csi)[1:4])
    for channel in axes(csi, 5)
        csi_channel = selectdim(csi, 5, channel)
        combined .+= csi_channel ./ (csi_channel[:,:,:,time_point] ./ abs.(csi_channel[:,:,:,time_point]))
    end
    return combined
end

data = easy_combine(csi)

outfolder = "path/to/data"
mkpath(outfolder)

dims = 4
spectrum = abs.(fftshift(fft(data, dims), dims))

fat_range_ppm = [1.8, 0.5]
fat_range = MRSI.ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
fat_max = maximum(selectdim(spectrum, dims, fat_range[1]:fat_range[2]); dims)
savenii(fat_max, "fat_max_1.nii.gz", outfolder)

water_range_ppm = [5.0, 4.3]
water_range = MRSI.ppm_to_vecsize_point.(Ref(info), water_range_ppm)
water_max = maximum(selectdim(spectrum, dims, water_range[1]:water_range[2]); dims)
savenii(water_max, "water_max_1.nii.gz", outfolder)


all = maximum(spectrum; dims)
savenii(all, "all_1.nii.gz", outfolder)

savenii(water_max ./ all, "water_ratio_1.nii.gz", outfolder)
savenii(fat_max ./ all, "fat_ratio_1.nii.gz", outfolder)
savenii(water_max ./ fat_max, "fat_water_ratio_1.nii.gz", outfolder)

fat_ratio_mask = fat_max ./ all .< 0.1
MRSI.cut_to_ellipse!(fat_ratio_mask)
savenii(fat_ratio_mask, "fat_ratio_mask_1.nii.gz", outfolder)

savenii(sum(spectrum; dims), "all_sum_1.nii.gz", outfolder)

savenii(spectrum, "spec.nii.gz", outfolder)
savenii(abs.(data), "fids.nii.gz", outfolder)


## Load CombinedCSI.mat
using MAT

mat = matopen("path/to/data")
mat_csi = read(mat, "csi")
close(mat)


data = mat_csi["Data"]
outfolder = "path/to/data"
mkpath(outfolder)

dims = 4
spectrum = abs.(fftshift(fft(data, dims), dims))

fat_range_ppm = [1.8, 0.5]
fat_range = MRSI.ppm_to_vecsize_point.(Ref(info), fat_range_ppm)
fat_max = maximum(selectdim(spectrum, dims, fat_range[1]:fat_range[2]); dims)
savenii(fat_max, "fat_max_1.nii", outfolder)

water_range_ppm = [5.0, 4.3]
water_range = MRSI.ppm_to_vecsize_point.(Ref(info), water_range_ppm)
water_max = maximum(selectdim(spectrum, dims, water_range[1]:water_range[2]); dims)
savenii(water_max, "water_max_1.nii", outfolder)


all = maximum(spectrum; dims)
savenii(all, "all_1.nii", outfolder)

savenii(water_max ./ all, "water_ratio_1.nii", outfolder)
savenii(fat_max ./ all, "fat_ratio_1.nii", outfolder)
savenii(water_max ./ fat_max, "fat_water_ratio_1.nii", outfolder)

fat_ratio_mask = fat_max ./ all .< 0.1
MRSI.cut_to_ellipse!(fat_ratio_mask)
savenii(fat_ratio_mask, "fat_ratio_mask_1.nii", outfolder)

savenii(sum(spectrum; dims), "all_sum_1.nii", outfolder)

savenii(spectrum, "spec.nii", outfolder)
savenii(abs.(data), "fids.nii", outfolder)

##
header = niread("path/to/data").header
for channel in 1:4:32
    csi_channel = selectdim(csi, 5, channel)
    # savenii(abs.(fftshift(fft(csi_channel, 4), 4)), "spectrum_$channel.nii", "path/to/data")
    lipid, all = MRSI.lipid_mask_from_mrsi(csi_channel, info)
    lipid_mask1 = lipid ./ all .> 0.9
    
    lipid_mask2 = lipid .> @show 0.8 * mean(lipid[lipid_mask1])

    lipid_mask_easy = lipid .> mean(lipid)
    lipid_mask_easy2 = lipid .> mean(lipid_mask_easy)

    combined_mask = lipid_mask1 .& lipid_mask2
    MRSI.cut_to_ellipse!(combined_mask)
    MRSI.cut_to_ellipse!(lipid_mask1)
    MRSI.cut_to_ellipse!(lipid_mask2)
    MRSI.cut_to_ellipse!(lipid_mask_easy)
    MRSI.cut_to_ellipse!(lipid_mask_easy2)
    

    savenii(lipid, "max_lipid_$channel.nii.gz", "path/to/data", header)
    savenii(lipid_mask1, "lipid_mask1_$channel.nii.gz", "path/to/data", header)
    savenii(lipid_mask2, "lipid_mask2_$channel.nii.gz", "path/to/data", header)
    savenii(lipid_mask_easy, "lipid_mask_easy_$channel.nii.gz", "path/to/data", header)
    savenii(lipid_mask_easy2, "lipid_mask_easy2_$channel.nii.gz", "path/to/data", header)
    savenii(combined_mask, "lipid_mask_combined_$channel.nii.gz", "path/to/data", header)
end

# datfile = "path/to/data"
# datfile = "path/to/data"
datfile = "path/to/data"

scan_info = read_scan_info(datfile)[:ONLINE];
scan_info[:max_r]
scan_info[:radii]

reconstruct(datfile; do_hamming_filter=true);


## search protocol
prot = MRSI.read_twix_protocol(datfile)

# search all entries of the prot dictionary if it contains the string "MemBlock". It is a nested dictionary
for (k, v) in prot
    for (kk, vv) in v
        if occursin("MemBlock", string(kk))
            println(k, " ", kk, " ", vv)
        end 
    end
end

prot["MeasYaps"]["sWipMemBlock"][""]
##
scan_info = read_scan_info(datfile)

scan_info[:NOISADJSCAN][:headers]

[h[:n_TI] for h in MRSI.sort_into_circles(scan_info[:ONLINE][:headers], scan_info[:ONLINE])[1]]

scan_info[:ONLINE][:headers][1][:n_points_on_circle]

circles = MRSI.sort_into_circles(scan_info[:ONLINE][:headers], scan_info[:ONLINE])
circles[1][1][:n_points_on_circle]

res = open(datfile, "r") do io
    MRSI.read_adc(io, scan_info[:NOISADJSCAN][:headers][1].data_position, 32)
    vcat((MRSI.read_adc(io, head.data_position, 32) for head in scan_info[:NOISADJSCAN][:headers])...)
end




noise = MRSI.read_noise(scan_info[:NOISADJSCAN])

@time noise_correlation = MRSI.calculate_noise_correlation(noise)

# noise_scaling_factor = noise_dwelltime / (reco_dwelltime * nTempIntsPerAngInt/datasize{1}(1))
noise_scaling_factor = 1.25

scan_info[:NOISADJSCAN][:dwelltime]
scan_info[:ONLINE][:dwelltime]

##

noise_matrix_cholesky = cholesky(noise_correlation * noise_scaling_factor / 2).U

data = rand(ComplexF64, 840, 32)

circle_array = MRSI.sort_into_circles(scan_info[:ONLINE][:headers], scan_info[:ONLINE])

MRSI.read_data(circle_array[1][1], ComplexF64, noise_matrix_cholesky)

##
reconstruct(datfile; do_noise_decorrelation=true)
