# requires normalized radius r in (-0.5, 0.5)
hamming_filter(r) = 0.54 + 0.46 * cos(2π * r)

function hamming_filter_z!(csi::AbstractArray{T, 5}) where T
    n_slices = size(csi, 3)
    n_slices > 1 || return csi
    filter = hamming_filter_kernel_z(n_slices)
    @inbounds for j in axes(csi, 5), i in axes(csi, 4)
        slab = csi[:, :, :, i, j]
        slab_k = ifft_slice_dim(slab)
        slab_k .*= filter
        csi[:, :, :, i, j] = fft_slice_dim(slab_k)
    end
    return csi
end

function hamming_filter_z!(csi::AbstractArray)
    n_slices = size(csi, 3)
    n_slices > 1 || return csi
    csi_k = ifft_slice_dim(csi)
    csi_k .*= hamming_filter_kernel_z(n_slices)
    csi .= fft_slice_dim(csi_k)
    return csi
end

hamming_filter_z(csi) = hamming_filter_z!(copy(csi))

function hamming_filter_kernel_z(n_slices)
    slice_radii = range(-0.5, 0.5, n_slices)
    filter = hamming_filter.(slice_radii)
    filter = reshape(filter, 1, 1, :) # to apply the filter in the 3rd dimension
    return filter
end
