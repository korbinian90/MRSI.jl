# requires normalized radius r in (-0.5, 0.5)
hamming_filter(r) = 0.54 + 0.46 * cos(2π * r)

# zero from |r| = 0.5 outwards, where the cosine would rise again
hann_filter(r) = abs(r) < 0.5 ? 0.5 + 0.5 * cos(2π * r) : zero(r)

# :none is no window, 1 everywhere
const KSPACE_WINDOWS = (:hamming, :hann, :none)

"""Reject an unknown `kspace_window` before the threaded per-circle loop runs."""
function check_kspace_window(kspace_window)
    kspace_window in KSPACE_WINDOWS ||
        throw(ArgumentError("kspace_window must be :hamming, :hann or :none, got $(repr(kspace_window))"))
    return nothing
end

"""The `kspace_window` (`:hamming`, `:hann` or `:none`) at the normalized radius `r`."""
function kspace_window_filter(kspace_window, r)
    check_kspace_window(kspace_window)
    kspace_window === :none && return one(r)
    return kspace_window === :hann ? hann_filter(r) : hamming_filter(r)
end

function kspace_window_z!(csi::AbstractArray{T, 5}, kspace_window) where T
    n_slices = size(csi, 3)
    n_slices > 1 && kspace_window !== :none || return csi
    filter = kspace_window_kernel_z(kspace_window, n_slices)
    @inbounds for j in axes(csi, 5), i in axes(csi, 4)
        slab = csi[:, :, :, i, j]
        slab_k = ifft_slice_dim(slab)
        slab_k .*= filter
        csi[:, :, :, i, j] = fft_slice_dim(slab_k)
    end
    return csi
end

function kspace_window_z!(csi::AbstractArray, kspace_window)
    n_slices = size(csi, 3)
    n_slices > 1 && kspace_window !== :none || return csi
    csi_k = ifft_slice_dim(csi)
    csi_k .*= kspace_window_kernel_z(kspace_window, n_slices)
    csi .= fft_slice_dim(csi_k)
    return csi
end

hamming_filter_z!(csi) = kspace_window_z!(csi, :hamming)
hamming_filter_z(csi) = hamming_filter_z!(copy(csi))

function hamming_filter_kernel_z(n_slices)
    slice_radii = range(-0.5, 0.5, n_slices)
    filter = hamming_filter.(slice_radii)
    filter = reshape(filter, 1, 1, :) # to apply the filter in the 3rd dimension
    return filter
end

"""The z kernel of `kspace_window`, shaped to multiply the partition dimension."""
function kspace_window_kernel_z(kspace_window, n_slices)
    check_kspace_window(kspace_window)
    kspace_window === :hamming && return hamming_filter_kernel_z(n_slices)
    kspace_window === :none && return ones(1, 1, n_slices)
    # the Hann zero lies half a partition beyond the outer partitions, so none gets weight 0
    slice_radii = ((1:n_slices) .- (n_slices + 1) / 2) ./ n_slices
    return reshape(hann_filter.(slice_radii), 1, 1, :)
end
