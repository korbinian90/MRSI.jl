"""
    resize_grid(data, matrix_size)

`data` (x, y, z, ...) resampled onto a `matrix_size = (nx, ny, nz)` grid covering the
same FOV, by zero-filling or cutting k-space along each spatial dimension. Brings the
coil weights or the CSI of a scan with the same FOV but another matrix onto this grid.
Trailing dimensions (FID points, channels) are carried along.

The grids are the ones `reconstruct` produces: in-plane the voxel centres lie symmetric
about the FOV centre (half a voxel off it at an even size), along the partitions the FOV
centre is voxel `n ÷ 2 + 1`, where `fft_slice_dim` puts it. Both hold at odd and even
sizes, so an object keeps its position. At an even size the Nyquist term is split evenly
between +n/2 and -n/2 when zero-filling and kept whole when cutting, so a real, centred
object stays real and centred, and resizing up and back down returns the input.

Image values are interpolated, not rescaled: a uniform image keeps its value, so the sum
over voxels grows with the voxel count (k-space energy is not preserved).
"""
function resize_grid(data::AbstractArray, matrix_size)
    length(matrix_size) == 3 || throw(ArgumentError("matrix_size must be (nx, ny, nz), got $matrix_size"))
    ndims(data) >= 3 || throw(ArgumentError("data must have the spatial dimensions (x, y, z) first, got size $(size(data))"))
    resized = data
    for (dim, position) in zip(1:3, (position_in_plane, position_in_plane, position_in_partitions))
        n_in, n_out = size(resized, dim), matrix_size[dim]
        n_in == n_out && continue
        resized = apply_along(resample_matrix(n_in, n_out, position, Returns(1.0)), resized, dim)
    end
    return resized === data ? copy(data) : resized
end

# partition centres, the FOV centre on partition n ÷ 2 + 1 as fft_slice_dim puts it
position_in_partitions(i, n) = (i - (n ÷ 2 + 1)) / n

function apply_along(R, data, dim)
    perm = [dim; setdiff(1:ndims(data), dim)]
    moved = permutedims(data, perm)
    rest = size(moved)[2:end]
    resized = Matrix{real(float(eltype(data)))}(R) * reshape(moved, size(moved, 1), :)
    return permutedims(reshape(resized, size(R, 1), rest...), invperm(perm))
end
