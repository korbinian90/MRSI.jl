"""
    resize_grid(data, matrix_size)

`data` (x, y, z, ...) on a `matrix_size = (nx, ny, nz)` grid of the same FOV, by zero-filling
or cutting k-space along each spatial dimension; trailing dimensions are carried along. For
coil weights or a CSI of a scan with the same FOV but another matrix.
The grids are those `reconstruct` produces (in plane centred, along z the FOV centre on
partition `n ÷ 2 + 1`), so an object keeps its position. Image values are interpolated, not
rescaled: a uniform image keeps its value.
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
