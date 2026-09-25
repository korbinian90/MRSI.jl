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
    for (dim, centre) in zip(1:3, (:symmetric, :symmetric, :fft))
        n_in, n_out = size(resized, dim), matrix_size[dim]
        n_in == n_out && continue
        resized = apply_along(resize_operator(n_in, n_out, centre), resized, dim)
    end
    return resized === data ? copy(data) : resized
end

"""
    resize_operator(n_in, n_out, centre)

The `n_out × n_in` real matrix that interpolates a sampling of one FOV onto another
sampling of it with the trigonometric polynomial of the smaller band. `centre` is
`:symmetric` (voxel centres at ±(n-1)/2 voxels) or `:fft` (FOV centre on voxel n÷2+1).
"""
function resize_operator(n_in, n_out, centre)
    n = min(n_in, n_out)
    m_max = n ÷ 2
    # Nyquist weight: halved when it is the input's own (zero-filling), whole when
    # both halves fold onto the smaller output grid (cutting)
    nyquist = n_out < n_in ? 1.0 : 0.5
    x_in = grid_positions(n_in, centre)
    x_out = grid_positions(n_out, centre)
    R = zeros(n_out, n_in)
    for j in 1:n_in, i in 1:n_out
        d = x_out[i] - x_in[j]
        s = 1.0
        for m in 1:m_max
            w = iseven(n) && m == m_max ? nyquist : 1.0
            s += 2w * cospi(2m * d)
        end
        R[i, j] = s / n_in
    end
    return R
end

# Voxel centres in units of the FOV, relative to its centre
function grid_positions(n, centre)
    centre === :symmetric && return ((1:n) .- (n + 1) / 2) ./ n
    centre === :fft && return ((1:n) .- (n ÷ 2 + 1)) ./ n
    throw(ArgumentError("centre must be :symmetric or :fft, got $(repr(centre))"))
end

function apply_along(R, data, dim)
    perm = [dim; setdiff(1:ndims(data), dim)]
    moved = permutedims(data, perm)
    rest = size(moved)[2:end]
    resized = Matrix{real(float(eltype(data)))}(R) * reshape(moved, size(moved, 1), :)
    return permutedims(reshape(resized, size(R, 1), rest...), invperm(perm))
end
