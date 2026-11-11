"""
    fourier_transform(kdata, kspace_coordinates, n_grid)
Fourier transform from kspace to a slice. Can be one circle or whole slice
"""
function fourier_transform(kdata::AbstractArray{T}, c::Circle, gradient_delay_us) where T
    n_grid = c[:n_frequency]
    dft_matrix = get_dft_matrix(c, n_grid, gradient_delay_us, T)
    data_matrix = reshape(kdata, size(dft_matrix, 2), :)
    image_matrix = dft_matrix * data_matrix
    image = reshape(image_matrix, n_grid, n_grid, size(kdata)[2:end]...) # one slice
    return image
end

fourier_transform(kdata, c::Circle, gradient_delay_us, ::Nothing) = fourier_transform(kdata, c, gradient_delay_us)

"""
    fourier_transform(kdata, c::Circle, gradient_delay_us, resample)

The transform onto the circle's grid followed by `resample`, an `(n_out, n_grid)` matrix
applied along both in-plane axes. The DFT factorises per k-space sample into the two
axes, so `resample` is applied to each factor: neither the `n_grid x n_grid` image nor
its DFT matrix is formed, and nothing is memoized.
"""
function fourier_transform(kdata::AbstractArray{T}, c::Circle, gradient_delay_us, resample::AbstractMatrix) where T
    xy = T(read_first_kspace_coordinate_normalized(c))
    k = construct_circle_coordinates(xy, c[:n_points_on_circle], gradient_delay_to_rad(gradient_delay_us, c))
    r_range = c[:n_frequency] / 2 - 0.5
    along(r, k_axis) = resample * cis.(-2pi .* r .* transpose(k_axis))
    bx = along(r_range:-1:-r_range, real.(k)) # includes LR flip, as calculate_dft_matrix
    by = along(-r_range:r_range, imag.(k))
    n_out = size(resample, 1)
    dft_matrix = reshape(reshape(bx, n_out, 1, :) .* reshape(by, 1, n_out, :), n_out^2, :)
    image_matrix = T.(dft_matrix) * reshape(kdata, length(k), :)
    return reshape(image_matrix, n_out, n_out, size(kdata)[2:end]...)
end

"""
    resample_matrix(n_in, n_out, position, window)

Fourier interpolation from `n_in` to `n_out` samples over one field of view, as an
`(n_out, n_in)` matrix. Keeps the frequencies `abs(s) <= min(n_in, n_out)/2`, each at
full amplitude and weighted by `window(s, n_out)`, so a signal band-limited to them is
interpolated exactly. The band edge `-+n_out/2` of an even `n_out < n_in` is one frequency
on the output grid and gets both input modes; the band edge of an even `n_in` is one input
mode, split evenly between `-+n_in/2` at `n_out >= n_in`. `position(i, n)` is the centre
of sample `i` of `n` in units of the field of view.
"""
function resample_matrix(n_in, n_out, position, window)
    band = min(n_in, n_out) ÷ 2
    weights = [(s == 0 || 2s == n_in ? 1 : 2) * window(s, n_out) for s in 0:band]
    return [sum(weights[s+1] * cospi(2s * (position(o, n_out) - position(i, n_in))) for s in 0:band) / n_in
            for o in 1:n_out, i in 1:n_in]
end

# pixel centres of the in-plane grid, as calculate_dft_matrix places them
position_in_plane(i, n) = (i - (n + 1) / 2) / n

"""
    get_dft_matrix(circle::Circle, n_grid)
Retrieves the DFT matrix for a given circle. Memoizes the matrix for the same circle
"""
function get_dft_matrix(circle::Circle, n_grid, gradient_delay_us, datatype)
    xy = datatype(read_first_kspace_coordinate_normalized(circle))
    gradient_delay_rad = gradient_delay_to_rad(gradient_delay_us, circle)
    # the memoization cache is a plain Dict, so the lookup has to be serialised now
    # that circles are reconstructed in parallel. It is a hash lookup against tens of
    # milliseconds of transform, so the contention does not matter.
    return Base.lock(dft_matrix_lock) do
        calculate_dft_matrix(xy, circle[:n_points_on_circle], n_grid, gradient_delay_rad)
    end
end

const dft_matrix_lock = ReentrantLock()

@memoize function calculate_dft_matrix(xy::Complex, n_points_on_circle, n_grid, gradient_delay_rad)
    kspace_coordinates = construct_circle_coordinates(xy, n_points_on_circle, gradient_delay_rad)
    return calculate_dft_matrix(kspace_coordinates, n_grid)
end

function calculate_dft_matrix(kspace_coordinates::AbstractArray{T}, n_grid) where T
    r_range = n_grid / 2 - 0.5
    rx = r_range:-1:-r_range # includes LR flip
    ry = reshape(-r_range:r_range, 1, :)
    ks = reshape(kspace_coordinates, 1, 1, :)
    f(rx, ry, k) = exp(T(im * -2pi * (rx * real(k) + ry * imag(k))))
    dft_matrix = f.(rx, ry, ks) # size: (n_grid, n_grid, n_kspace)
    return reshape(dft_matrix, n_grid * n_grid, :)
end

function fft_slice_dim!(image::AbstractArray{T,5}) where {T}
    for i in axes(image, 4), j in axes(image, 5)
        image[:, :, :, i, j] .= fft_slice_dim(image[:, :, :, i, j])
    end
end
fft_slice_dim(image; dims=3) = fftshift(fft(ifftshift(image, dims), dims), dims)
ifft_slice_dim(image; dims=3) = fftshift(ifft(ifftshift(image, dims), dims), dims)
