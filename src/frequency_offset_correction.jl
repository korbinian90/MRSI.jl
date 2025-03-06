function frequency_offset_correction!(data, info; dim=2, fill_factor=2)
    freq = calculate_frequency(info, fill_factor) # size: (nFid,)
    freq = to_dim(freq, dim) # size: (1,nFid)

    timeoffset = 0:info[:n_points_on_circle]-1 # size: (nPoints,)

    correction = exp.(2pi * im .* freq .* timeoffset) # size: (nPoints,nFid)

    filled_data = zeros(eltype(data), size(correction)..., size(data)[3:end]...)
    filled_data[:, 1:size(data, 2), :] .= data

    kdata = ifftshift(ifft(filled_data, dim), dim)
    kdata .*= correction
    data .= fft(fftshift(kdata, dim), dim)[:, 1:size(data, 2), :]
end

function calculate_frequency(info, fill_factor=2)
    vecsize = round(Int, info[:n_fid] * fill_factor)
    return ((0:vecsize-1) ./ vecsize .+ 0.5 * (1 / vecsize - 1)) ./ info[:n_points_on_circle] .* info[:n_TI]
end

to_dim(arr, dim) = reshape(arr, ones(Int, dim - 1)..., :)
