function freq_fit_Hz(scan_info::Dict)
    data = MRSI.read_direct(scan_info[:PHASCOR])
    return spec_max_freq(data)
end

function zerofilling(d, len=16384)
    filled = zeros(eltype(d), len)
    filled[1:size(d, 1)] = d
    return filled
end

function spec_max_freq(data; dwelltime=90000, len=16384)
    filled = zerofilling(data, len)
    spec = fftshift(fft(filled))
    ind = findmax(abs.(spec))[2]
    mid = (length(spec) / 2)
    freq = (ind - mid) / (dwelltime / 1e9) / length(spec)
    return -freq
end

function spec_max_freq(data::AbstractArray{T,2}; dwelltime=90000, zerofactor=100) where {T}
    fit = [spec_max_freq(data[:,cha]; dwelltime, zerofactor) for cha in axes(data,2)]
    return median(fit)
end

function fit_frequency(data)
    freq_cor = unwrap_1D(angle.(data))
    n = length(freq_cor)
    # linear fit via matrix division (probably easier in C++)
    A = [ones(n) 0:(n-1)]
    coeffs = A \ freq_cor
    return coeffs[2]
end

function fit_frequency_plain(data)
    freq_cor = unwrap_1D(angle.(data))
    return slope(freq_cor)
end

function slope(y)
    n = length(y)
    x = 1:n
    return (n * sum(x.*y) - sum(x) * sum(y)) / (n * sum(x.^2) - sum(x)^2)
end

freq_drift_to_Hz(freq, dwelltime=90000) = -freq / (2pi) / (dwelltime / 1e9)

function unwrap_1D(x)
    y = copy(x)
    for i in axes(x, 1)[2:end]
        y[i] = y[i - 1] + rem2pi(y[i] - y[i - 1], RoundNearest)
    end
    return y
end
