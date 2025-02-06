function freq_fit_Hz(scan_info::Dict)
    data = MRSI.read_direct(scan_info[:PHASCOR])
    freq_drift = fit_frequency.(data)
    return freq_drift_to_Hz.(freq_drift, scan_info[:ONLINE][:dwelltime])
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

freq_drift_to_Hz(freq, dwelltime) = freq / 2pi / (dwelltime / 1e9)

function unwrap_1D(x)
    y = copy(x)
    for i in axes(x, 1)[2:end]
        y[i] = y[i - 1] + rem2pi(y[i] - y[i - 1], RoundNearest)
    end
    return y
end
