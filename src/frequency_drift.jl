# The navigator (PHASCOR) ADC dwell in ns. The sequence fixes it; no header carries it.
const NAVIGATOR_DWELLTIME_NS = 90_000

struct FrequencyDrift
    positions::Vector{Int}
    drift::Vector{Float64}
end

function get_frequency_drift_with_positions(scan_info::MeasurementInfo; freq_drift_precision=2*16384, kw...)
    drift = freq_fit_Hz(scan_info; freq_drift_precision)
    positions = [first(h.data_position) for h in scan_info[:PHASCOR][:headers]]
    return FrequencyDrift(positions, drift)
end

function freq_fit_Hz(scan_info::MeasurementInfo; freq_drift_precision=2*16384)
    data = MRSI.read_direct(scan_info[:PHASCOR])
    return spec_max_freq.(data; larmor_frequency=scan_info[:larmor_frequency], len=freq_drift_precision)
end

function zerofilling(d, len=16384)
    filled = zeros(eltype(d), len)
    filled[1:size(d, 1)] = d
    return filled
end

function spec_max_freq(data; larmor_frequency, dwelltime=NAVIGATOR_DWELLTIME_NS, len=16384, max_drift_ppm=1.7)
    filled = zerofilling(data, len)
    spec = fftshift(fft(filled))
    mid = (length(spec) ÷ 2) + 1
    # The lipid peak sits a fixed ppm below water, so exclude it by a ppm offset;
    # a fixed-Hz cutoff would only clear it at high field.
    max_drift = max_drift_ppm * larmor_frequency / 1e6
    drift_range = max_drift * (dwelltime / 1e9) * length(spec)
    search_range = round(Int, max(1, mid - drift_range)):length(spec)
    ind = findmax(abs.(spec[search_range]))[2] + first(search_range) - 1
    freq = (ind - mid) / (dwelltime / 1e9) / length(spec)
    return -freq
end

function spec_max_freq(data::AbstractArray{T,2}; kwargs...) where {T}
    fit = [spec_max_freq(data[:,cha]; kwargs...) for cha in axes(data,2)]
    return truncated_mean(fit; trim_fraction=0.2)
end

"""
    truncated_mean(x; trim_fraction=0.2)

Compute the mean after removing `trim_fraction` of values from each tail.
For 32 channels with trim_fraction=0.2, removes 6 lowest and 6 highest values.
"""
function truncated_mean(x; trim_fraction=0.2)
    sorted = sort(x)
    n = length(sorted)
    trim_count = floor(Int, n * trim_fraction)
    trimmed = sorted[(trim_count + 1):(n - trim_count)]
    return mean(trimmed)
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

function unwrap_1D(x)
    y = copy(x)
    for i in axes(x, 1)[2:end]
        y[i] = y[i - 1] + rem2pi(y[i] - y[i - 1], RoundNearest)
    end
    return y
end

function frequency_drift_correction!(adc, freq_drift, head, info)
    n_TI = head[:n_TI]
    n_points_on_circle = get_n_points_on_circle(head, info[:oversampling_factor])
    dwelltime = info[:dwelltime]
   
    adc_dwelltime = dwelltime * n_TI / n_points_on_circle
    time = (0:(size(adc,1) - 1)) .* adc_dwelltime ./ 1e9 # in seconds
    
    correction = exp.((-im * 2pi * freq_drift) .* time)
    
    adc .*= correction
end

function get_frequency_drift_for_adc(frequency_drift, head)
    positions = frequency_drift.positions
    adc_pos = first(head.data_position)
    
    idx = findlast(p -> p <= adc_pos, positions) # TODO time and maybe replace with binary search
    if isnothing(idx)
        @warn "No frequency drift data available for this ADC position: $adc_pos; first: $(first(positions)); last: $(last(positions))" maxlog=2
        return 0.0
    end
    
    return frequency_drift.drift[idx]
end
