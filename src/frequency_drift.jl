# The navigator (PHASCOR) ADC dwell in ns. The sequence fixes it; no header carries it.
const NAVIGATOR_DWELLTIME_NS = 90_000

# Options of the frequency drift correction. The first of each list is the default.
const FREQUENCY_DRIFT_DEFAULTS = (; correction=:first_TI, estimator=:summed_power, reference=:first_navigators)
const FREQUENCY_DRIFT_CORRECTIONS = (:first_TI, :per_TI, :per_circle_mean, :per_circle)
const FREQUENCY_DRIFT_ESTIMATORS = (:summed_power, :channel_peaks)
const FREQUENCY_DRIFT_REFERENCES = (:first_navigators, :absolute)

# Navigators whose mean is the zero of `:first_navigators`
const DRIFT_REFERENCE_NAVIGATORS = 5
# `:summed_power` refines the peak by a power centroid of this half width, repeated this often
const DRIFT_CENTROID_HALFWIDTH_HZ = 150
const DRIFT_CENTROID_ITERATIONS = 4
# The first bin of the search window at this fraction of the peak: the peak is a line cut by the window, not water
const WINDOW_EDGE_PEAK_FRACTION = 0.9

struct FrequencyDrift
    positions::Vector{Int}
    drift::Vector{Float64}
end

"""
    get_frequency_drift_with_positions(scan_info; frequency_drift_estimator=:summed_power,
                                       frequency_drift_reference=:first_navigators)

Drift in Hz of every PHASCOR navigator, with the file position of each.

`frequency_drift_estimator`:
- `:summed_power`: the peak of the spectral power summed over the channels, searched from
  -1.7 ppm upwards, refined by a power centroid over +-150 Hz (4 iterations). Channels
  weigh in by their signal, so those without water cannot move the result. If the first bin of the
  search window is nearly as strong as its peak (90 %), the peak is lipid below the window: that is reported with a warning.
- `:channel_peaks`: the spectral peak of each channel, 20 % trimmed mean over the channels.

`frequency_drift_reference`:
- `:first_navigators`: the estimate minus the mean of the first 5 navigators; while fewer
  than 5 exist, the mean of those that do, so a value never depends on a later navigator.
  The estimate itself is not a physical quantity (it depends on the estimator and on what
  else lies in the search window), the change since the start is.
- `:absolute`: the estimate as it is.
"""
function get_frequency_drift_with_positions(scan_info::MeasurementInfo; freq_drift_precision=2*16384,
        frequency_drift_estimator=FREQUENCY_DRIFT_DEFAULTS.estimator,
        frequency_drift_reference=FREQUENCY_DRIFT_DEFAULTS.reference, kw...)
    check_frequency_drift_option(:frequency_drift_reference, frequency_drift_reference, FREQUENCY_DRIFT_REFERENCES)
    drift = freq_fit_Hz(scan_info; freq_drift_precision, frequency_drift_estimator)
    if frequency_drift_reference === :first_navigators
        drift = drift_relative_to_first(drift)
    end
    positions = [first(h.data_position) for h in scan_info[:PHASCOR][:headers]]
    return FrequencyDrift(positions, drift)
end

function freq_fit_Hz(scan_info::MeasurementInfo; freq_drift_precision=2*16384, frequency_drift_estimator=FREQUENCY_DRIFT_DEFAULTS.estimator)
    check_frequency_drift_option(:frequency_drift_estimator, frequency_drift_estimator, FREQUENCY_DRIFT_ESTIMATORS)
    data = MRSI.read_direct(scan_info[:PHASCOR])
    larmor_frequency = scan_info[:larmor_frequency]
    if frequency_drift_estimator === :channel_peaks
        return spec_max_freq.(data; larmor_frequency, len=freq_drift_precision)
    end
    peaks = summed_power_peak.(data; larmor_frequency, len=freq_drift_precision)
    n_edge = count(p -> p.at_window_start, peaks)
    n_edge > 0 && @warn "Frequency drift: $n_edge of $(length(peaks)) navigators have their strongest line at the lower edge " *
        "of the search window, where the spectrum is as strong as at its peak: a line below the window (lipid), not water. " *
        "Their drift is not the water frequency, and the correction with it is wrong."
    return [p.drift for p in peaks]
end

function check_frequency_drift_option(name, value, choices)
    value in choices && return value
    throw(ArgumentError("$name must be one of $(join(repr.(choices), ", ")), got $(repr(value))"))
end

"""Refuse an unknown drift option now, rather than after the navigators were read."""
function check_frequency_drift_options(; correction, estimator, reference)
    isnothing(correction) || check_frequency_drift_option(:frequency_drift_correction, correction, FREQUENCY_DRIFT_CORRECTIONS)
    check_frequency_drift_option(:frequency_drift_estimator, estimator, FREQUENCY_DRIFT_ESTIMATORS)
    check_frequency_drift_option(:frequency_drift_reference, reference, FREQUENCY_DRIFT_REFERENCES)
end

# Each value minus the mean of the first `n` values, or of all before it while fewer than `n` exist.
drift_relative_to_first(drift, n=DRIFT_REFERENCE_NAVIGATORS) =
    [d - mean(@view drift[1:min(i, n)]) for (i, d) in pairs(drift)]

function zerofilling(d, len=16384)
    filled = zeros(eltype(d), len)
    filled[1:size(d, 1)] = d
    return filled
end

# Bins of the shifted spectrum to search for the water peak: from `max_drift_ppm` below the carrier up.
function drift_search_range(len, larmor_frequency, dwelltime, max_drift_ppm)
    mid = (len ÷ 2) + 1
    # The lipid peak sits a fixed ppm below water, so exclude it by a ppm offset;
    # a fixed-Hz cutoff would only clear it at high field.
    max_drift = max_drift_ppm * larmor_frequency / 1e6
    drift_range = max_drift * (dwelltime / 1e9) * len
    return round(Int, max(1, mid - drift_range)):len
end

function spec_max_freq(data; larmor_frequency, dwelltime=NAVIGATOR_DWELLTIME_NS, len=16384, max_drift_ppm=1.7)
    filled = zerofilling(data, len)
    spec = fftshift(fft(filled))
    mid = (length(spec) ÷ 2) + 1
    search_range = drift_search_range(length(spec), larmor_frequency, dwelltime, max_drift_ppm)
    ind = findmax(abs.(spec[search_range]))[2] + first(search_range) - 1
    freq = (ind - mid) / (dwelltime / 1e9) / length(spec)
    return -freq
end

"""
    spec_summed_power_freq(data; larmor_frequency)

Drift in Hz of one navigator `data[sample, channel]`: the peak of the power spectrum summed
over the channels, in double precision, refined by a power centroid.
"""
spec_summed_power_freq(data; kwargs...) = summed_power_peak(data; kwargs...).drift

# The drift of `spec_summed_power_freq`, and whether the first bin of the search window is as strong as its peak.
# Then the edge of the window cuts a stronger line below it (lipid) and the peak is not water.
function summed_power_peak(data::AbstractVecOrMat; larmor_frequency, dwelltime=NAVIGATOR_DWELLTIME_NS, len=16384, max_drift_ppm=1.7,
        centroid_halfwidth_Hz=DRIFT_CENTROID_HALFWIDTH_HZ, centroid_iterations=DRIFT_CENTROID_ITERATIONS)
    dt = dwelltime / 1e9
    n = size(data, 1)
    filled = zeros(ComplexF64, len)
    power = zeros(Float64, len)
    for cha in axes(data, 2)
        filled[1:n] .= view(data, :, cha)
        power .+= abs2.(fft(filled))
    end
    power = fftshift(power)
    search_range = drift_search_range(len, larmor_frequency, dwelltime, max_drift_ppm)
    window = @view power[search_range]
    any(>(0), window) || error("The navigator holds no signal in the search window")

    peak = argmax(window)
    k = float(peak - 1)
    halfwidth = round(Int, centroid_halfwidth_Hz * dt * len)
    for _ in 1:centroid_iterations
        lo = max(0, round(Int, k) - halfwidth)
        hi = min(length(window) - 1, round(Int, k) + halfwidth)
        total = sum(@view window[(lo + 1):(hi + 1)])
        total > 0 || break
        k = sum(j -> j * window[j + 1], lo:hi) / total
    end
    freq = (first(search_range) - 1 + k - (len ÷ 2)) / dt / len
    return (; drift=-freq, at_window_start=window[1] >= WINDOW_EDGE_PEAK_FRACTION * window[peak])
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
        @warn "ADC at file position $adc_pos precedes the first navigator ($(first(positions))): no drift correction for it" maxlog=2
        return 0.0
    end
    
    return frequency_drift.drift[idx]
end
