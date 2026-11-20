"""
    noise_spectrum(scan_info; n_points=<the protocol vector size>)

Mean spectrum of the raw noise readouts (NOISADJSCAN), before noise decorrelation and coil
compression, or `nothing` (with a log line) when there is none or it cannot be read. Each readout
of every channel is cut into consecutive segments of `n_points` samples (the remainder is dropped;
a shorter readout is zero-padded to `n_points`). The result is sqrt of the mean of the centred
`abs2(fft(segment))` over segments, readouts and channels: `n_points` values in raw ADC units, on
the axis of `noise_spectrum_frequencies`.
"""
function noise_spectrum(scan_info; n_points=nothing)
    if !haskey(scan_info, :NOISADJSCAN)
        @info "No NOISADJSCAN in this measurement: no noise spectrum"
        return nothing
    end
    noise = scan_info[:NOISADJSCAN]
    readouts = try
        read_direct(noise)
    catch err
        @warn "The NOISADJSCAN cannot be read ($(sprint(showerror, err))): no noise spectrum"
        return nothing
    end
    return noise_spectrum(readouts, something(n_points, noise[:vec_size]))
end

# readouts: one [samples, channels] matrix per noise ADC
function noise_spectrum(readouts::AbstractVector{<:AbstractMatrix}, n_points)
    if !(n_points isa Integer && n_points > 0)
        @warn "Noise spectrum length $n_points is not a positive integer: no noise spectrum"
        return nothing
    end
    power = zeros(Float64, n_points)
    n_segments = 0
    for readout in readouts, channel in eachcol(readout)
        samples = ComplexF64.(channel)
        length(samples) < n_points && (samples = [samples; zeros(ComplexF64, n_points - length(samples))])
        for first in 1:n_points:(length(samples) - n_points + 1)
            power .+= abs2.(fftshift(fft(samples[first:(first + n_points - 1)])))
            n_segments += 1
        end
    end
    if n_segments == 0
        @warn "The NOISADJSCAN holds no samples: no noise spectrum"
        return nothing
    end
    return sqrt.(power ./ n_segments)
end

"""
    noise_spectrum_frequencies(n_points, scan_info)

Offset in Hz from the carrier of each point of `noise_spectrum`, as the readouts are stored, at the noise dwell of
the measurement (`scan_info[:noise_dwelltime]`, ns).
"""
noise_spectrum_frequencies(n_points, scan_info) =
    collect(fftshift(fftfreq(n_points, 1e9 / sequence_dwelltime(scan_info, :noise_dwelltime, "noise"))))
