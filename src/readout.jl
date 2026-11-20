"""
    Readout(; type, order, circle, partition, average, repetition, adc, TI, n_samples, n_channels, n_TI,
            points_per_revolution, kstart, kz, data)

One acquired readout, as the reconstruction consumes it whatever file or stream it came from.

- `type`: the scan it belongs to, one of `SCAN_TYPES`
- `order`: its place in the acquisition order
- `circle`, `average`, `repetition`, `adc` (within one TI and average), `TI` (temporal interleave): counted from 1
- `partition`: the signed partition label, 0 at the k-space centre
- `n_TI`: the temporal interleaves the sequence declares, 0 where it declares none
- `points_per_revolution`: the nominal points per circle, before readout oversampling
- `kstart`: the first k-space point as (x integer part, x fraction in 1e-4, y integer part, y fraction in 1e-4)
- `kz`: the partition coordinate of density-weighted sampling as (sign flag, 1 negative; integer part; fraction in 1e-4)
- `data`: the samples `[n_samples, n_channels]`, or a handle `read_samples` resolves
"""
Base.@kwdef struct Readout
    type::Symbol = :ONLINE
    order::Int = 0
    circle::Int = 1
    partition::Int = 0
    average::Int = 1
    repetition::Int = 1
    adc::Int = 1
    TI::Int = 1
    n_samples::Int = 0
    n_channels::Int = 1
    n_TI::Int = 0
    points_per_revolution::Int = 0
    kstart::NTuple{4,Int} = (0, 0, 0, 0)
    kz::NTuple{3,Int} = (0, 0, 0)
    data::Any = nothing
end

# The scans a measurement consists of
const SCAN_TYPES = (:ONLINE, :PATREFSCAN, :PATREFANDIMASCAN, :NOISADJSCAN, :PHASCOR)

function Base.getindex(h::Readout, s::Symbol)
    s === :circle && return h.circle
    s === :SEG && return h.partition
    s === :REP && return h.repetition
    s === :ave && return h.average
    s === :adc && return h.adc
    s === :TI && return h.TI
    s === :n_adc_points && return h.n_samples
    s === :n_TI && return h.n_TI
    error("a readout has no $s")
end

"""
    read_samples(io, readout)

The samples of `readout`, `[n_samples, n_channels]`. `io` is the source `open_source` opened.
"""
read_samples(io, r::Readout) = read_samples(io, r.data, r)
read_samples(_, data::AbstractMatrix, ::Readout) = data

# The source the samples are read from: the file `filename`, or none where the readouts hold their samples
open_source(f, ::Nothing) = f(nothing)
open_source(f, filename::AbstractString) = open(f, filename)
