"""
    read_mrd(filename; gyromagnetic_ratio=nothing, strict=false)
    read_mrd(io::IO; gyromagnetic_ratio=nothing, strict=false)

The `MeasurementInfo` of an MRD stream that follows the acquisition schema (docs/acquisition_schema.md). From a
file the samples stay in the file until a reconstruction reads them; from any other `IO` they are read into memory.
The measurement ended regularly when its last acquisition is flagged last in measurement.
"""
read_mrd(filename::AbstractString; kw...) = open(io -> read_mrd(io, filename; kw...), filename)
read_mrd(io::IO; kw...) = read_mrd(io, nothing; kw...)

function read_mrd(io::IO, filename; kw...)
    parameters, readouts = read_stream(io; lazy=!isnothing(filename))
    return measurement_info(parameters, readouts; filename, kw...)
end

# The samples of a readout in an MRD stream file: their position in the file
struct StreamData
    position::Int
end
function read_samples(io, d::StreamData, r::Readout)
    seek(io, d.position)
    return little_endian(read!(io, Matrix{ComplexF32}(undef, r.n_samples, r.n_channels)))
end
replay_input(::StreamData, file::AbstractString) = (packages=("MRSI",), input="read_mrd(raw\"$file\")")

# The samples of a readout in the spill file of a stream reconstruction: a temporary file of samples only, so the
# provenance record has neither an input file nor a replay command
struct SpillData
    position::Int
end
read_samples(io, d::SpillData, r::Readout) = read_samples(io, StreamData(d.position), r)
input_file(::SpillData, _) = nothing

"""
    parameters, readouts = read_stream(io; lazy=false, spill=nothing, on_readout=nothing)

The measurement parameters and the readouts of an MRD stream, one message at a time. The slab geometry is that of
the first readout. The samples stay in `io` with `lazy`, go to the end of the file `spill` where one is given, and
are read into memory otherwise. `on_readout(readouts, samples, parameters)` is called after each readout is added.
"""
function read_stream(io::IO; lazy=false, spill=nothing, on_readout=nothing)
    parameters, readouts, last_in_measurement, geometry = nothing, Readout[], false, nothing
    while true
        message = read_message(io; lazy)
        first(message) === :close && break
        if first(message) === :header
            parameters = header_parameters(message[2])
        elseif first(message) === :acquisition
            _, h, data = message
            isnothing(parameters) && error("the MRD stream sends an acquisition before its header")
            readout = acquisition_readout(h, length(readouts) + 1, lazy ? StreamData(data) : spilled(spill, data))
            last_in_measurement = flag_set(h.flags, LAST_IN_MEASUREMENT)
            isnothing(readout) && continue
            push!(readouts, readout)
            isnothing(geometry) && (geometry = slab_geometry(h); merge!(parameters, Dict(pairs(geometry))))
            isnothing(on_readout) || on_readout(readouts, data, parameters)
        end
    end
    isnothing(parameters) && error("the MRD stream has no header")
    parameters[:ended_regularly] = last_in_measurement
    return parameters, readouts
end

spilled(::Nothing, data) = data
function spilled(spill::IO, data)
    position = Int(Base.position(spill))
    write(spill, little_endian(data))
    return SpillData(position)
end

"""
    write_mrd(io, parameters, readouts, source=nothing)

Write a measurement as an MRD stream: the header, every readout with its samples read from `source` (see
`read_samples`) and the slab geometry, and the close message. The last readout is flagged last in measurement when
`parameters[:ended_regularly]`.
"""
function write_mrd(io::IO, parameters, readouts, source=nothing)
    write_text(io, MRD_HEADER, header_xml(parameters))
    ended = get(parameters, :ended_regularly, true)
    geometry = acquisition_geometry(parameters[:position], parameters[:slice_normal], parameters[:in_plane_rotation])
    for (i, r) in enumerate(readouts)
        write_acquisition(io, r, read_samples(source, r); last=ended && i == lastindex(readouts), geometry)
    end
    write(io, htol(MRD_CLOSE))
    return io
end
