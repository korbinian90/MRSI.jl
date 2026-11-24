# The MRD stream format: little-endian messages, each a UInt16 id and its content.

const MRD_CONFIG_FILE = 0x0001     # 1024 bytes
const MRD_CONFIG_TEXT = 0x0002     # UInt32 length, text
const MRD_HEADER = 0x0003          # UInt32 length, header XML
const MRD_CLOSE = 0x0004
const MRD_TEXT = 0x0005            # UInt32 length, text
const MRD_ACQUISITION = 0x03f0     # 1008
const MRD_IMAGE = 0x03fe           # 1022
const MRD_WAVEFORM = 0x0402        # 1026

# The acquisition header, packed: name, element type, count
const ACQUISITION_HEADER = (
    (:version, UInt16, 1), (:flags, UInt64, 1), (:measurement_uid, UInt32, 1), (:scan_counter, UInt32, 1),
    (:acquisition_time_stamp, UInt32, 1), (:physiology_time_stamp, UInt32, 3), (:number_of_samples, UInt16, 1),
    (:available_channels, UInt16, 1), (:active_channels, UInt16, 1), (:channel_mask, UInt64, 16),
    (:discard_pre, UInt16, 1), (:discard_post, UInt16, 1), (:center_sample, UInt16, 1),
    (:encoding_space_ref, UInt16, 1), (:trajectory_dimensions, UInt16, 1), (:sample_time_us, Float32, 1),
    (:position, Float32, 3), (:read_dir, Float32, 3), (:phase_dir, Float32, 3), (:slice_dir, Float32, 3),
    (:patient_table_position, Float32, 3),
    (:kspace_encode_step_1, UInt16, 1), (:kspace_encode_step_2, UInt16, 1), (:average, UInt16, 1),
    (:slice, UInt16, 1), (:contrast, UInt16, 1), (:phase, UInt16, 1), (:repetition, UInt16, 1), (:set, UInt16, 1),
    (:segment, UInt16, 1), (:idx_user, UInt16, 8), (:user_int, Int32, 8), (:user_float, Float32, 8),
)
const ACQUISITION_HEADER_BYTES = sum(sizeof(T) * n for (_, T, n) in ACQUISITION_HEADER)
const ACQUISITION_VERSION = 0x0001
const IMAGE_HEADER_BYTES = 198
const WAVEFORM_HEADER_BYTES = 40
# bytes per element of the image data types 1 to 8
const IMAGE_ELEMENT_BYTES = (2, 2, 4, 4, 4, 8, 8, 16)

function read_acquisition_header(io::IO)
    values = map(ACQUISITION_HEADER) do (_, T, n)
        n == 1 ? ltoh(read(io, T)) : ntuple(_ -> ltoh(read(io, T)), n)
    end
    return NamedTuple{map(first, ACQUISITION_HEADER)}(values)
end

# Fields not given are 0
function write_acquisition_header(io::IO, fields)
    for (name, T, n) in ACQUISITION_HEADER
        value = get(fields, name, n == 1 ? zero(T) : ntuple(_ -> zero(T), n))
        length(value) == n || error("acquisition header field $name takes $n values, not $(length(value))")
        for x in (n == 1 ? (value,) : value)
            y = convert(T, x)
            x isa Integer && y != x && error("acquisition header field $name cannot hold $x")
            write(io, htol(y))
        end
    end
end

# The samples in the byte order of the stream, and back
little_endian(data) = ENDIAN_BOM == 0x04030201 ? data : map(z -> complex(bswap(real(z)), bswap(imag(z))), data)

function read_bytes(io::IO, n)
    bytes = read(io, n)
    length(bytes) == n || error("the MRD stream ends inside a message")
    return bytes
end

read_text(io::IO) = first(split(String(read_bytes(io, ltoh(read(io, UInt32)))), '\0'))

function write_text(io::IO, id, text)
    bytes = Vector{UInt8}(text * '\0')
    write(io, htol(id), htol(UInt32(length(bytes))), bytes)
end

function skip_bytes(io::IO, n)
    io isa IOStream || return read_bytes(io, n)
    skip(io, n)
    position(io) <= filesize(io) || error("the MRD stream ends inside a message")
end

"""
    read_message(io; lazy=false)

The next message of an MRD stream: `(:header, xml)`, `(:acquisition, header, data)`, `(:close,)`, or `(:other,)` for a
message without content for the reconstruction (configuration, text, image, waveform). `(:close,)` at the end of
the stream. The samples `data` are a [samples, channels] `ComplexF32` matrix, or with `lazy` their position in `io`.
"""
function read_message(io::IO; lazy=false)
    eof(io) && return (:close,)
    id = ltoh(read(io, UInt16))
    if id == MRD_ACQUISITION
        h = read_acquisition_header(io)
        skip_bytes(io, 4 * h.number_of_samples * h.trajectory_dimensions)
        if lazy
            offset = Int(position(io))
            skip_bytes(io, 8 * h.number_of_samples * h.active_channels)
            return (:acquisition, h, offset)
        end
        data = Matrix{ComplexF32}(undef, h.number_of_samples, h.active_channels)
        read!(io, data)
        return (:acquisition, h, little_endian(data))
    elseif id == MRD_HEADER
        return (:header, read_text(io))
    elseif id == MRD_CLOSE
        return (:close,)
    elseif id in (MRD_CONFIG_TEXT, MRD_TEXT)
        read_text(io)
    elseif id == MRD_CONFIG_FILE
        skip_bytes(io, 1024)
    elseif id == MRD_IMAGE
        header = read_bytes(io, IMAGE_HEADER_BYTES)
        u16(offset) = Int(ltoh(reinterpret(UInt16, header[offset+1:offset+2])[1]))
        data_type, matrix, channels = u16(2), u16(16) * u16(18) * u16(20), u16(34)
        skip_bytes(io, ltoh(read(io, UInt64)))
        skip_bytes(io, matrix * channels * IMAGE_ELEMENT_BYTES[data_type])
    elseif id == MRD_WAVEFORM
        header = read_bytes(io, WAVEFORM_HEADER_BYTES)
        samples, channels = (Int(ltoh(reinterpret(UInt16, header[o+1:o+2])[1])) for o in (28, 30))
        skip_bytes(io, 4 * samples * channels)
    else
        error("unknown MRD message id $id")
    end
    return (:other,)
end

"""
    write_acquisition(io, readout, samples; last=false, geometry=(;))

One readout as an MRD acquisition message, `last` sets the flag that ends the measurement regularly. `geometry` are
the slab fields of the header, see `acquisition_geometry`.
"""
function write_acquisition(io::IO, r::Readout, samples::AbstractMatrix{ComplexF32}; last=false, geometry=(;))
    size(samples) == (r.n_samples, r.n_channels) ||
        error("readout $(r.order) has $(size(samples)) samples x channels, its header states $((r.n_samples, r.n_channels))")
    counters = readout_counters(r)
    flags = counters.flags | (last ? UInt64(1) << (LAST_IN_MEASUREMENT - 1) : UInt64(0))
    write(io, htol(MRD_ACQUISITION))
    write_acquisition_header(io, merge(counters, geometry, (; version=ACQUISITION_VERSION, flags, scan_counter=r.order,
        number_of_samples=r.n_samples, available_channels=r.n_channels, active_channels=r.n_channels)))
    write(io, little_endian(convert(Matrix{ComplexF32}, samples)))
end
