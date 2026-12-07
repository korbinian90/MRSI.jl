"""
    quantification_protocol(filename)

The acquisition parameters absolute quantification needs, from the protocol of the last measurement of a raw file,
as a NamedTuple: `tr_s`, `flip_deg`, `te_s`, `reference_amplitude_v`, `b0_t`, `slab_thickness_mm`,
`voi_thickness_mm`, the acquired `matrix` (read, phase, partitions), the slab's in-plane `fov_mm` (read, phase), and
`slab_position_mm`, `slab_normal` and `voi_position_mm` in patient coordinates (Sag, Cor, Tra). An unset parameter
is an error; vector components the protocol leaves unset are 0.
"""
function quantification_protocol(filename)
    yaps = read_twix_protocol(filename)["MeasYaps"]
    slice = ("sSliceArray", "asSlice", 1)
    voi = ("sSpecPara", "sVoI")
    number(path...) = Float64(protocol_number(yaps, path...))
    kspace(key) = Int(protocol_number(yaps, "sKSpace", key))
    return (;
        tr_s=number("alTR", 1) * 1e-6,
        flip_deg=number("adFlipAngleDegree", 1),
        te_s=number("alTE", 1) * 1e-6,
        reference_amplitude_v=number("sTXSPEC", "asNucleusInfo", 1, "flReferenceAmplitude"),
        b0_t=number("sProtConsistencyInfo", "flNominalB0"),
        slab_thickness_mm=number(slice..., "dThickness"),
        voi_thickness_mm=number(voi..., "dThickness"),
        matrix=(kspace("lBaseResolution"), kspace("lPhaseEncodingLines"), kspace("lPartitions")),
        fov_mm=(number(slice..., "dReadoutFOV"), number(slice..., "dPhaseFOV")),
        slab_position_mm=patient_vector(yaps, slice..., "sPosition"),
        slab_normal=patient_vector(yaps, slice..., "sNormal"),
        voi_position_mm=patient_vector(yaps, voi..., "sPosition"),
    )
end

# The entry at `path` (keys, and 1-based indices into arrays) of a parsed protocol, or nothing
protocol_entry(protocol, path...) = foldl(protocol_child, path; init=protocol)
protocol_child(value::AbstractDict, key::AbstractString) = get(value, key, nothing)
protocol_child(value::AbstractVector, index::Integer) = get(value, index, nothing)
protocol_child(value, key) = nothing

# The parser pads the gaps of an array with an empty Dict, so an unset entry is anything but a number
function protocol_number(protocol, path...)
    value = protocol_entry(protocol, path...)
    value isa Real || error("the protocol has no $(ascconv_name(path))")
    return value
end

ascconv_name(path) = lstrip(join(key isa Integer ? "[$(key - 1)]" : ".$key" for key in path), '.')

# The protocol leaves zero components unset
patient_vector(protocol, path...) =
    ntuple(i -> Float64(something(protocol_entry(protocol, path..., ("dSag", "dCor", "dTra")[i]), 0)), 3)
