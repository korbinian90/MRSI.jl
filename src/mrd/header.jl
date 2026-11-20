# The MRD header XML: the schema parameters as user parameters, inside the smallest header the MRD schema allows

const XML_ESCAPES = ("&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;", "'" => "&apos;")
xml_escape(s) = replace(s, XML_ESCAPES...)
const XML_ENTITIES = Dict(entity[2:end-1] => character for (character, entity) in XML_ESCAPES)
function xml_unescape(s)
    return replace(s, r"&(?:#x[0-9a-fA-F]+|#[0-9]+|amp|lt|gt|quot|apos);" => function (reference)
        name = reference[2:end-1]
        startswith(name, "#x") && return string(Char(parse(UInt32, name[3:end]; base=16)))
        startswith(name, "#") && return string(Char(parse(UInt32, name[2:end])))
        return XML_ENTITIES[name]
    end)
end

encode(::Type{Int}, value) = [("Long", "", string(Int(value)))]
encode(::Type{Bool}, value) = [("Long", "", string(Int(value)))]
encode(::Type{Symbol}, window) = [("Long", "", string(findfirst(==(window), STATED_KSPACE_WINDOWS)))]
encode(::Type{Float64}, value) = [("Double", "", repr(Float64(value)))]
encode(::Type{Vector{Float64}}, value) = [("Double", "_$i", repr(Float64(x))) for (i, x) in enumerate(value)]
encode(::Type{String}, value) = [("String", "", xml_escape(value))]
function encode(::Type{Dict{Symbol,Vector{String}}}, corrections)
    lines = ["$name: $line" for (type, name) in SCAN_NAMES for line in get(corrections, type, String[])]
    return isempty(lines) ? [] : [("String", "", xml_escape(join(lines, '\n')))]
end

decode(::Type{Int}, get_value) = parse(Int, strip(get_value("")))
decode(::Type{Bool}, get_value) = parse(Int, strip(get_value(""))) != 0
function decode(::Type{Symbol}, get_value)
    code = parse(Int, strip(get_value("")))
    code in eachindex(STATED_KSPACE_WINDOWS) || error("k-space window $code is none of 1 none, 2 Hamming, 3 Hann")
    return STATED_KSPACE_WINDOWS[code]
end
decode(::Type{Float64}, get_value) = parse(Float64, strip(get_value("")))
decode(::Type{Vector{Float64}}, get_value) = [parse(Float64, strip(get_value("_$i"))) for i in 1:3]
decode(::Type{String}, get_value) = String(get_value(""))
function decode(::Type{Dict{Symbol,Vector{String}}}, get_value)
    corrections = Dict{Symbol,Vector{String}}()
    types = Dict(name => type for (type, name) in SCAN_NAMES)
    for line in split(get_value(""), '\n')
        name, description = split(line, ": "; limit=2)
        push!(get!(corrections, types[name], String[]), description)
    end
    return corrections
end

"""
    header_xml(parameters)

The MRD header XML of the measurement parameters, see `SCHEMA_PARAMETERS`.
"""
function header_xml(parameters)
    entries = Dict("Long" => String[], "Double" => String[], "String" => String[])
    for p in SCHEMA_PARAMETERS
        value = p.key === :schema_version ? SCHEMA_VERSION : get(parameters, p.key, nothing)
        if isnothing(value)
            p.required && error("the measurement parameter $(p.key) ($(p.name)) is required")
            continue
        end
        for (kind, suffix, text) in encode(p.type, value)
            push!(entries[kind], "    <userParameter$kind><name>$(p.name)$suffix</name><value>$text</value></userParameter$kind>")
        end
    end
    grid, partitions = parameters[:n_frequency], parameters[:n_part]
    space = "<matrixSize><x>$grid</x><y>$grid</y><z>$partitions</z></matrixSize><fieldOfView_mm>" *
            "<x>$(parameters[:fov_readout])</x><y>$(parameters[:fov_phase])</y><z>$(parameters[:fov_slice])</z></fieldOfView_mm>"
    proton_frequency = round(Int, parameters[:nominal_b0] * GYRO_MAGNETIC_RATIO_OVER_TWO_PI * 1e6)
    return join([
        """<?xml version="1.0" encoding="UTF-8"?>""",
        """<ismrmrdHeader xmlns="http://www.ismrm.org/ISMRMRD">""",
        "  <experimentalConditions><H1resonanceFrequency_Hz>$proton_frequency</H1resonanceFrequency_Hz></experimentalConditions>",
        "  <encoding>",
        "    <encodedSpace>$space</encodedSpace>",
        "    <reconSpace>$space</reconSpace>",
        "    <encodingLimits/>",
        "    <trajectory>other</trajectory>",
        "  </encoding>",
        "  <userParameters>",
        entries["Long"]..., entries["Double"]..., entries["String"]...,
        "  </userParameters>",
        "</ismrmrdHeader>",
    ], '\n')
end

"""
    header_parameters(xml)

The measurement parameters in the user parameters of an MRD header XML; an absent optional parameter is `nothing`.
"""
function header_parameters(xml)
    values = Dict{String,String}()
    # elements with or without a namespace prefix, an empty value also as `<value/>`
    for m in eachmatch(r"<(?:\w+:)?userParameter(Long|Double|String)>(.*?)</(?:\w+:)?userParameter\1>"s, xml)
        name = match(r"<(?:\w+:)?name>(.*?)</(?:\w+:)?name>"s, m[2])
        value = match(r"<(?:\w+:)?value>(.*?)</(?:\w+:)?value>|<(?:\w+:)?value\s*/>"s, m[2])
        (isnothing(name) || isnothing(value)) && error("a user parameter without name or value: $(m.match)")
        values[strip(xml_unescape(name[1]))] = xml_unescape(something(value[1], ""))
    end
    version = get(values, "mrsi_schema_version", nothing)
    isnothing(version) && error("the MRD header has no mrsi_schema_version, it does not follow the acquisition schema")
    parse(Int, strip(version)) == SCHEMA_VERSION ||
        error("the MRD header follows acquisition schema version $version, this reader knows version $SCHEMA_VERSION")

    parameters = Dict{Symbol,Any}()
    for p in SCHEMA_PARAMETERS
        p.key === :schema_version && continue
        present = haskey(values, p.name) || haskey(values, "$(p.name)_1")
        if !present
            p.required && error("the MRD header lacks the required parameter $(p.name)")
            parameters[p.key] = nothing
            continue
        end
        get_value(suffix) = haskey(values, p.name * suffix) ? values[p.name * suffix] :
                            error("the MRD header lacks $(p.name)$suffix")
        parameters[p.key] = decode(p.type, get_value)
    end
    return parameters
end
