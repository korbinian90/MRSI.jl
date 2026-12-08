# Raw file adapter: the protocol and the scan headers of a raw file as the neutral parameters and readouts
# `measurement_info` takes, after the corrections older sequence builds need.

# Dwells in ns the sequence fixes and no header carries
const FREQDRIFT_DWELLTIME_NS = 90_000
const NOISE_DWELLTIME_NS = 10_000

"""
    read_scan_info(filename; old_headers=:auto, gyromagnetic_ratio=nothing, strict=false)

The `MeasurementInfo` of a raw file. `old_headers` is passed on to `uses_old_headers`, the other keywords to
`measurement_info`.
"""
function read_scan_info(filename; old_headers=:auto, kw...)
    parameters, readouts = read_measurement(filename; old_headers)
    return measurement_info(parameters, readouts; filename, kw...)
end

"""
    parameters, readouts = read_measurement(filename; old_headers=:auto)

The neutral parameters and the readouts of a raw file, after the corrections of `fix_old_headers!`.
"""
function read_measurement(filename; old_headers=:auto)
    checkVD(filename) || error("only implemented for VD files")
    twix = read_twix_protocol(filename)
    general = create_general_dict_from_twix(twix)
    headers, general[:ended_regularly] = read_scan_headers_with_end(filename)

    scans = Dict(type => ScanInfo(general, create_individual_dict_from_twix(twix, type)) for type in CIRCLE_SCANS)
    corrections = Dict{Symbol,Vector{String}}()
    kept = ScanHeaderVD[]
    for (type, heads) in headers
        scan = get!(() -> ScanInfo(general, create_individual_dict_from_twix(twix, type)), scans, type)
        scan.individual[:headers] = heads
        corrections[type] = type == :noise ? String[] : fix_old_headers!(heads, scan, old_headers)
        if haskey(scan.individual, :left_out)
            @warn "$type left out, the reconstruction continues without it: $(scan.individual[:left_out])"
            continue
        end
        type in SCAN_TYPES && append!(kept, heads)
    end

    sort!(kept; by=h -> first(h.data_position))
    readouts = [to_readout(h, order, general[:n_channels]) for (order, h) in enumerate(kept)]
    return neutral_parameters(general, scans, corrections), readouts
end

"""
    convert_to_mrd(filename, mrd_filename; old_headers=:auto)

Write a raw file as an MRD stream file of the acquisition schema: its parameters and every readout after the
corrections of `fix_old_headers!`. Returns `mrd_filename`.
"""
function convert_to_mrd(filename, mrd_filename; old_headers=:auto)
    parameters, readouts = read_measurement(filename; old_headers)
    open(filename) do source
        open(io -> write_mrd(io, parameters, readouts, source), mrd_filename, "w")
    end
    return mrd_filename
end

# Protocol values only the corrections read
const RAW_ONLY_KEYS = (:wipMemBlock_alFree_2, :wipMemBlock_alFree_59)

function neutral_parameters(general, scans, corrections)
    parameters = Dict{Symbol,Any}(k => v for (k, v) in general if k ∉ RAW_ONLY_KEYS)
    # the reference scan shares the grid of the imaging scan, which writes last
    for type in reverse(CIRCLE_SCANS)
        individual = scans[type].individual
        for (key, parameter) in SCAN_PARAMETERS[type]
            parameters[parameter] = key == :dwelltime ? Float64(individual[key]) : individual[key]
        end
    end
    parameters[:corrections] = corrections
    return parameters
end

# The samples of a readout in a raw file: the position of its first channel header
struct RawData
    position::Int
end
read_samples(io, d::RawData, r::Readout) = read_adc(io, (d.position, r.n_samples + 4), r.n_channels)
# the filename methods of the entry points are this package's
replay_input(::RawData, file::AbstractString) = (packages=("MRSI", "MRSITwix"), input="raw\"$file\"")

function read_adc(io::IO, (start, adc_length), channels)
    adc = zeros(ComplexF32, adc_length, channels)
    seek(io, start)
    read!(io, adc)
    return @view adc[5:adc_length, :]
end

to_readout(h::ScanHeaderVD, order, n_channels) =
    Readout(; type=h.type, order, circle=h[:circle], partition=h[:SEG], average=h[:ave], repetition=h[:REP],
            adc=h[:adc], TI=h[:TI], n_samples=h[:n_adc_points], n_channels, n_TI=h.ice_param[9],
            points_per_revolution=h.ice_param[6], kstart=Tuple(h.ice_param[1:4]), kz=Tuple(h.ice_param[10:12]),
            data=RawData(first(h.data_position)))

# `alFree[index]` in julia's 1-based indexing, or nothing when the protocol leaves it
# unset. ASCCONV lists only the entries a protocol sets, and the parser pads the gaps
# with an empty Dict.
function wip_mem_block_free(twix, index)
    alFree = get(get(twix["MeasYaps"], "sWipMemBlock", Dict()), "alFree", [])
    value = get(alFree, index, nothing)
    return value isa Real ? value : nothing
end

# Settings a sequence states in alICEProgramPara, counted from 0 as the online reconstruction reads them. 0 or absent
# is not set, and the CRT special card decides as before. [25] is left out: other software writes it.
const SAMPLING_SLOT = 26        # k-space sampling: 1 density weighted, 2 equidistant
const CIRCLES_SLOT = 27         # the circle count
const COIL_COMBINE_SLOT = 28    # the coil combination mode + 1, see `coil_combine_setting`
slot_field(slot) = "alICEProgramPara[$slot]"

# alICEProgramPara[slot] counted from 0, or 0 where the protocol leaves it unset: beyond the array, or omitted from
# the protocol text (the parser pads with placeholders)
function protocol_slot(twix, slot)
    para = get(get(twix, "Meas", Dict()), "alICEProgramPara", [])
    i = slot + 1
    return i <= length(para) && para[i] isa Real ? para[i] : 0
end

"""
    protocol_n_circles(twix)

The circle count `alICEProgramPara[CIRCLES_SLOT]` states, else the card's alFree[0], `nothing` where neither is set.
"""
function protocol_n_circles(twix)
    stated = protocol_slot(twix, CIRCLES_SLOT)
    stated == 0 && return wip_mem_block_free(twix, 1)
    stated > 0 || error("$(slot_field(CIRCLES_SLOT)) = $stated is no circle count")
    return stated
end

"""
    density_selection(twix)

The k-space sampling, 0 density weighted, 1 equidistant, as `alICEProgramPara[SAMPLING_SLOT]` states it (1 density
weighted, 2 equidistant), else the Density selection of the CRT special card, alFree[4] byte 0 (byte 1 holds the
prescan option; the protocol text omits zero entries, so an absent alFree[4] is 0). A stated sampling has to agree
with the circle count: half the grid when equidistant, any other count when density weighted.
"""
function density_selection(twix)
    stated = protocol_slot(twix, SAMPLING_SLOT)
    stated == 0 && return something(wip_mem_block_free(twix, 5), 0) & 0xff
    field = slot_field(SAMPLING_SLOT)
    stated in (1, 2) || error("$field = $stated is no k-space sampling (0 not set, 1 density weighted, 2 equidistant)")
    weighted = stated == 1
    n_circles, grid = protocol_n_circles(twix), twix["MeasYaps"]["sKSpace"]["lBaseResolution"]
    weighted == (something(n_circles, 0) != grid ÷ 2) && return weighted ? 0 : 1
    count = isnothing(n_circles) ? "no circle count is set" :
            "the circle count $n_circles is $(weighted ? "" : "not ")half the grid of $grid"
    error("$field = $stated states $(weighted ? "density-weighted" : "equidistant") sampling, but $count")
end

"""
    coil_combine_setting(twix)

The coil combination mode: 0 auto, 1 combine, 2 no combination, 3 combine with the prescan as reference where no
patref is acquired. `alICEProgramPara[COIL_COMBINE_SLOT]` states it as that mode + 1. Where the slot is not set, the
CRT special card's alFree[5] as the sequence wrote it; the protocol text omits zero entries, so an absent alFree[5]
is 0. 1H scans acquired with DMI sequences wrote other values there and mean no combination, 2.
"""
function coil_combine_setting(twix)
    stated = protocol_slot(twix, COIL_COMBINE_SLOT)
    if stated != 0
        stated in 1:4 || error("$(slot_field(COIL_COMBINE_SLOT)) = $stated is no coil combination mode (0 not set, " *
                               "1 auto, 2 combine, 3 no combination, 4 prescan reference without patref)")
        return stated - 1
    end
    setting = something(wip_mem_block_free(twix, 6), 0)
    setting in 0:2 && return setting
    name = last(split(string(get(twix["MeasYaps"], "tSequenceFileName", "")), ('\\', '/')))
    dmi_family = startswith(name, "fn_") && occursin("DMI", name) || startswith(name, "fn_bs_dw_crt_")
    return dmi_family ? 2 : setting
end

# The k-space window a sequence states in alICEProgramPara, counted from 0 as the online reconstruction reads it: 1 off, 2 Hamming, 3 Hann.
# Where it is 0 or absent the k-space sampling decides (`density_selection`, see `is_density_weighted`): no window when
# density weighted, Hamming when equidistant. The online reconstruction reads it by the same rule.
const KSPACE_WINDOW_SLOT = 23
const KSPACE_WINDOW_FIELD = slot_field(KSPACE_WINDOW_SLOT)

"""
    stated_kspace_window(twix)

The k-space window the protocol states in `alICEProgramPara[KSPACE_WINDOW_SLOT]`: `:none`, `:hamming` or `:hann`,
or `nothing` where it states none. Any other value is an error.
"""
function stated_kspace_window(twix)
    value = protocol_slot(twix, KSPACE_WINDOW_SLOT)
    value == 0 && return nothing
    value in eachindex(STATED_KSPACE_WINDOWS) ||
        error("$KSPACE_WINDOW_FIELD = $value is not a k-space window (0 not set, 1 off, 2 Hamming, 3 Hann)")
    return STATED_KSPACE_WINDOWS[value]
end

# MEAS.ucUncombImages, the console's request for uncombined channel images: set in either copy of the protocol
function uncombined_images(twix)
    nonzero(value) = value isa Real ? value != 0 : value isa AbstractVector && any(x -> x isa Real && x != 0, value)
    return any(nonzero(get(twix[section], "ucUncombImages", 0)) for section in ("MeasYaps", "Meas"))
end

function create_general_dict_from_twix(twix)
    return Dict{Symbol, Any}(
        :oversampling_factor => Float64(twix["Dicom"]["flReadoutOSFactor"]),
        :fov_readout => Float64(twix["MeasYaps"]["sSpecPara"]["sVoI"]["dReadoutFOV"]),
        :fov_phase => Float64(twix["MeasYaps"]["sSpecPara"]["sVoI"]["dPhaseFOV"]),
        :fov_slice => Float64(twix["MeasYaps"]["sSliceArray"]["asSlice"][1]["dThickness"]),
        :n_channels => length(twix["MeasYaps"]["sCoilSelectMeas"]["aRxCoilSelectData"][1]["asList"]),
        :n_phase_encoding => twix["MeasYaps"]["sKSpace"]["lPhaseEncodingLines"],
        :position => pos_as_vector(twix["MeasYaps"]["sSliceArray"]["asSlice"][1], "sPosition"),
        :slice_normal => pos_as_vector(twix["MeasYaps"]["sSliceArray"]["asSlice"][1], "sNormal"),
        :in_plane_rotation => Float64(get(twix["MeasYaps"]["sSliceArray"]["asSlice"][1], "dInPlaneRot", 0)), # defaults to 0 if dInPlaneRot is not present
        :larmor_frequency => twix["MeasYaps"]["sTXSPEC"]["asNucleusInfo"][1]["lFrequency"],
        :nominal_b0 => Float64(get(get(twix["MeasYaps"], "sProtConsistencyInfo", Dict()), "flNominalB0", 0)),
        :sequence_file_name => twix["MeasYaps"]["tSequenceFileName"],
        :n_averages => get(twix["Meas"], "lAverages", 1),
        :protocol_n_circles => protocol_n_circles(twix),
        :wipMemBlock_alFree_2 => wip_mem_block_free(twix, 2),
        :wipMemBlock_alFree_59 => wip_mem_block_free(twix, 59),
        :density_selection => density_selection(twix),
        :coil_combine_setting => coil_combine_setting(twix),
        :protocol_kspace_window => stated_kspace_window(twix),
        :uncombined_images => uncombined_images(twix),
        :vec_size => twix["MeasYaps"]["sSpecPara"]["lVectorSize"],
        :n_compressed_coils => twix["Meas"]["alICEProgramPara"][10],
        # The protocol switches are inverted (set = off); counted from 0 they are [12], [13], [14]
        :protocol_do_freq_offset_correction => twix["Meas"]["alICEProgramPara"][13] == 0,
        :protocol_do_freq_drift_correction  => twix["Meas"]["alICEProgramPara"][14] == 0,
        :protocol_do_grad_delay_correction  => twix["Meas"]["alICEProgramPara"][15] == 0,
        :freqdrift_dwelltime => FREQDRIFT_DWELLTIME_NS,
        :noise_dwelltime => NOISE_DWELLTIME_NS,
    )
end

# The sequence plays its dwell on the 10 us gradient raster, rounding half up.
round_to_raster(dwell_ns) = round(dwell_ns / 1e4, RoundNearestTiesUp) * 1e4

function create_individual_dict_from_twix(twix, type)
    if type == :reference
        return Dict{Symbol, Any}(
            :n_fid => twix["Meas"]["alICEProgramPara"][8], # a patref is expected when it is not 0
            :n_frequency => twix["MeasYaps"]["sKSpace"]["lBaseResolution"],
            :n_part => twix["MeasYaps"]["sKSpace"]["lPartitions"],
            :dwelltime => round_to_raster(twix["MeasYaps"]["sRXSPEC"]["alDwellTime"][1] * twix["Dicom"]["flReadoutOSFactor"]), # in ns
        )
    elseif type == :prescan
        # all 0 in builds that predate them, see fix_unset_prescan!
        return Dict{Symbol, Any}(
            :n_fid => twix["Meas"]["alICEProgramPara"][19],
            :n_frequency => twix["Meas"]["alICEProgramPara"][20],
            :n_part => twix["Meas"]["alICEProgramPara"][21],
            :dwelltime => twix["Meas"]["alICEProgramPara"][18] * 1e3, # in ns
        )
    else
        return Dict{Symbol, Any}(
            :n_fid => twix["Meas"]["alICEProgramPara"][7],
            :n_frequency => twix["MeasYaps"]["sKSpace"]["lBaseResolution"],
            :n_part => twix["MeasYaps"]["sKSpace"]["lPartitions"],
            :dwelltime => round_to_raster(twix["MeasYaps"]["sRXSPEC"]["alDwellTime"][1] * twix["Dicom"]["flReadoutOSFactor"]), # in ns
        )
    end
end

function pos_as_vector(entry, type)
    if haskey(entry, type)
        Float64[get(entry[type], "dCor", 0), get(entry[type], "dSag", 0), get(entry[type], "dTra", 0)]
    else
        [0.0, 0.0, 0.0]
    end
end

function Base.getindex(h::ScanHeaderVD, s::Symbol)
    if s == :n_adc_points
        h.dims[COL]
    elseif s == :n_TI
        h.ice_param[9]
    elseif s == :TI
        h.dims[IDB]
    elseif s == :adc
        h.dims[IDA]
    elseif s == :circle
        h.dims[LIN]
    elseif s == :SEG
        h.dims[SEG] - 1 # -n/2 : n/2
    elseif s == :REP
        h.dims[REP]
    elseif s == :ave
        h.dims[SET]
    end
end

get_n_points_on_circle(h::ScanHeaderVD, oversampling_factor) = round(Int, h.ice_param[6] * oversampling_factor)

"""
    uses_old_headers(setting, headers, info)

Whether `headers` use the old layout, where LIN holds a circle counter running
across the whole slab and SEG is unused, rather than the per-partition circle
index the newer sequences write.

`setting` is `true` or `false` to force the answer, or `:auto` (the default) to
decide from the data, on every part of that definition: more than one partition,
LIN running past `max_n_circles` towards `sum(circles_per_part)`, *and* SEG
carrying a single value throughout. Scans that break the nominal circle count
without changing the layout are excluded by the rest: a density-weighted
acquisition and a 3D PATREFANDIMASCAN still write SEG, and a 2D one has no slab
for a slab-wide counter to run across.

Needed for sequences such as `lh_csi_fid_crt_release2`, which write the old
layout; without the fix every header resolves to the centre partition and the
circle index runs past the end of the circle vector.
"""
function uses_old_headers(setting, headers, info)
    setting === :auto || return setting
    isempty(headers) && return false
    # Every part of the definition has to hold, because the circle counter alone
    # misfires wherever max_n_circles is not the right bound for that scan: a
    # density-weighted acquisition samples more radii than the nominal count, and a
    # PATREFANDIMASCAN carries its own, smaller geometry.
    #
    # There is no slab-wide counter to unpick without a slab, and a 2D scan makes
    # the SEG test vacuous, so single-partition data is never the old layout.
    info[:n_part] > 1 || return false
    maximum(h -> h.dims[LIN], headers) > max_n_circles(info) || return false
    seg = first(headers).dims[SEG]
    return all(h -> h.dims[SEG] == seg, headers)   # the old layout leaves SEG unused
end

"""
    fix_old_headers!(headers, info, setting=:auto)

Correct in place what older sequence builds write wrongly into the headers of one
scan, and return a description of each correction applied.

Each correction runs only where the header values identify its defect, and raises
an error where they are inconsistent in a way it cannot resolve. A scan the
reconstruction can do without is instead marked `:left_out` with the reason, and
`read_measurement` drops it. `setting` is passed on to `uses_old_headers`.
"""
function fix_old_headers!(headers, info, setting=:auto)
    # in this order: later corrections read what earlier ones fixed
    fixes = [fix_points_on_circle_in_idc!(headers, info),
             fix_slab_wide_circle_counter!(headers, info, setting),
             fix_comm1818_points_on_circle!(headers, info),
             fix_unset_prescan!(headers, info),
             fix_unset_n_fid!(headers, info),
             fix_protocol_dwelltime!(headers, info),
             fix_density_selection!(headers, info)]
    return String[f for f in fixes if !isnothing(f)]
end

# The points per circle belong in ice_param[6]. Some builds write them only into Idc,
# DMI builds into both, and lh_csi_fid_crt_release2 writes the partition, from
# -n_part/2 to n_part/2, into ice_param[6] instead.
function fix_points_on_circle_in_idc!(headers, info)
    (isempty(headers) || first(headers).type ∉ CIRCLE_SCANS) && return nothing
    idc(h) = h.dims[IDC] - 1
    half = info[:n_part] ÷ 2
    holds_partition = half > 0 && extrema(h -> h.ice_param[6], headers) == (-half, half)
    for h in headers
        points = holds_partition ? 0 : h.ice_param[6]
        points == 0 && idc(h) == 0 &&
            error("$(h.type): no points per circle in the headers, ice_param[6] and Idc are both 0")
        points > 0 && idc(h) > 0 && points != idc(h) &&
            error("$(h.type): the points per circle in ice_param[6] ($points) and Idc ($(idc(h))) differ")
    end
    unset = holds_partition ? headers : filter(h -> h.ice_param[6] == 0, headers)
    isempty(unset) && return nothing
    for h in unset
        h.ice_param[6] = idc(h)
    end
    return "points per circle from Idc, ice_param[6] " * (holds_partition ? "holds the partition" : "unset")
end

# The FID dwell the ADCs sample, in ns: the ADC dwell alFree[58] (per sample, without
# oversampling) times the points per circle over the temporal interleaves of the first
# circle. Nothing where the headers lack either value.
function adc_dwelltime(headers, info)
    adc_dwell = info[:wipMemBlock_alFree_59]
    heads = filter(h -> h[:circle] == 1, headers)
    (isnothing(adc_dwell) || isempty(heads) || heads[1].ice_param[6] <= 0) && return nothing
    return adc_dwell * heads[1].ice_param[6] // maximum(h -> h[:TI], heads)
end

# csi_fidesi_crt_comm1818 counts the points per circle for an ADC dwell of its own
# while the ADCs sample at alFree[58]. Builds that use alFree[58] for something else
# look the same in the headers, so only the build name identifies this one.
function fix_comm1818_points_on_circle!(headers, info)
    endswith(info[:sequence_file_name], "csi_fidesi_crt_comm1818") || return nothing
    info[:dwelltime] > 0 || return nothing
    adc = adc_dwelltime(headers, info)
    (isnothing(adc) || adc == info[:dwelltime]) && return nothing
    scale = Int(info[:dwelltime]) // adc
    points = [h.ice_param[6] * scale for h in headers]
    all(p -> denominator(p) == 1, points) ||
        error("csi_fidesi_crt_comm1818: the points per circle $(unique(h.ice_param[6] for h in headers)) do not scale by " *
              "$scale to the ADC dwell alFree[58] = $(info[:wipMemBlock_alFree_59]) ns")
    for (h, p) in zip(headers, points)
        h.ice_param[6] = p
    end
    return "points per circle scaled by $(numerator(scale))/$(denominator(scale)) to the ADC dwell alFree[58] = " *
           "$(info[:wipMemBlock_alFree_59]) ns (csi_fidesi_crt_comm1818)"
end

# The revolution time in ns of the coil-compression prescan, by the points on its first
# circle. 1430 us is what later builds write for the 110-point table; 1080 us was
# measured from the phase each revolution adds off resonance.
const PRESCAN_REVOLUTION_NS = Dict(110 => 1_430_000, 90 => 1_080_000)

# Builds before alICEProgramPara[18..21] leave the coil-compression prescan unset. The
# MDH gives its grid and FID length, the points per circle its ADC table and so the
# dwell. Where the headers do not fit that, the prescan is left out.
function fix_unset_prescan!(headers, info)
    (isempty(headers) || first(headers).type != :prescan) && return nothing
    function leave_out(reason)
        info.individual[:left_out] = reason
        return "prescan left out: $reason"
    end
    unset = iszero.((info[:dwelltime], info[:n_fid], info[:n_frequency], info[:n_part]))
    any(unset) || return nothing
    all(unset) || return leave_out("alICEProgramPara[18..21] are only partly set")

    seg_min, seg_max = extrema(h -> h[:SEG], headers)
    n_part, n_circles = seg_max - seg_min + 1, maximum(h -> h[:circle], headers)
    counts = [length(unique(h[:circle] for h in headers if h[:SEG] == s)) for s in seg_min:seg_max]
    seg_min == -seg_max && counts == vcat(calculate_n_circles_per_part(n_part, n_circles)) ||
        return leave_out("the circles per partition are not the concentric ring layout")

    first_points = first(h for h in headers if h[:circle] == 1).ice_param[6]
    revolution = get(PRESCAN_REVOLUTION_NS, first_points, nothing)
    isnothing(revolution) && return leave_out("no known dwell for $first_points points on the first circle")
    all(h -> revolution % h.ice_param[6] == 0, headers) ||
        return leave_out("the points per circle do not fit the $first_points-point ADC table")

    info[:n_frequency], info[:n_part], info[:dwelltime] = 2n_circles, n_part, revolution
    n_fid = calculate_n_fid(info; divisible_by=1)
    n_fid > 0 || return leave_out("the first circle holds less than one revolution")
    info[:n_fid] = n_fid
    return "prescan unset in the protocol: $(2n_circles) x $(2n_circles) x $n_part and $n_fid FID points from the headers, " *
           "dwell $(revolution ÷ 1000) us for the $first_points-point ADC table"
end

# Builds that write the points per circle only into Idc, and early DMI builds,
# leave alICEProgramPara empty. The ADCs of the first circle then say how long the FID is.
function fix_unset_n_fid!(headers, info)
    # the prescan has fix_unset_prescan!
    (isempty(headers) || first(headers).type ∉ (:mrsi, :reference) || info[:n_fid] > 0) && return nothing
    n_fid = calculate_n_fid(info)
    n_fid > 0 || error("n_fid is unset in the protocol, and the first circle does not hold a single FID point")
    info[:n_fid] = n_fid
    return "n_fid unset in the protocol, $n_fid from the acquired samples"
end

# The protocol dwell is not always what the ADCs sampled: fn_bs_dw_crt_250521_3T
# states 3.28 ms and samples 4 ms. Where the two disagree, the acquisition time
# alFree[1] (ms) of the imaging scan decides. Builds that use alFree[58] for
# something else match the protocol there.
function fix_protocol_dwelltime!(headers, info)
    (isempty(headers) || first(headers).type != :mrsi) && return nothing
    adc = adc_dwelltime(headers, info)
    isnothing(adc) && return nothing
    adc = round_to_raster(adc)
    protocol = info[:dwelltime]
    adc == protocol && return nothing

    acquisition_ms, n_fid = info[:wipMemBlock_alFree_2], info[:n_fid]
    fits(dwell) = !isnothing(acquisition_ms) && abs(n_fid * dwell / 1e6 - acquisition_ms) < 1
    fits(protocol) && !fits(adc) && return nothing
    if fits(adc) && !fits(protocol)
        info[:dwelltime] = adc
        return "FID dwell $(adc / 1e3) us from the ADC dwell alFree[58], not the protocol $(protocol / 1e3) us"
    end
    error("The FID dwell cannot be established from the headers: the protocol gives $(protocol / 1e3) us, " *
          "the ADC dwell alFree[58] x points per circle $(adc / 1e3) us, and the acquisition time " *
          "alFree[1] = $(something(acquisition_ms, "unset")) ms fits $(fits(adc) ? "both" : "neither") for $n_fid FID points")
end

# Older builds use alFree[4] byte 0 for something else. There the circle count decides:
# an equidistant protocol sets alFree[0] to half the grid.
function fix_density_selection!(headers, info)
    (isempty(headers) || first(headers).type != :mrsi) && return nothing
    isnothing(protocol_kspace_window(info)) || return nothing   # the selection is not read
    selection = info[:density_selection]
    selection in (0, 1) && return nothing
    n_circles = info[:protocol_n_circles]
    something(n_circles, 0) > 0 ||
        error("alFree[4] byte 0 = $selection is no density selection, and the circle count alFree[0] is unset")
    weighted = n_circles != info[:n_frequency] ÷ 2
    info[:density_selection] = weighted ? 0 : 1
    return "alFree[4] byte 0 = $selection is no density selection: $(weighted ? "density weighted" : "equidistant") " *
           "from the circle count alFree[0] = $n_circles"
end

function fix_slab_wide_circle_counter!(headers, info, setting)
    uses_old_headers(setting, headers, info) || return nothing
    circle_order = vcat((1:c for c in circles_per_part(info))...)
    part_order = vcat((repeat([i], n) for (i, n) in enumerate(circles_per_part(info)))...)

    for h in headers
        oldlin = h.dims[LIN]
        h.dims[LIN] = circle_order[oldlin]
        h.dims[SEG] = part_order[oldlin] - info[:n_part] ÷ 2
    end
    info[:n_fid] = calculate_n_fid(info)
    return "old layout: slab-wide circle counter remapped onto (partition, circle), n_fid from the acquired samples"
end

# The FID points the first circle holds, rounded down to a multiple of `divisible_by`
function calculate_n_fid(info; divisible_by=6)
    heads = filter(h -> h[:circle] == 1, info[:headers])
    h1 = heads[1]

    n_adcs = maximum(h[:adc] for h in heads)
    n_TI = maximum(h[:TI] for h in heads)
    n_points_on_circle = get_n_points_on_circle(h1, info[:oversampling_factor])

    n_fid = floor(Int, h1[:n_adc_points] * n_adcs / n_points_on_circle * n_TI)
    return n_fid - n_fid % divisible_by
end
