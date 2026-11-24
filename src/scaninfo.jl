const GYRO_MAGNETIC_RATIO_OVER_TWO_PI = 42.57747892; # value taken from MATLAB script read_ascconv.m
const GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H = 6.536; # MHz/T, 2H (deuterium)

# gamma/2pi in MHz/T. Used to detect the nucleus from the protocol and to name it
# in the provenance record, so the two can never disagree.
const NUCLEI = (("1H", GYRO_MAGNETIC_RATIO_OVER_TWO_PI),
                ("2H", GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H),
                ("13C", 10.7084),
                ("19F", 40.0776),
                ("23Na", 11.2625),
                ("31P", 17.2515),
                ("17O", 5.7720))

## TWIX info
##############################

# The scans sampled on concentric circles
const CIRCLE_SCANS = (:ONLINE, :PATREFSCAN, :PATREFANDIMASCAN)

struct MeasurementInfo
    scanInfos
end
function Base.getindex(info::MeasurementInfo, key::Symbol)
    if haskey(info.scanInfos, key)
        return info.scanInfos[key]
    elseif haskey(info.scanInfos[:ONLINE].general, key) # check in ONLINE
        return info.scanInfos[:ONLINE].general[key]
    else
        error("Key $key not a Scan Type and not found in general MeasurementInfos")
    end
end
function Base.haskey(info::MeasurementInfo, key::Symbol)
    return haskey(info.scanInfos, key) || haskey(first(info.scanInfos)[2].general, key)
end
Base.setindex!(info::MeasurementInfo, value, key::Symbol) = first(info.scanInfos)[2].general[key] = value

struct ScanInfo
    general
    individual
end
function Base.getindex(info::ScanInfo, key::Symbol) 
    # First look if key is in individual, then in general
    if haskey(info.individual, key)
        return info.individual[key]
    elseif haskey(info.general, key)
        return info.general[key]
    else
        error("Key $key not found in ScanInfo")
    end
end
Base.setindex!(info::ScanInfo, value, key::Symbol) = haskey(info.individual, key) ? (info.individual[key] = value) : (info.general[key] = value)
Base.haskey(info::ScanInfo, key::Symbol) = haskey(info.general, key) || haskey(info.individual, key)
Base.keys(info::ScanInfo) = vcat(keys(info.general), keys(info.individual))

# Auto-detect the nucleus gyromagnetic ratio (gamma/2pi, MHz/T) from the protocol via
# larmor frequency / nominal B0. This is robust to a mislabeled tNucleus (DMI
# protocols can leave it "17O"); it snaps to the nearest known nucleus so 1H
# reproduces the exact historical constant. A protocol without the fields is an error.
function detect_gyromagnetic_ratio(twix)
    known = last.(NUCLEI)
    protocol = twix["MeasYaps"]
    freq_hz = protocol["sTXSPEC"]["asNucleusInfo"][1]["lFrequency"]
    b0 = get(get(protocol, "sProtConsistencyInfo", Dict()), "flNominalB0", 0)
    freq_hz > 0 || error("protocol has no transmitter frequency, nucleus unknown")
    b0 > 0 || error("protocol has no sProtConsistencyInfo.flNominalB0, nucleus unknown")
    _, i = findmin(g -> abs(g - freq_hz / 1e6 / b0), known)
    return known[i]
end

function read_scan_info(filename; old_headers=:auto, gyromagnetic_ratio=nothing, strict=false, _...)
    measurement_info = Dict{Symbol, ScanInfo}()
    checkVD(filename) || error("only implemented for VD files")
        
    twix = read_twix_protocol(filename)
    general_scan_info = create_general_dict_from_twix(twix)
    general_scan_info[:filename] = filename
    # Set the nucleus gyromagnetic ratio BEFORE the radii are computed below
    # (read_radii -> max_r reads it via gyromagnetic_ratio(info)), so they are
    # correct for the nucleus immediately. Auto-detected from the protocol by
    # default (larmor frequency / B0); pass `gyromagnetic_ratio` to override. 1H
    # snaps to the exact historical constant, so existing 1H callers are unchanged.
    general_scan_info[:gyromagnetic_ratio] = isnothing(gyromagnetic_ratio) ? detect_gyromagnetic_ratio(twix) : gyromagnetic_ratio

    headers, general_scan_info[:ended_with_acqend] = read_scan_headers_with_end(filename)

    for type in keys(headers)
        individual_scan_info = create_individual_dict_from_twix(twix, type)
        individual_scan_info[:headers] = headers[type]

        scanInfo = ScanInfo(general_scan_info, individual_scan_info)
        
        # kept on the scan so the provenance record can report it: which fixes
        # ran depends on the data, and they change the reconstruction
        individual_scan_info[:old_headers_applied] =
            type == :NOISADJSCAN ? String[] : fix_old_headers!(headers[type], scanInfo, old_headers)
        if haskey(individual_scan_info, :left_out)
            @warn "$type left out, the reconstruction continues without it: $(individual_scan_info[:left_out])"
            continue
        end

        ## Info obtained after having seen all headers (not possible in ICE)
        if type in CIRCLE_SCANS
            individual_scan_info[:n_fid] > 0 || error("$type: no FID points after the header fixes")
            individual_scan_info[:radii] = read_radii(scanInfo)
        end
        type == :ONLINE && check_stated_kspace_window(scanInfo; strict)
        # after the radii: an incomplete circle still tells its radius
        type == :ONLINE && append!(individual_scan_info[:old_headers_applied],
                                   apply_incomplete_repetition!(scanInfo; strict))
        individual_scan_info[:n_rep] = headers[type][end][:REP]
        individual_scan_info[:max_n_points_on_circle] = get_max_points_on_circle(scanInfo)
        ##

        measurement_info[type] = scanInfo
    end

    general_scan_info[:n_compressed_coils] = compressed_coil_count(general_scan_info[:n_compressed_coils],
                                                                   general_scan_info[:n_channels], keys(measurement_info))
    return MeasurementInfo(measurement_info)
end

"""
    compressed_coil_count(n_requested, n_channels, scans)

The channels to compress to: `n_requested` where it lies strictly between 0 and `n_channels` and `scans` include the
PATREFANDIMASCAN to compress from, as in ICE; all channels otherwise. The PHASCOR navigators are read uncompressed.
"""
function compressed_coil_count(n_requested, n_channels, scans)
    0 < n_requested < n_channels || return n_channels
    :PATREFANDIMASCAN in scans && return n_requested
    @warn "Coil compression to $n_requested channels requested, but the measurement has no PATREFANDIMASCAN: keeping all $n_channels channels"
    return n_channels
end

# `alFree[index]` in julia's 1-based indexing, or nothing when the protocol leaves it
# unset. ASCCONV lists only the entries a protocol sets, and the parser pads the gaps
# with an empty Dict.
function wip_mem_block_free(twix, index)
    alFree = get(get(twix["MeasYaps"], "sWipMemBlock", Dict()), "alFree", [])
    value = get(alFree, index, nothing)
    return value isa Real ? value : nothing
end

# The Density selection of the CRT special card, alFree[4] byte 0: 0 is Hamming
# (density weighted), 1 equidistant. Byte 1 holds the prescan option. The protocol
# text omits zero entries, so an absent alFree[4] is 0.
density_selection(twix) = something(wip_mem_block_free(twix, 5), 0) & 0xff

# The coil combination mode of the CRT special card, alFree[5] as the sequence wrote it: 0 auto, 1 combine,
# 2 no combination, 3 combine with the prescan as reference where no patref is acquired. The protocol text
# omits zero entries, so an absent alFree[5] is 0; `coil_combine_mode` resolves it.
coil_combine_setting(twix) = something(wip_mem_block_free(twix, 6), 0)

# The k-space window a sequence states in alICEProgramPara, counted from 0 as ICE reads it: 1 off, 2 Hamming, 3 Hann.
# Where it is 0 or absent the card's Density selection decides, see `is_density_weighted`: no window when density
# weighted, Hamming when equidistant. ICE reads it by the same rule.
const KSPACE_WINDOW_SLOT = 23
const KSPACE_WINDOW_FIELD = "alICEProgramPara[$KSPACE_WINDOW_SLOT]"
const STATED_KSPACE_WINDOWS = (:none, :hamming, :hann)   # slot values 1, 2, 3

"""
    stated_kspace_window(twix)

The k-space window the protocol states in `alICEProgramPara[KSPACE_WINDOW_SLOT]`: `:none`, `:hamming` or `:hann`,
or `nothing` where it states none. Any other value is an error.
"""
function stated_kspace_window(twix)
    para = get(get(twix, "Meas", Dict()), "alICEProgramPara", [])
    # beyond the array, or omitted from the protocol text (the parser pads with placeholders), the slot is unset
    i = KSPACE_WINDOW_SLOT + 1
    value = i <= length(para) && para[i] isa Real ? para[i] : 0
    value == 0 && return nothing
    value in eachindex(STATED_KSPACE_WINDOWS) ||
        error("$KSPACE_WINDOW_FIELD = $value is not a k-space window (0 not set, 1 off, 2 Hamming, 3 Hann)")
    return STATED_KSPACE_WINDOWS[value]
end

# The stated window of a scan, nothing for one whose info was built without it
protocol_kspace_window(info) = haskey(info, :protocol_kspace_window) ? info[:protocol_kspace_window] : nothing

# MEAS.ucUncombImages, the console's request for uncombined channel images: set in either copy of the protocol
function uncombined_images(twix)
    nonzero(value) = value isa Real ? value != 0 : value isa AbstractVector && any(x -> x isa Real && x != 0, value)
    return any(nonzero(get(twix[section], "ucUncombImages", 0)) for section in ("MeasYaps", "Meas"))
end

function create_general_dict_from_twix(twix)
    return Dict{Symbol, Any}(
        :oversampling_factor => twix["Dicom"]["flReadoutOSFactor"],
        :fov_readout => twix["MeasYaps"]["sSpecPara"]["sVoI"]["dReadoutFOV"],
        :fov_phase => twix["MeasYaps"]["sSpecPara"]["sVoI"]["dPhaseFOV"],
        :fov_slice => twix["MeasYaps"]["sSliceArray"]["asSlice"][1]["dThickness"],
        :n_channels => length(twix["MeasYaps"]["sCoilSelectMeas"]["aRxCoilSelectData"][1]["asList"]),
        :n_phase_encoding => twix["MeasYaps"]["sKSpace"]["lPhaseEncodingLines"],
        :position => pos_as_vector(twix["MeasYaps"]["sSliceArray"]["asSlice"][1], "sPosition"),
        :slice_normal => pos_as_vector(twix["MeasYaps"]["sSliceArray"]["asSlice"][1], "sNormal"),
        :in_plane_rotation => get(twix["MeasYaps"]["sSliceArray"]["asSlice"][1], "dInPlaneRot", 0), # defaults to 0 if dInPlaneRot is not present
        :larmor_frequency => twix["MeasYaps"]["sTXSPEC"]["asNucleusInfo"][1]["lFrequency"],
        :sequence_file_name => twix["MeasYaps"]["tSequenceFileName"],
        :n_averages => get(twix["Meas"], "lAverages", 1),
        :wipMemBlock_alFree_1 => wip_mem_block_free(twix, 1),
        :wipMemBlock_alFree_2 => wip_mem_block_free(twix, 2),
        :wipMemBlock_alFree_59 => wip_mem_block_free(twix, 59),
        :density_selection => density_selection(twix),
        :coil_combine_setting => coil_combine_setting(twix),
        :protocol_kspace_window => stated_kspace_window(twix),
        :uncombined_images => uncombined_images(twix),
        :protocol_n_fid_patref => twix["Meas"]["alICEProgramPara"][8], # a patref is expected when it is not 0
        :vec_size => twix["MeasYaps"]["sSpecPara"]["lVectorSize"],
        :n_compressed_coils => twix["Meas"]["alICEProgramPara"][10],
        # ICE protocol flags — inverted logic mirroring the ICE protocol configuration.
        # Julia is 1-indexed so [13]/[14]/[15] correspond to ICE's [12]/[13]/[14].
        # Used by reconstruct_like_ICE to default kwargs to the protocol's intent.
        :protocol_do_freq_offset_correction => twix["Meas"]["alICEProgramPara"][13] == 0,
        :protocol_do_freq_drift_correction  => twix["Meas"]["alICEProgramPara"][14] == 0,
        :protocol_do_grad_delay_correction  => twix["Meas"]["alICEProgramPara"][15] == 0,
    )
end

# The sequence plays its dwell on the 10 us gradient raster, rounding half up.
round_to_raster(dwell_ns) = round(dwell_ns / 1e4, RoundNearestTiesUp) * 1e4

function create_individual_dict_from_twix(twix, type)
    if type == :PATREFSCAN
        return Dict{Symbol, Any}(
            :n_fid => twix["Meas"]["alICEProgramPara"][8],
            :n_frequency => twix["MeasYaps"]["sKSpace"]["lBaseResolution"],
            :n_part => twix["MeasYaps"]["sKSpace"]["lPartitions"],
            :dwelltime => round_to_raster(twix["MeasYaps"]["sRXSPEC"]["alDwellTime"][1] * twix["Dicom"]["flReadoutOSFactor"]), # in ns
        )
    elseif type == :PATREFANDIMASCAN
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
        [get(entry[type], "dCor", 0), get(entry[type], "dSag", 0), get(entry[type], "dTra", 0)]
    else
        [0, 0, 0]
    end
end

max_n_circles(info) = info[:n_frequency] ÷ 2
# Optional per-scan nucleus override. Defaults to the 1H global so every existing
gyromagnetic_ratio(info) = haskey(info, :gyromagnetic_ratio) ? info[:gyromagnetic_ratio] : GYRO_MAGNETIC_RATIO_OVER_TWO_PI
max_r(info) = max_r(info[:n_frequency], info[:fov_readout], gyromagnetic_ratio(info))
circles_per_part(info) = calculate_n_circles_per_part(info[:n_part], max_n_circles(info))
function read_radii(info, n_circles=max_n_circles(info))
    map(1:n_circles) do i
        h = findfirst(h -> h[:circle] == i, info[:headers])
        isnothing(h) && error("$(first(info[:headers]).type): circle $i is acquired in no partition, " *
                              "and the density compensation needs its radius")
        radius_normalized(info[:headers][h], info)
    end
end
get_max_points_on_circle(info) = maximum([get_n_points_on_circle(h, info[:oversampling_factor]) for h in info[:headers]])

function calculate_n_circles_per_part(n_part, max_n_circles)
    part_max = n_part ÷ 2
    if part_max == 0 # 2D
        return max_n_circles
    end
    n_circles(part) = max(2, Int(ceil(sqrt(max_n_circles^2 - (part * max_n_circles / part_max)^2))))
    return [n_circles(part) for part in -part_max:part_max]
end

function max_r(n_grid, fov_read, gyro=GYRO_MAGNETIC_RATIO_OVER_TWO_PI)
    delta_gm = 1e6 / (fov_read * gyro)
    max_r = delta_gm * n_grid / 2
    return max_r
end

## Header Info
##############################

# Headers for one circle (adcs accumulated)
mutable struct Circle
    headers # [TI][average][adc]
    info
end
Circle(info) = Circle(nothing, info)
Base.haskey(c::Circle, s::Symbol) = haskey(c.info, s)
function Base.getindex(c::Circle, s::Symbol)
    h = first(first(first(c.headers)))
    if haskey(c.info, s) # look in info
        c.info[s]
    elseif s == :first_head
        h
    elseif s == :n_TI
        length(c.headers) # for old dats, not possible in ICE
    elseif s == :part
        part_from_one(h, c)
    elseif s == :n_points_on_circle
        get_n_points_on_circle(h, c.info[:oversampling_factor])
    elseif s == :fid_points_for_TI
        c[:TI]:c[:n_TI]:c[:n_fid]
    elseif s == :n_useful_adc_points
        (c[:n_fid] * c[:n_points_on_circle]) ÷ c[:n_TI]
    elseif s == :dwelltime_new
        get_dwelltime(c)
    else # look in ScanHeaderVD
        h[s]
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

get_n_points_on_circle(c::Circle) = get_n_points_on_circle(c[:first_head], c[:oversampling_factor])
get_n_points_on_circle(h::ScanHeaderVD, oversampling_factor) = round(Int, h.ice_param[6] * oversampling_factor)
part_from_one(h::ScanHeaderVD, info) = h[:SEG] + info[:n_part] ÷ 2 + 1
get_dwelltime(c::Circle) = c[:wipMemBlock_alFree_59] * get_n_points_on_circle(c) / c[:oversampling_factor]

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
`read_scan_info` drops it. `setting` is passed on to `uses_old_headers`.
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
    (isempty(headers) || first(headers).type != :PATREFANDIMASCAN) && return nothing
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
    (isempty(headers) || first(headers).type ∉ (:ONLINE, :PATREFSCAN) || info[:n_fid] > 0) && return nothing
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
    (isempty(headers) || first(headers).type != :ONLINE) && return nothing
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
    (isempty(headers) || first(headers).type != :ONLINE) && return nothing
    isnothing(protocol_kspace_window(info)) || return nothing   # the selection is not read
    selection = info[:density_selection]
    selection in (0, 1) && return nothing
    n_circles = info[:wipMemBlock_alFree_1]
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
