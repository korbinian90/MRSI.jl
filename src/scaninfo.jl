const GYRO_MAGNETIC_RATIO_OVER_TWO_PI = 42.57747892; # value taken from MATLAB script read_ascconv.m
const GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H = 6.536; # MHz/T, 2H (deuterium)

# gamma/2pi in MHz/T. Used to detect the nucleus from the protocol and to name it
# in the provenance record, so the two can never disagree.
const NUCLEI = (("1H", GYRO_MAGNETIC_RATIO_OVER_TWO_PI),
                ("2H", GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H),
                ("13C", 10.7084),
                ("19F", 40.0776),
                ("23Na", 11.2625),
                ("31P", 17.235),
                ("17O", 5.7720))

## Measurement info
##############################

# The scans sampled on concentric circles
const CIRCLE_SCANS = (:mrsi, :reference, :prescan)

struct MeasurementInfo
    scanInfos
    MeasurementInfo(scanInfos) = new(renamed_scan_types(scanInfos))
end
function Base.getindex(info::MeasurementInfo, key::Symbol)
    if haskey(info.scanInfos, key)
        return info.scanInfos[key]
    elseif haskey(info.scanInfos[:mrsi].general, key) # check in the MRSI scan
        return info.scanInfos[:mrsi].general[key]
    end
    scan = renamed_scan_type(key)
    isnothing(scan) && error("Key $key not a Scan Type and not found in general MeasurementInfos")
    return info[scan]
end
function Base.haskey(info::MeasurementInfo, key::Symbol)
    haskey(info.scanInfos, key) && return true
    haskey(first(info.scanInfos)[2].general, key) && return true
    scan = renamed_scan_type(key)
    return !isnothing(scan) && haskey(info.scanInfos, scan)
end
Base.setindex!(info::MeasurementInfo, value, key::Symbol) = first(info.scanInfos)[2].general[key] = value

struct ScanInfo
    general
    individual
    # outside the dictionaries, which another thread may read meanwhile
    layout_reported::Threads.Atomic{Bool}
end
ScanInfo(general, individual) = ScanInfo(general, individual, Threads.Atomic{Bool}(false))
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

# The nucleus gyromagnetic ratio (gamma/2pi, MHz/T) from the Larmor frequency in Hz and the nominal field in T,
# snapped to the nearest known nucleus so 1H reproduces the exact historical constant.
function detect_gyromagnetic_ratio(larmor_frequency, nominal_b0)
    known = last.(NUCLEI)
    larmor_frequency > 0 || error("no Larmor frequency, nucleus unknown")
    nominal_b0 > 0 || error("no nominal field strength, nucleus unknown")
    _, i = findmin(g -> abs(g - larmor_frequency / 1e6 / nominal_b0), known)
    return known[i]
end

# The parameters of one scan type: (key of the scan, key in the parameters)
const SCAN_PARAMETERS = Dict(
    :reference => (:n_frequency => :n_frequency, :n_part => :n_part, :n_fid => :reference_n_fid,
                    :dwelltime => :reference_dwelltime),
    :prescan => (:n_frequency => :prescan_n_frequency, :n_part => :prescan_n_part, :n_fid => :prescan_n_fid,
                          :dwelltime => :prescan_dwelltime),
    :mrsi => (:n_frequency => :n_frequency, :n_part => :n_part, :n_fid => :n_fid, :dwelltime => :dwelltime))
const PER_SCAN_KEYS = unique(last(p) for ps in values(SCAN_PARAMETERS) for p in ps)

"""
    measurement_info(parameters, readouts; filename=nothing, gyromagnetic_ratio=nothing, strict=false)

The `MeasurementInfo` of a measurement from its parameters (a `Dict{Symbol}` of the neutral parameter set) and
its `Readout`s in acquisition order. `filename` is the file the readouts' samples are read from, `nothing` where
they hold them. `parameters[:corrections]` lists per scan type what the source corrected, for the provenance record.

The protocol's echo time (`:echo_time`, ms), repetition time (`:repetition_time`, ms) and excitation flip angle
(`:flip_angle`, deg) are in the info where the source states them.

The nucleus is detected from the Larmor frequency and the nominal field unless `gyromagnetic_ratio` is given.
`strict=true` raises where an incomplete repetition, a stated window that does not fit the sampling or a prescan
whose circles lack ADCs (left out otherwise) would be warned about.
"""
function measurement_info(parameters, readouts; filename=nothing, gyromagnetic_ratio=nothing, strict=false, _...)
    general = general_info(parameters; filename, gyromagnetic_ratio)
    # the noise and prescan readouts set up the reconstruction (`start_online`), before the first other readout
    start = something(findfirst(r -> r.type ∉ (:noise, :prescan), readouts), length(readouts) + 1)
    late = count(r -> r.type in (:noise, :prescan), @view readouts[start:end])
    if late > 0
        @warn "$late noise or prescan readouts after the first MRSI, reference or drift readout are not used"
        readouts = [r for (i, r) in pairs(readouts) if i < start || r.type ∉ (:noise, :prescan)]
    end
    scans = Dict{Symbol,ScanInfo}(type => complete_scan_info!(scan_info(general, parameters, type, readouts); strict)
                                  for type in unique(r.type for r in readouts))
    return measurement_info_from(general, scans; strict)
end

# The parameters all scans share
function general_info(parameters; filename=nothing, gyromagnetic_ratio=nothing)
    general = Dict{Symbol,Any}(k => v for (k, v) in parameters if k ∉ PER_SCAN_KEYS && k !== :corrections)
    general[:filename] = filename
    general[:protocol_n_fid_patref] = parameters[:reference_n_fid] # a reference is expected when it is not 0
    # before the radii are computed, they depend on it
    general[:gyromagnetic_ratio] = isnothing(gyromagnetic_ratio) ?
        detect_gyromagnetic_ratio(general[:larmor_frequency], general[:nominal_b0]) : gyromagnetic_ratio
    return general
end

function measurement_info_from(general, scans; strict=false)
    leave_out_incomplete_prescan!(general, scans; strict)
    general[:n_compressed_coils] = compressed_coil_count(general[:n_compressed_coils], general[:n_channels], keys(scans))
    return MeasurementInfo(scans)
end

# A prescan whose circles lack ADCs is no coil reference: left out with a warning, an error with `strict`. The MRSI
# scan lists it with its header fixes, for the provenance record.
function leave_out_incomplete_prescan!(general, scans; strict=false)
    haskey(scans, :prescan) || return
    problem = incomplete_circles_problem(scans[:prescan])
    isnothing(problem) && return
    strict && error("prescan: $problem")
    @warn "prescan left out, the reconstruction continues without it: $problem"
    general[:prescan_left_out] = problem
    delete!(scans, :prescan)
    haskey(scans, :mrsi) && push!(scans[:mrsi][:old_headers_applied], "prescan left out: $problem")
    return
end

# The info of the scan `type` from the parameters and its readouts among `readouts`, without what only all of them tell
function scan_info(general, parameters, type, readouts)
    # the other scans take those of the MRSI scan
    scan_parameters = SCAN_PARAMETERS[haskey(SCAN_PARAMETERS, type) ? type : :mrsi]
    individual = Dict{Symbol,Any}(k => parameters[p] for (k, p) in scan_parameters)
    individual[:headers] = filter(r -> r.type == type, readouts)
    # kept on the scan so the provenance record can report it: which corrections
    # ran depends on the data, and they change the reconstruction
    corrections = something(get(parameters, :corrections, nothing), Dict{Symbol,Vector{String}}())
    individual[:old_headers_applied] = copy(get(corrections, type, String[]))
    return ScanInfo(general, individual)
end

# Info obtained after having seen all readouts of the scan
function complete_scan_info!(info::ScanInfo; strict=false)
    individual = info.individual
    type = first(info[:headers]).type
    if type in CIRCLE_SCANS
        individual[:n_fid] > 0 || error("$type: no FID points after the header fixes")
        individual[:radii] = read_radii(info)
    end
    # an older build may acquire more averages than its protocol states: the file's own count
    individual[:n_averages] = max(n_averages(info), maximum(h -> h[:ave], individual[:headers]))
    type == :mrsi && check_stated_kspace_window(info; strict)
    # after the radii: an incomplete circle still tells its radius
    last_rep = individual[:headers][end][:REP]
    type == :mrsi && append!(individual[:old_headers_applied], apply_incomplete_repetition!(info; strict))
    # a last repetition without a complete circle keeps its place unless the measurement stopped in it
    ended = get(info.general, :ended_regularly, true)
    individual[:n_rep] = ended ? last_rep : individual[:headers][end][:REP]
    # the repetition a stop interrupted, which the online reconstruction does not hold to `strict`
    ended || (individual[:stopped_repetition] = last_rep)
    individual[:max_n_points_on_circle] = get_max_points_on_circle(info)
    return info
end

"""
    compressed_coil_count(n_requested, n_channels, scans)

The channels to compress to: `n_requested` where it lies strictly between 0 and `n_channels` and `scans` include the
prescan to compress from, as in the online reconstruction; all channels otherwise. The drift readouts are read uncompressed.
"""
function compressed_coil_count(n_requested, n_channels, scans)
    0 < n_requested < n_channels || return n_channels
    :prescan in scans && return n_requested
    @warn "Coil compression to $n_requested channels requested, but the measurement has no prescan: keeping all $n_channels channels"
    return n_channels
end

# A dwell in ns that the sequence fixes and no readout carries, from the parameters
function sequence_dwelltime(info, key, name)
    dwell = haskey(info, key) ? info[key] : nothing
    isnothing(dwell) && error("The measurement does not give the $name dwell ($key)")
    return dwell
end

# The k-space windows a protocol can state, in the order of their codes 1, 2, 3
const STATED_KSPACE_WINDOWS = (:none, :hamming, :hann)

# The stated window of a scan, nothing for one whose info was built without it
protocol_kspace_window(info) = haskey(info, :protocol_kspace_window) ? info[:protocol_kspace_window] : nothing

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
        length(c.headers) # for old dats, not possible in the online reconstruction
    elseif s == :part
        part_from_one(h, c)
    elseif s == :n_points_on_circle
        get_n_points_on_circle(h, c.info[:oversampling_factor])
    elseif s == :fid_points_for_TI
        c[:TI]:c[:n_TI]:c[:n_fid]
    elseif s == :n_useful_adc_points
        (c[:n_fid] * c[:n_points_on_circle]) ÷ c[:n_TI]
    else # look in the readout
        h[s]
    end
end

get_n_points_on_circle(c::Circle) = get_n_points_on_circle(c[:first_head], c[:oversampling_factor])
get_n_points_on_circle(h::Readout, oversampling_factor) = round(Int, h.points_per_revolution * oversampling_factor)
part_from_one(h::Readout, info) = h[:SEG] + info[:n_part] ÷ 2 + 1
