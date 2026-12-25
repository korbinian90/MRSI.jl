"""
    r = Reconstruction(info, options, tail; on_result=nothing, collect=true)

One measurement, reconstructed as its readouts arrive: `push!(r, readout)` for each MRSI, reference and drift readout
in acquisition order, then `finish!(r)`. A circle is transformed with the per-circle `options` once all its ADCs are
in and added into its repetition's volume. When the next repetition begins, `tail(info, i_rep, volumes)` makes the
repetition's values from its volumes, and `on_result(key, i_rep, value)` gets each of them. A caller whose
measurement grows as it arrives (a stream) hands each newer state to `update!`. With `collect=false` the results hold
`nothing` in place of the values, which `on_result` got. Design: `docs/reconstruction_design.md`.
"""
mutable struct Reconstruction
    info::MeasurementInfo  # the caller's; the worker's comes through `work`
    const options::Dict{Symbol,Any}
    const tail::Function
    const on_result::Any
    const collect::Bool
    const open::Dict{Tuple{Symbol,Int,Int,Int},Vector{Readout}}  # circles still arriving: (scan, repetition, partition, circle)
    const taken::Set{Tuple{Symbol,Int,Int,Int}}  # circles of the current repetition given to the work
    const work::Channel{Any}
    worker::Union{Task,Nothing}
    repetition::Int
    # written by the worker only
    const results::Dict{Int,Dict{Symbol,Any}}
    const volumes::Dict{Tuple{Symbol,Int},Any}
    const drift_readouts::Vector{Readout}
    const estimates::Vector{Any}
    estimate::Any
    const waiting::Vector{Circle}
end

function Reconstruction(info::MeasurementInfo, options, tail; on_result=nothing, collect=true)
    r = Reconstruction(info, Dict{Symbol,Any}(options), tail, on_result, collect, Dict(), Set(), Channel{Any}(Inf), nothing, 0,
                       Dict(), Dict(), Readout[], [], nothing, Circle[])
    r.worker = Threads.@spawn work!(r, info)
    bind(r.work, r.worker)
    return r
end

const RESULT_ORDER = (:prescan, :reference_uncombined, :reference, :mrsi)

function Base.push!(r::Reconstruction, h::Readout)
    if h.type === :freqdrift
        enqueue!(r, h)
    elseif h.type in (:mrsi, :reference)
        if h.repetition < r.repetition
            @warn "$(h.type) readout $(h.order) of repetition $(h.repetition) arrived after repetition $(r.repetition) began: left out"
            return r
        end
        h.repetition > r.repetition && end_repetition!(r)
        r.repetition = h.repetition
        info = r.info[h.type]
        # a file states the averages it holds (`complete_scan_info!`), a stream leaves out the others
        h.average > n_averages(info) &&
            error("$(h.type) readout $(h.order) is average $(h.average), the protocol states $(n_averages(info))")
        key = (h.type, h.repetition, h.partition, h.circle)
        # ADCs past those a circle needs (by its first readout) are not read, as in the batch reconstruction
        f = first(get(r.open, key, [h]))
        f.n_TI > 0 && h.adc > adcs_needed(f, info, f.n_TI) && return r
        readouts = push!(get!(r.open, key, Readout[]), h)
        is_complete(readouts, info) && (push!(r.taken, key); enqueue!(r, circle(info, pop!(r.open, key))))
    end
    return r
end

# A newer state of the measurement, which the circles and repetitions after it take
function update!(r::Reconstruction, info::MeasurementInfo)
    r.info = info
    enqueue!(r, info)
end

"""
    results = finish!(r; keep=(scan, i_rep) -> true)

The values of every repetition, after the last one is made from the volumes `keep` accepts (a stop drops an
unfinished last repetition, see `apply_incomplete_repetition!`).
"""
function finish!(r::Reconstruction; keep=(scan, i_rep) -> true)
    end_repetition!(r, keep)
    close(r.work)
    rethrow_cause(() -> wait(r.worker))
    correction = get(r.options, :frequency_drift_correction, nothing)
    !isnothing(correction) && isempty(r.drift_readouts) &&
        @warn "Frequency drift correction requested, but no drift readouts arrived: no drift correction"
    warn_edge_peaks(r.estimates)
    return r.results
end

# After a failure: stop the work, which may still read the samples
function stop!(r::Reconstruction)
    close(r.work)
    isnothing(r.worker) || try wait(r.worker) catch end
    return nothing
end

# The end of the current repetition. A circle that does not state its TIs (older builds) is judged when its
# repetition ends, by `acquired_TIs`; one that lacks ADCs is left out, as `apply_incomplete_repetition!` does.
function end_repetition!(r::Reconstruction, keep=(scan, i_rep) -> true)
    r.repetition > 0 || return
    acquired = Dict{Symbol,Dict{NTuple{2,Int},Int}}()
    density_weighted = get(r.options, :density_weighted, false)
    # by partition (density weighted: measured kz) and circle, the order in which the file loops sum circles
    position(key) = density_weighted ? read_z_density_weighted(first(r.open[key])) : key[3]
    for key in sort!(collect(keys(r.open)); by=k -> (k[1], k[2], position(k), k[4]))
        key[2] == r.repetition || continue
        readouts = pop!(r.open, key)
        info = r.info[key[1]]
        # one with stated TIs was taken when its last ADC arrived
        first(readouts)[:n_TI] == 0 &&
            is_complete(readouts, info, get(get!(() -> acquired_TIs(info[:headers]), acquired, key[1]), key[3:4], 0)) &&
            (push!(r.taken, key); enqueue!(r, circle(info, readouts)))
    end
    # the repetition a stop interrupted is not held to `strict`; where its MRSI readouts are dropped
    # (`apply_incomplete_repetition!`), its reference is kept only if complete
    # (the last repetition of either circle scan: a stop within the reference leaves the MRSI one short)
    stops = [get(r.info[s].individual, :stopped_repetition, 0) for s in (:mrsi, :reference) if haskey(r.info.scanInfos, s)]
    stopped = haskey(r.info.scanInfos, :mrsi) && maximum(stops) == r.repetition
    dropped = Symbol[]
    for scan in (:reference, :mrsi)
        haskey(r.info.scanInfos, scan) && keep(scan, r.repetition) || continue
        problems = lacking(r, scan, density_weighted)
        isempty(problems) && continue
        if stopped && !keep(:mrsi, r.repetition)
            push!(dropped, scan)
            @warn "$scan repetition $(r.repetition): the measurement stopped in it, left out"
        else
            foreach(p -> incomplete!(r, "$scan repetition $(r.repetition): $p"; stopped), problems)
        end
    end
    empty!(r.taken)
    enqueue!(r, (r.repetition, isempty(dropped) ? keep : (scan, i_rep) -> keep(scan, i_rep) && scan ∉ dropped))
end

# What the repetition, where it holds the scan, lacks: circles that hold readouts but not all ADCs, and circles of the
# layout so far (`acquired_circles`; density weighted: of the first repetition) it did not acquire
function lacking(r::Reconstruction, scan, density_weighted)
    info = r.info[scan]
    headers = [h for h in info[:headers] if h[:REP] == r.repetition]
    problems = String[]
    isempty(headers) && return problems
    left_out = sort!(collect(setdiff(Set((scan, r.repetition, h.partition, h.circle) for h in headers), r.taken)))
    isempty(left_out) || push!(problems, "$(length(left_out)) circles lack ADCs, left out " *
                                         "(SEG/circle $(join(("$(k[3])/$(k[4])" for k in left_out), ", ")))")
    if density_weighted
        # measured kz have no layout: the circles of the scan's first repetition are the measure
        first_rep = minimum(h -> h[:REP], info[:headers])
        n_first = length(unique((h.partition, h.circle) for h in info[:headers] if h[:REP] == first_rep))
        n_here = length(unique((h.partition, h.circle) for h in headers))
        n_here < n_first && push!(problems, "$n_here of the $n_first circles of repetition $first_rep acquired")
        return problems
    end
    present = Set((part_from_one(h, info), h[:circle]) for h in headers)
    absent = ["SEG $(partition_label(p, info)): $(sort!([c for c in circles if (p, c) ∉ present]))"
              for (p, circles) in enumerate(acquired_circles(info)) if any(c -> (p, c) ∉ present, circles)]
    isempty(absent) || push!(problems, "circles not acquired, continuing without them: " * join(absent, "; "))
    return problems
end

# Incomplete data: a warning, with `strict` an error unless a stop cut it short
incomplete!(r::Reconstruction, message; stopped=false) = get(r.options, :strict, false) && !stopped ? error(message) : @warn(message)

# An error of the worker is raised as itself, not as the failure of its task
enqueue!(r::Reconstruction, item) = rethrow_cause(() -> put!(r.work, item))
function rethrow_cause(f)
    try
        f()
    catch e
        e isa TaskFailedException ? throw(e.task.exception) : rethrow()
    end
end

function circle(info::ScanInfo, readouts)
    c = Circle(info)
    foreach(h -> store!(c, h), readouts)
    return c
end

# Whether the readouts of one circle hold all its ADCs, by the rule of `apply_incomplete_repetition!`
function is_complete(readouts, info, n_TI=first(readouts)[:n_TI])
    n_TI > 0 || return false
    needed = adcs_needed(first(readouts), info, n_TI)
    return all(count(h -> h.TI == TI && h.average == average, readouts) >= needed for TI in 1:n_TI, average in 1:n_averages(info))
end
n_averages(info) = haskey(info, :n_averages) ? max(info[:n_averages], 1) : 1

# The work items in order: drift readouts, complete circles, repetition ends, newer states of the measurement and the
# caller's functions, taken as they are ready and split at each repetition end, so one repetition's volumes are held at
# a time. The latest state of a batch serves all of it: each holds the one before.
function work!(r::Reconstruction, info::MeasurementInfo)
    for item in r.work
        items = Any[item]
        while isready(r.work)
            push!(items, take!(r.work))
        end
        k = findlast(i -> i isa MeasurementInfo, items)
        isnothing(k) || (info = items[k])
        ends = [0; findall(i -> i isa Tuple, items); length(items)]
        foreach(k -> work!(r, info, items[ends[k]+1:ends[k+1]]), 1:length(ends)-1)
    end
end

# The circles of a batch take the drift readouts of the whole batch: a drift value never changes once estimated, and
# each ADC takes those before it. With drift correction, circles wait for the first drift readout, or without one for
# their repetition's end, so that all take the drift readouts as the batch reconstruction does. A function is work of
# the caller's, such as the prescan images.
function work!(r::Reconstruction, info, items)
    foreach(f -> f(), filter(i -> i isa Function, items))
    foreach(h -> estimate!(r, info, h), filter(i -> i isa Readout, items))
    append!(r.waiting, filter(i -> i isa Circle, items))
    drift_pending = !isnothing(get(r.options, :frequency_drift_correction, nothing)) && isempty(r.drift_readouts)
    drift_pending && !any(i -> i isa Tuple, items) && return
    add!(r, r.waiting)
    empty!(r.waiting)
    foreach(((i_rep, keep),) -> make_repetition!(r, info, i_rep, keep), filter(i -> i isa Tuple, items))
end

function estimate!(r::Reconstruction, info, h::Readout)
    isnothing(get(r.options, :frequency_drift_correction, nothing)) && return
    r.estimate = something(r.estimate, drift_estimator(info; r.options...))
    samples = open_source(io -> read_samples(io, h), info[:filename])
    push!(r.drift_readouts, h)
    push!(r.estimates, r.estimate(samples))
end

# The drift readouts so far once one arrived, else the caller's drift
function drift(r::Reconstruction)
    isempty(r.drift_readouts) && return get(r.options, :frequency_drift, nothing)
    reference = checked_reference(get(r.options, :frequency_drift_reference, FREQUENCY_DRIFT_DEFAULTS.reference))
    return (r.options[:frequency_drift_correction], frequency_drift(r.drift_readouts, r.estimates, reference))
end

# Each circle into the volume of its scan and repetition, the circles of one volume summed in the order they arrived
function add!(r::Reconstruction, circles)
    isempty(circles) && return
    options = merge(r.options, Dict{Symbol,Any}(:frequency_drift => drift(r)))
    volume_of(c) = (c[:first_head].type, c[:first_head].repetition)
    for key in unique(volume_of.(circles))
        group = filter(c -> volume_of(c) == key, circles)
        volume = get!(() -> allocate_volume(first(group).info; r.options...), r.volumes, key)
        accumulate_into_grid!(volume.data, [slice!(volume, c) for c in group], group; show_progress=false) do c
            reconstruct(c; options...)
        end
    end
end

function make_repetition!(r::Reconstruction, info, i_rep, keep)
    volumes = Dict{Symbol,Any}(scan => pop!(r.volumes, (scan, i_rep)) for scan in (:reference, :mrsi)
                               if haskey(r.volumes, (scan, i_rep)) && keep(scan, i_rep))
    filter!(p -> p.first[2] != i_rep, r.volumes)
    isempty(volumes) && return
    entries = r.results[i_rep] = r.tail(info, i_rep, volumes)
    if !isnothing(r.on_result)
        for key in RESULT_ORDER
            haskey(entries, key) && r.on_result(key, i_rep, entries[key])
        end
    end
    r.collect || map!(Returns(nothing), values(entries))
end

"""
    volume = allocate_volume(info::ScanInfo; density_weighted=false, datatype=ComplexF32, mmap=:auto, kw...)

The circles of one repetition before the transform along z: `volume.data` by partition, or density weighted by the
measured kz of each circle, `volume.kz` in the order they arrived, with a slot for each partition of the protocol and
each kz of `info`.
"""
function allocate_volume(info::ScanInfo; density_weighted=false, datatype=ComplexF32, mmap=:auto, kw...)
    n_slices = density_weighted ? max(first(protocol_layout(info)), length(unique(read_z_density_weighted, info[:headers]))) :
               info[:n_part]
    data, mapped = allocate_image((info[:n_frequency], info[:n_frequency], n_slices, info[:n_fid], get_channel_size(info, kw)),
                                  datatype, mmap)
    return (; data, mapped, kz=density_weighted ? Float64[] : nothing)
end

function slice!(volume, c::Circle)
    isnothing(volume.kz) && return c[:part]
    kz = read_z_density_weighted(c[:first_head])
    i = findfirst(==(kz), volume.kz)
    isnothing(i) || return i
    length(volume.kz) < size(volume.data, 3) ||
        error("More kz positions than the $(size(volume.data, 3)) partition slots of the protocol")
    push!(volume.kz, kz)
    return length(volume.kz)
end

# The readouts of `scans` in acquisition order
imaging_readouts(info::MeasurementInfo, scans=(:mrsi, :reference, :freqdrift)) =
    sort!([h for scan in scans if haskey(info, scan) for h in info[scan][:headers]]; by=h -> h.order)
