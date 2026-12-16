"""
    reconstruct_stream(io; spill_file=tempname(), on_result=nothing, kw...)

Reconstruct an MRD stream (docs/acquisition_schema.md) while it arrives, and return what the batch reconstruction of
its nucleus returns with the same options: `reconstruct_online(read_mrd(io; kw...); kw...)` for 1H,
`reconstruct_deuterium` for the other nuclei. Work starts before the stream ends: the 1H prescan images once the
prescan is complete, each 1H MRSI circle once all its ADCs are in, the estimate of each drift readout on arrival, and
each repetition once the first readout of the next one arrives. At the end of the stream, an early result is used
where its inputs are those of the whole measurement, and everything else is reconstructed then.

`on_result(key, i, value)` is called once for each `value = result[key][i]` of the returned result, as soon as it is
final: the prescan images when they are made, the entries of a repetition when it is reconstructed, the rest at the
end. The calls come one at a time. During the stream they come from the reconstruction's own tasks, and a failing
call stops them; the rest come at the end, where an error reaches the caller. A value delivered during the stream
that the result does not hold, because the stream changed it later, is warned about. The samples are kept in
`spill_file`, which is removed at the end.
"""
function reconstruct_stream(io::IO; spill_file=tempname(), on_result=nothing, kw...)
    early = EarlyWork(spill_file, kw, on_result)
    try
        parameters, readouts = open(spill_file, "w+") do spill
            early.spill = spill
            read_stream(io; spill, on_readout=(readouts, samples, parameters) -> early!(early, readouts, samples, parameters))
        end
        info = measurement_info(parameters, readouts; filename=spill_file, kw...)
        pipeline = stream_pipeline(info)
        results = early_results(early, info, pipeline, readouts)
        # the accepted ones are in results, the rejected ones are released
        empty!(early.grids)
        empty!(early.finished)
        computed = [k for k in (:channel_mixing_matrix, :frequency_drift) if !isnothing(getfield(results, k))]
        @debug "Stream reconstruction: done while the stream arrived: computed [$(join(computed, ", "))], " *
               "prescan images $(!isnothing(results.prescan)), MRSI repetitions [$(join(sort(collect(keys(results.grids))), ", "))], " *
               "finished repetitions [$(join(sort(collect(keys(results.repetitions))), ", "))]"
        result = pipeline === :online ? reconstruct_online(info, results; kw...) : reconstruct_deuterium(info, results; kw...)
        deliver_rest(early, result)
        return result
    catch
        # nothing more is delivered once the reconstruction failed: the flag admits no new call, the lock waits for one
        # in progress
        @atomic early.stopped = true
        lock(() -> nothing, early.delivery)
        rethrow()
    finally
        # the work still reads the spill file after a failure
        close(early.circles)
        foreach(wait_quietly, (early.worker, early.prescan))
        rm(spill_file; force=true)
    end
end

wait_quietly(::Nothing) = nothing
wait_quietly(task::Task) = (try wait(task) catch end; nothing)

# The batch reconstruction of the stream's nucleus
stream_pipeline(info::MeasurementInfo) = is_proton(info[:mrsi]) ? :online : :deuterium

# The work done while the stream arrives. It starts at the first readout after the noise and prescan readouts.
mutable struct EarlyWork
    const spill_file::String
    const kw
    const on_result::Any
    spill::Union{IO,Nothing}
    @atomic stopped::Bool                 # no more work during the stream, and no more delivery
    info::Union{MeasurementInfo,Nothing}  # noise and prescan complete, the other scans as far as they arrived
    pipeline::Symbol                      # of `stream_pipeline`
    online::Bool
    options::Dict{Symbol,Any}             # of `online_options`
    circle_options::Dict{Symbol,Any}      # of `handle_prescans`, without a drift that is estimated
    channel_mixing_matrix::Any            # of `deuterium_options!`, from the first finished repetition
    n_prescan_readouts::Int               # noise and prescan readouts at the start
    prescan::Union{Task,Nothing}          # the prescan images
    estimate::Any                         # of one drift readout, nothing without drift correction
    drift_readouts::Vector{Readout}
    estimates::Vector{Any}
    incomplete::Dict{NTuple{3,Int},Vector{Readout}}  # MRSI readouts by (repetition, partition, circle)
    repetition::Int                       # the latest repetition of the MRSI and reference readouts
    n_passed::Int                         # readouts passed on in `FinishedRepetition`s
    circles::Channel{Any}                 # complete circles, as (repetition, circle, drift), and `FinishedRepetition`s
    worker::Union{Task,Nothing}
    grids::Dict{Int,Any}                  # per repetition, see `allocate_grid`
    added::Dict{Int,Vector{Any}}          # per repetition, the circles added in order as (partition, circle, orders)
    arrived::Vector{Readout}              # the readouts of the `FinishedRepetition`s so far
    finished::Dict{Int,Any}               # per finished repetition, (; entries, options, record) of `reconstruct_finished!`
    delivery::ReentrantLock
    delivered::Dict{Tuple{Symbol,Int},Any} # the values handed to `on_result`, by (key, i)
    failed::Set{Tuple{Symbol,Int}}        # those whose call failed
    delivery_failed::Bool
end

EarlyWork(spill_file, kw, on_result) = EarlyWork(spill_file, kw, on_result, nothing, false, nothing, :online, true,
    Dict(), Dict(), nothing, 0, nothing, nothing, Readout[], [], Dict(), 0, 0, Channel{Any}(Inf), nothing, Dict(),
    Dict(), Readout[], Dict(), ReentrantLock(), Dict(), Set(), false)

# The first readout of a later repetition arrived: repetition `rep` is done, with the readouts that arrived since the
# last one was
struct FinishedRepetition
    rep::Int
    parameters::Dict{Symbol,Any}
    readouts::Vector{Readout}
    frequency_drift::Any                  # the drift readouts so far, see `drift_so_far`
end

function early!(w::EarlyWork, readouts, samples, parameters)
    @atomic(w.stopped) && return
    r = readouts[end]
    try
        if isnothing(w.info)
            r.type in (:noise, :prescan) && return
            start!(w, parameters, readouts)
        end
        if r.type in (:mrsi, :reference) && r.repetition > w.repetition
            w.repetition > 0 && finish_repetition!(w, parameters, readouts)
            w.repetition = r.repetition
        end
        if r.type === :freqdrift && !isnothing(w.estimate)
            push!(w.drift_readouts, r)
            push!(w.estimates, w.estimate(samples))
        elseif r.type === :mrsi && w.pipeline === :online
            add_readout!(w, r)
        end
    catch e
        stop!(w, e)
    end
end

function stop!(w::EarlyWork, e)
    @atomic w.stopped = true
    close(w.circles)
    @info "Stream reconstruction: the work during the stream stopped, the rest runs at its end: $(sprint(showerror, e))"
end

function start!(w::EarlyWork, parameters, readouts)
    flush(w.spill)
    # its warnings come again with the info of the whole measurement
    w.info = quietly(() -> early_info(parameters, readouts; filename=w.spill_file, w.kw...))
    w.n_prescan_readouts = count(r -> r.type in (:noise, :prescan), all_readouts(w.info))
    w.pipeline = stream_pipeline(w.info)
    if w.pipeline === :online
        kw = quietly() do
            w.online, w.options = online_options(w.info; options_kw(w.kw)...)
            handle_prescans(w.info; w.options...)
        end
        if !isnothing(kw[:frequency_drift_correction]) && haskey(w.info, :freqdrift)
            w.estimate = drift_estimator(w.info; kw...)
            delete!(kw, :frequency_drift) # each circle takes the drift readouts before it, see `drift_so_far`
        end
        w.circle_options = kw
        if haskey(w.info, :prescan) && get(w.kw, :prescan, true)
            w.prescan = Threads.@spawn begin
                images = prescan_images(w.info, w.online, kw)
                foreach(((i, image),) -> deliver!(w, :prescan, i, image), pairs(images))
                images
            end
        end
    end
    w.worker = Threads.@spawn work_during_stream!(w)
    bind(w.circles, w.worker)
end

# The measurement info at the first readout after the noise and prescan readouts
function early_info(parameters, readouts; filename, gyromagnetic_ratio=nothing, strict=false, _...)
    general = general_info(parameters; filename, gyromagnetic_ratio)
    scans = Dict{Symbol,ScanInfo}()
    for type in unique(vcat([r.type for r in readouts], :mrsi))
        scans[type] = scan_info(general, parameters, type, readouts)
        type in (:noise, :prescan) && complete_scan_info!(scans[type]; strict)
    end
    return measurement_info_from(general, scans; strict)
end

function add_readout!(w::EarlyWork, r::Readout)
    key = (r.repetition, r.partition, r.circle)
    readouts = push!(get!(w.incomplete, key, Readout[]), r)
    is_complete(readouts, w.info[:mrsi]) || return
    delete!(w.incomplete, key)
    circle = Circle(w.info[:mrsi])
    foreach(h -> store!(circle, h), readouts)
    flush(w.spill)
    put!(w.circles, (r.repetition, circle, drift_so_far(w)))
end

# Whether the readouts of one circle hold all its ADCs, by the rule of `apply_incomplete_repetition!`
function is_complete(readouts, info)
    n_TI = first(readouts)[:n_TI]
    n_TI > 0 || return false # older builds do not state it: only all readouts tell
    n_ave = haskey(info, :n_averages) ? info[:n_averages] : 1
    needed = adcs_needed(first(readouts), info, n_TI)
    return all(count(h -> h.TI == TI && h.average == average, readouts) >= needed for TI in 1:n_TI, average in 1:n_ave)
end

# The drift correction from the drift readouts so far: a circle uses the last one before it, and a later one changes
# no earlier value. Without the correction, the caller's `frequency_drift`, if any.
function drift_so_far(w::EarlyWork)
    isnothing(w.estimate) && return get(w.circle_options, :frequency_drift, nothing)
    reference = checked_reference(get(w.circle_options, :frequency_drift_reference, FREQUENCY_DRIFT_DEFAULTS.reference))
    return (w.circle_options[:frequency_drift_correction], frequency_drift(w.drift_readouts, w.estimates, reference))
end

function finish_repetition!(w::EarlyWork, parameters, readouts)
    flush(w.spill)
    drift = w.pipeline === :online ? drift_so_far(w) : nothing
    new = readouts[w.n_passed+1:end-1]
    w.n_passed = length(readouts) - 1
    put!(w.circles, FinishedRepetition(w.repetition, copy(parameters), new, drift))
end

# Adds the complete circles to their repetition's grid in the order they arrived, and reconstructs each finished
# repetition after its circles
function work_during_stream!(w::EarlyWork)
    pending = []
    for item in w.circles
        item isa FinishedRepetition || push!(pending, item)
        if item isa FinishedRepetition || !isready(w.circles)
            add_early_circles!(w, pending)
            empty!(pending)
        end
        item isa FinishedRepetition && reconstruct_finished!(w, item)
    end
    return w.grids
end

function add_early_circles!(w::EarlyWork, items)
    filter!(item -> !haskey(w.finished, first(item)), items) # a circle after its repetition is left to the end
    isempty(items) && return
    mrsi = w.info[:mrsi]
    kspace_window = get(w.circle_options, :kspace_window, default_kspace_window(w.info))
    frequency_drift = last(items)[3]   # holds every drift readout before the circles of the earlier items
    for rep in unique(first.(items))
        circles = [c for (r, c, _) in items if r == rep]
        grid = get!(() -> allocate_grid(mrsi; w.circle_options...), w.grids, rep)
        add_circles!(first(grid), circles; w.circle_options..., online=w.online, kspace_window, frequency_drift,
                     show_progress=false)
        append!(get!(w.added, rep, []), circle_key.(circles))
        @debug "Stream reconstruction: added $(length(circles)) circles of repetition $rep"
    end
end

circle_key(c::Circle) = (c[:part], c[:circle], [h.order for TI in c.headers for average in TI for h in average])

# Reconstructs a finished repetition as the batch reconstruction does, from the info of the readouts until then, and
# delivers its entries. A repetition the batch reconstruction leaves circles out of is left to the end.
function reconstruct_finished!(w::EarlyWork, f::FinishedRepetition)
    append!(w.arrived, f.readouts)
    grid, added = pop!(w.grids, f.rep, nothing), pop!(w.added, f.rep, nothing)
    w.finished[f.rep] = nothing
    @atomic(w.stopped) && return
    try
        ended = merge(f.parameters, Dict{Symbol,Any}(:ended_regularly => true))
        readouts = filter(r -> r.type ∉ (:mrsi, :reference) || r.repetition <= f.rep, w.arrived)
        info = quietly(() -> measurement_info(ended, readouts; filename=w.spill_file, w.kw...))
        # what the end would reject already
        same_start(w, info) || return
        w.pipeline === :online && isnothing(w.estimate) && haskey(info, :freqdrift) &&
            !isnothing(w.circle_options[:frequency_drift_correction]) && return
        dropped = left_out(info, readouts, f.rep)
        any(r -> r.repetition == f.rep, dropped) && return
        if w.pipeline === :online
            # within a partition the order added must be the batch order, ascending circle
            batch = quietly(() -> circle_key.(sort_into_circles(info[:mrsi], f.rep)))
            !isnothing(added) && sort(added; by=first, alg=Base.Sort.DEFAULT_STABLE) == batch || (grid = nothing)
            kw = isnothing(f.frequency_drift) ? w.circle_options :
                 merge(w.circle_options, Dict{Symbol,Any}(:frequency_drift => f.frequency_drift))
            entries, options = online_repetition(info, f.rep, w.online, kw; grid), nothing
        else
            get(w.kw, :denoise, false) === false || return # all repetitions are denoised together
            options = deuterium_options!(info, EarlyResults(; w.channel_mixing_matrix); deuterium_kw(w.kw)...)
            w.channel_mixing_matrix = options.shared.channel_mixing_matrix
            entries = deuterium_repetition(info[:mrsi], f.rep, options; zero_fill=get(w.kw, :zero_fill, false))
        end
        w.finished[f.rep] = (; entries, options, record=repetition_record(info, f.rep),
                             left_out=[r.order for r in dropped], n_readouts=length(w.arrived))
        for key in RESULT_ORDER
            haskey(entries, key) && deliver!(w, key, f.rep, entries[key])
        end
    catch e
        @info "Stream reconstruction: repetition $(f.rep) is reconstructed at the end: $(sprint(showerror, e))"
    end
end

# The order in which the entries of one repetition are delivered
const RESULT_ORDER = (:prescan, :reference_uncombined, :reference, :mrsi)

# Hands a value to `on_result`, one call at a time. A failing call stops the delivery during the stream.
function deliver!(w::EarlyWork, key, i, value)
    isnothing(w.on_result) && return
    lock(w.delivery) do
        (w.delivery_failed || @atomic(w.stopped)) && return
        w.delivered[(key, i)] = value
        try
            w.on_result(key, i, value)
        catch e
            w.delivery_failed = true
            push!(w.failed, (key, i))
            @warn "Stream reconstruction: on_result failed, the rest is delivered at the end: $(sprint(showerror, e))"
        end
    end
end

# Delivers what the stream did not, and warns about a value delivered during the stream that the result does not hold
function deliver_rest(w::EarlyWork, result)
    isnothing(w.on_result) && return
    for ((key, i), delivered) in w.delivered
        value = haskey(result, key) && i <= length(result[key]) ? result[key][i] : nothing
        value === delivered || isequal(value, delivered) ||
            @warn "Stream reconstruction: $key $i was delivered during the stream, and the end of the stream changed it"
    end
    for i in 1:maximum(length, values(result)), key in RESULT_ORDER
        haskey(result, key) && i <= length(result[key]) || continue
        (!haskey(w.delivered, (key, i)) || (key, i) in w.failed) && w.on_result(key, i, result[key][i])
    end
end

"""
    early_results(early::EarlyWork, info, pipeline, readouts) -> EarlyResults

The results of the work during the stream that are what the whole measurement `info` gives: same options and
shared parameters, no noise or prescan readout after the start, every drift readout estimated, per repetition the
same circles of the same readouts, added in the order the batch reconstruction adds them, and per finished
repetition the same readouts and scan parameters.
"""
function early_results(w::EarlyWork, info, pipeline, readouts)
    isnothing(w.info) && return EarlyResults()
    @atomic(w.stopped) || close(w.circles)
    worker_done = completed(w.worker)
    prescan = completed(w.prescan)
    @atomic(w.stopped) && return EarlyResults()

    pipeline === w.pipeline && same_start(w, info) || return EarlyResults()
    if pipeline === :deuterium
        (isnothing(worker_done) || isnothing(w.channel_mixing_matrix)) && return EarlyResults()
        options = quietly(() -> deuterium_options!(info, EarlyResults(; w.channel_mixing_matrix); deuterium_kw(w.kw)...))
        return EarlyResults(; w.channel_mixing_matrix, repetitions=finished_repetitions(w, info, options, readouts))
    end

    online, options = quietly(() -> online_options(info; options_kw(w.kw)...))
    online == w.online && options == w.options || return EarlyResults()

    final_drift = haskey(info, :freqdrift) && !isnothing(w.circle_options[:frequency_drift_correction])
    same_drift = final_drift == !isnothing(w.estimate) &&
                 (!final_drift || [h.order for h in info[:freqdrift][:headers]] == [h.order for h in w.drift_readouts])
    frequency_drift = final_drift && same_drift ? drift_so_far(w) : nothing
    final_drift && same_drift && warn_edge_peaks(w.estimates)

    grids, repetitions = Dict{Int,Any}(), Dict{Int,Dict{Symbol,Any}}()
    if !isnothing(worker_done) && same_drift
        repetitions = finished_repetitions(w, info, nothing, readouts)
        for (rep, grid) in w.grids
            rep <= info[:mrsi][:n_rep] || continue
            batch = circle_key.(sort_into_circles(info[:mrsi], rep))
            # within a partition the order added must be the batch order, ascending circle
            sort(w.added[rep]; by=first, alg=Base.Sort.DEFAULT_STABLE) == batch && (grids[rep] = grid)
        end
    end
    return EarlyResults(; channel_mixing_matrix=w.circle_options[:channel_mixing_matrix], frequency_drift, prescan, grids,
                        repetitions)
end

# No noise or prescan readout after the start, and the same general parameters
same_start(w::EarlyWork, info) = count(r -> r.type in (:noise, :prescan), all_readouts(info)) == w.n_prescan_readouts &&
                                 without(info[:mrsi].general, :ended_regularly) == w.info[:mrsi].general

# The entries of the repetitions finished during the stream with the options and readouts of the whole measurement
function finished_repetitions(w::EarlyWork, info, options, readouts)
    repetitions = Dict{Int,Dict{Symbol,Any}}()
    for (rep, f) in w.finished
        isnothing(f) && continue
        # no MRSI or reference readout of it or an earlier repetition came after those it was reconstructed from
        late = any(r -> r.type in (:mrsi, :reference) && r.repetition <= rep, @view readouts[f.n_readouts+1:end])
        same = !late && f.options == options && f.record == repetition_record(info, rep) &&
               f.left_out == [r.order for r in left_out(info, readouts, rep)]
        same && (repetitions[rep] = f.entries)
    end
    return repetitions
end

# The MRSI readouts of the repetitions up to `rep` that `info` leaves out, of circles without all their ADCs
function left_out(info::MeasurementInfo, readouts, rep)
    kept = Set(h.order for h in info[:mrsi][:headers])
    return [r for r in readouts if r.type === :mrsi && r.repetition <= rep && r.order ∉ kept]
end

# What the reconstruction of repetition `rep` reads of a measurement info besides the readouts: the parameters, and of
# the MRSI and reference scans their own and whether they reach `rep`
function repetition_record(info::MeasurementInfo, rep)
    scans = Dict(type => (; parameters=without(info[type].individual, PER_REPETITION...), has_rep=rep <= info[type][:n_rep])
                 for type in intersect(keys(info.scanInfos), (:mrsi, :reference)))
    return (; types=Set(keys(info.scanInfos)), general=without(info[:mrsi].general, :ended_regularly), scans)
end

# What the info of a scan holds for all its repetitions together
const PER_REPETITION = (:headers, :n_rep, :old_headers_applied, :circle_layout_reported)

# The value of a finished task, nothing for no task or a failed one
function completed(task)
    isnothing(task) && return nothing
    try
        return fetch(task)
    catch e
        @info "Stream reconstruction: work during the stream failed, it runs at the end: $(sprint(showerror, e))"
        return nothing
    end
end

# The options `reconstruct_online` passes on to `online_options`
options_kw(kw) = Base.structdiff(values(kw), NamedTuple{(:prescan, :provenance, :hash_input)})
# The options `reconstruct_deuterium` passes on to `deuterium_options!`
deuterium_kw(kw) = Base.structdiff(values(kw), NamedTuple{(:zero_fill, :denoise, :provenance, :hash_input)})
quietly(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
without(d::AbstractDict, keys...) = filter(p -> first(p) ∉ keys, d)
all_readouts(info::MeasurementInfo) = [h for scan in values(info.scanInfos) for h in scan[:headers]]
