"""
    reconstruct_stream(io; spill_file=tempname(), kw...)

Reconstruct an MRD stream (docs/acquisition_schema.md) while it arrives, with the options of `reconstruct_online`, and
return what `reconstruct_online(read_mrd(io; kw...); kw...)` returns. Work starts before the stream ends: the prescan
images once the prescan is complete, each MRSI circle once all its ADCs are in, the estimate of each drift readout on
arrival. At the end of the stream, an early result is used where its inputs are those of the whole measurement, and
everything else is reconstructed then. The samples are kept in `spill_file`, which is removed at the end.
"""
function reconstruct_stream(io::IO; spill_file=tempname(), kw...)
    early = EarlyWork(spill_file, kw)
    try
        parameters, readouts = open(spill_file, "w+") do spill
            early.spill = spill
            read_stream(io; spill, on_readout=(readouts, samples, parameters) -> early!(early, readouts, samples, parameters))
        end
        info = measurement_info(parameters, readouts; filename=spill_file, kw...)
        results = early_results(early, info)
        empty!(early.grids) # the accepted ones are in results, the rejected ones are released
        computed = [k for k in (:channel_mixing_matrix, :frequency_drift) if !isnothing(getfield(results, k))]
        @debug "Stream reconstruction: done while the stream arrived: computed [$(join(computed, ", "))], " *
               "prescan images $(!isnothing(results.prescan)), MRSI repetitions [$(join(sort(collect(keys(results.grids))), ", "))]"
        return reconstruct_online(info, results; kw...)
    finally
        # the work still reads the spill file after a failure
        close(early.circles)
        foreach(wait_quietly, (early.worker, early.prescan))
        rm(spill_file; force=true)
    end
end

wait_quietly(::Nothing) = nothing
wait_quietly(task::Task) = (try wait(task) catch end; nothing)

# The work done while the stream arrives. It starts at the first readout after the noise and prescan readouts.
mutable struct EarlyWork
    const spill_file::String
    const kw
    spill::Union{IO,Nothing}
    stopped::Bool
    info::Union{MeasurementInfo,Nothing}  # noise and prescan complete, the other scans as far as they arrived
    online::Bool
    options::Dict{Symbol,Any}             # of `online_options`
    circle_options::Dict{Symbol,Any}      # of `handle_prescans`, without a drift that is estimated
    n_prescan_readouts::Int               # noise and prescan readouts at the start
    prescan::Union{Task,Nothing}          # the prescan images
    estimate::Any                         # of one drift readout, nothing without drift correction
    drift_readouts::Vector{Readout}
    estimates::Vector{Any}
    incomplete::Dict{NTuple{3,Int},Vector{Readout}}  # MRSI readouts by (repetition, partition, circle)
    circles::Channel{Any}                 # complete circles, as (repetition, circle, drift)
    worker::Union{Task,Nothing}
    grids::Dict{Int,Any}                  # per repetition, see `allocate_grid`
    added::Dict{Int,Vector{Any}}          # per repetition, the circles added in order as (partition, circle, orders)
end

EarlyWork(spill_file, kw) = EarlyWork(spill_file, kw, nothing, false, nothing, true, Dict(), Dict(), 0, nothing, nothing,
    Readout[], [], Dict(), Channel{Any}(Inf), nothing, Dict(), Dict())

function early!(w::EarlyWork, readouts, samples, parameters)
    w.stopped && return
    r = readouts[end]
    try
        if isnothing(w.info)
            r.type in (:noise, :prescan) && return
            start!(w, parameters, readouts)
        end
        if r.type === :freqdrift && !isnothing(w.estimate)
            push!(w.drift_readouts, r)
            push!(w.estimates, w.estimate(samples))
        elseif r.type === :mrsi
            add_readout!(w, r)
        end
    catch e
        stop!(w, e)
    end
end

function stop!(w::EarlyWork, e)
    w.stopped = true
    close(w.circles)
    @info "Stream reconstruction: the work during the stream stopped, the rest runs at its end: $(sprint(showerror, e))"
end

function start!(w::EarlyWork, parameters, readouts)
    flush(w.spill)
    # its warnings come again with the info of the whole measurement
    w.info = quietly(() -> early_info(parameters, readouts; filename=w.spill_file, w.kw...))
    w.n_prescan_readouts = count(r -> r.type in (:noise, :prescan), all_readouts(w.info))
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
        w.prescan = Threads.@spawn prescan_images(w.info, w.online, kw)
    end
    w.worker = Threads.@spawn add_early_circles!(w)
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

function add_early_circles!(w::EarlyWork)
    mrsi = w.info[:mrsi]
    kspace_window = get(w.circle_options, :kspace_window, default_kspace_window(w.info))
    for item in w.circles
        items = [item]
        while isready(w.circles)
            push!(items, take!(w.circles))
        end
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
    return w.grids
end

circle_key(c::Circle) = (c[:part], c[:circle], [h.order for TI in c.headers for average in TI for h in average])

"""
    early_results(early::EarlyWork, info) -> EarlyResults

The results of the work during the stream that are what the whole measurement `info` gives: same options and
shared parameters, no noise or prescan readout after the start, every drift readout estimated, and per repetition
the same circles of the same readouts, added in the order the batch reconstruction adds them.
"""
function early_results(w::EarlyWork, info)
    isnothing(w.info) && return EarlyResults()
    w.stopped || close(w.circles)
    worker_done = completed(w.worker)
    prescan = completed(w.prescan)
    w.stopped && return EarlyResults()

    online, options = quietly(() -> online_options(info; options_kw(w.kw)...))
    same_inputs = online == w.online && options == w.options &&
                  count(r -> r.type in (:noise, :prescan), all_readouts(info)) == w.n_prescan_readouts &&
                  without(info[:mrsi].general, :ended_regularly) == w.info[:mrsi].general
    same_inputs || return EarlyResults()

    final_drift = haskey(info, :freqdrift) && !isnothing(w.circle_options[:frequency_drift_correction])
    same_drift = final_drift == !isnothing(w.estimate) &&
                 (!final_drift || [h.order for h in info[:freqdrift][:headers]] == [h.order for h in w.drift_readouts])
    frequency_drift = final_drift && same_drift ? drift_so_far(w) : nothing
    final_drift && same_drift && warn_edge_peaks(w.estimates)

    grids = Dict{Int,Any}()
    if !isnothing(worker_done) && same_drift
        for (rep, grid) in w.grids
            rep <= info[:mrsi][:n_rep] || continue
            batch = circle_key.(sort_into_circles(info[:mrsi], rep))
            # within a partition the order added must be the batch order, ascending circle
            sort(w.added[rep]; by=first, alg=Base.Sort.DEFAULT_STABLE) == batch && (grids[rep] = grid)
        end
    end
    return EarlyResults(; channel_mixing_matrix=w.circle_options[:channel_mixing_matrix], frequency_drift, prescan, grids)
end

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
quietly(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
without(d::AbstractDict, keys...) = filter(p -> first(p) ∉ keys, d)
all_readouts(info::MeasurementInfo) = [h for scan in values(info.scanInfos) for h in scan[:headers]]
