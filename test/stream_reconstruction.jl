using TestItemRunner

@testsnippet StreamVariants begin
    using MRSITwix, MRSI, Logging
    file = "$(@__DIR__)/data/test.dat"
    parameters, readouts = MRSITwix.read_measurement(file)
    runs(type) = [i for (i, r) in pairs(readouts) if r.type === type]

    # The MRD stream of `readouts` in the order given
    function stream(readouts; parameters=parameters)
        io = IOBuffer()
        open(source -> MRSI.write_mrd(io, parameters, readouts, source), file)
        return take!(io)
    end
    # The log messages of all tasks, debug included
    struct Messages <: AbstractLogger
        lock::ReentrantLock
        list::Vector{String}
    end
    Messages() = Messages(ReentrantLock(), String[])
    Logging.min_enabled_level(::Messages) = Logging.Debug
    Logging.shouldlog(::Messages, _...) = true
    Logging.handle_message(m::Messages, level, message, args...; kwargs...) = lock(() -> push!(m.list, string(message)), m.lock)
    logged(m::Messages) = lock(() -> copy(m.list), m.lock)

    # The stream reconstruction and the reconstruction of its file
    function both(bytes; kw...)
        streamed = with_logger(() -> reconstruct_stream(IOBuffer(bytes); kw...), NullLogger())
        batch = with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes); kw...); kw...), NullLogger())
        return streamed, batch
    end

    # The readouts after the noise once more as repetition `rep`, its MRSI samples multiplied by `rep`
    function again(r, rep=2)
        data = r.type === :mrsi ? rep .* open(io -> MRSI.read_samples(io, r), file) : r.data
        return MRSI.Readout(; (f => getfield(r, f) for f in fieldnames(MRSI.Readout) if f ∉ (:repetition, :data))...,
                            repetition=rep, data)
    end
    two_repetitions = vcat(readouts, again.(readouts[length(runs(:noise))+1:end]))
    # The stream reconstruction, the values it handed to `on_result` as (key, i, value), and its log
    function delivered(bytes; kw...)
        calls, messages = [], Messages()
        result = with_logger(() -> reconstruct_stream(IOBuffer(bytes); on_result=(c...) -> push!(calls, c), kw...), messages)
        return result, calls, logged(messages)
    end
    keys_of(calls) = [(key, i) for (key, i, _) in calls]
    per_repetition(n) = [(key, i) for i in 1:n for key in (:reference_uncombined, :reference, :mrsi)]
end

@testitem "stream reconstruction: a stream gives what its file gives" setup = [StreamVariants] begin
    streamed, batch = both(stream(readouts))
    @test streamed == batch
    @test streamed[:mrsi] == reconstruct_online(MRSITwix.read_scan_info(file))[:mrsi]
    # a stated FID length holds for every repetition
    streamed, batch = both(stream(two_repetitions); n_fid=136)
    @test streamed == batch && size(streamed[:mrsi][2], 4) == 136
end

@testitem "stream reconstruction: each repetition is delivered when the next one begins" setup = [StreamVariants] begin
    bytes = stream(two_repetitions)
    streamed, calls = delivered(bytes)
    @test streamed == both(bytes)[2]
    @test length(streamed[:mrsi]) == 2 && streamed[:mrsi][1] != streamed[:mrsi][2]
    # every value of the result once, repetition by repetition, and the result holds the values delivered
    @test keys_of(calls) == per_repetition(2)
    @test all(value === streamed[key][i] for (key, i, value) in calls)
    # a caller's Larmor frequency
    larmor = parameters[:larmor_frequency] + 1000
    @test ==(both(bytes; larmor_frequency=larmor)...)

    # nothing is kept of what was delivered
    released, taken, _ = delivered(bytes; collect=false)
    @test isempty(released) && taken == calls
    freed = WeakRef[]
    with_logger(NullLogger()) do
        reconstruct_stream(IOBuffer(bytes); collect=false, on_result=function (key, i, value)
            key === :mrsi || return
            i == 1 && push!(freed, WeakRef(value))
            i == 2 && (GC.gc(); @test isnothing(freed[1].value))
        end)
    end
    @test_throws ArgumentError reconstruct_stream(IOBuffer(bytes); collect=false, provenance=tempname())
    @test_throws ArgumentError reconstruct_stream(IOBuffer(bytes); collect=false, denoise=true)

    # the first repetition is delivered once the first readout of the second has arrived
    pipe, spill, first_delivered = Base.BufferStream(), tempname(), Threads.Atomic{Bool}(false)
    # the stream up to that readout: as long as the stream of those readouts, without its close message
    head = bytes[1:length(stream(two_repetitions[1:findfirst(r -> r.repetition == 2, two_repetitions)]))-2]
    write(pipe, head)
    on_result(key, i, _) = (key, i) == (:mrsi, 1) && (first_delivered[] = true)
    task = Threads.@spawn with_logger(() -> reconstruct_stream(pipe; spill_file=spill, on_result), NullLogger())
    @test timedwait(() -> first_delivered[], 300) === :ok
    write(pipe, bytes[length(head)+1:end])
    close(pipe)
    @test fetch(task) == streamed
    @test !isfile(spill)
end

@testitem "stream reconstruction: on_info gets the measurement of each repetition ahead of its values" setup = [StreamVariants] begin
    bytes = stream(two_repetitions)
    batch = MRSI.read_mrd(IOBuffer(bytes))
    held(info, scan, rep) = count(h -> h[:REP] == rep, info[scan][:headers])
    infos, at_delivery = MRSI.MeasurementInfo[], Dict{Int,MRSI.MeasurementInfo}()
    on_result(key, i, _) = key === :mrsi && (at_delivery[i] = infos[end])
    with_logger(() -> reconstruct_stream(IOBuffer(bytes); on_info=info -> push!(infos, info), on_result), NullLogger())
    # the noise is in ahead of the first work
    @test held(first(infos), :noise, 1) == held(batch, :noise, 1) && first(infos)[:mrsi][:n_fid] == batch[:mrsi][:n_fid]
    @test all(held(at_delivery[i], scan, i) == held(batch, scan, i) > 0 for i in 1:2, scan in (:reference, :mrsi))
    # the plan of the reconstruction can be made at the first repetition
    @test all(MRSI.reconstruction_plan(:online, at_delivery[i]) isa MRSI.ReconstructionPlan for i in 1:2)
    @test last(infos)[:mrsi][:n_rep] == 2
    # one that throws ends the reconstruction before any work
    @test_throws "refused" reconstruct_stream(IOBuffer(bytes); on_info=_ -> error("refused"), on_result=(_...) -> error("work"))
end

@testitem "stream reconstruction: a stop in the second repetition keeps the first" setup = [StreamVariants] begin
    stopped = stream(two_repetitions[1:end-5]; parameters=merge(parameters, Dict(:ended_regularly => false)))
    streamed, calls = delivered(stopped)
    @test streamed == both(stopped)[2]
    @test length(streamed[:mrsi]) == 1
    # the reference scan of the stopped repetition is complete and comes at the end
    @test keys_of(calls) == vcat(per_repetition(1), [(:reference_uncombined, 2), (:reference, 2)])
end

@testitem "stream reconstruction: a readout of a repetition after the next began is left out" setup = [StreamVariants] begin
    second = findfirst(r -> r.repetition == 2, two_repetitions)
    last_adc = findlast(r -> r.type === :mrsi && r.repetition == 1, two_repetitions)
    order = vcat(setdiff(1:second, last_adc), last_adc, second+1:length(two_repetitions))
    bytes = stream(two_repetitions[order])
    streamed, calls, messages = delivered(bytes)
    @test streamed == both(bytes)[2]
    @test any(contains("arrived after repetition 2 began: left out"), messages)
    @test keys_of(calls) == per_repetition(2)
end

@testitem "stream reconstruction: with online=false all of it is reconstructed at the end" setup = [StreamVariants] begin
    bytes = stream(two_repetitions)
    @test ==(both(bytes; online=false)...)
    streamed, calls = delivered(bytes; online=false)
    @test keys_of(calls) == per_repetition(2) && all(value === streamed[key][i] for (key, i, value) in calls)
end

@testitem "stream reconstruction: an error of on_result ends the reconstruction" setup = [StreamVariants] begin
    fail(_...) = error("connection lost")
    @test_throws "connection lost" with_logger(() -> reconstruct_stream(IOBuffer(stream(two_repetitions)); on_result=fail), NullLogger())
end

@testitem "stream reconstruction: a partition whose circles arrive out of order" setup = [StreamVariants] begin
    mrsi = runs(:mrsi)
    first_circle = filter(i -> readouts[i].circle == readouts[mrsi[1]].circle, mrsi)
    second_circle = filter(i -> readouts[i].circle == readouts[mrsi[1]].circle + 1, mrsi)
    order = collect(eachindex(readouts))
    order[vcat(first_circle, second_circle)] = vcat(second_circle, first_circle)
    streamed, batch = both(stream(readouts[order]))
    @test streamed == batch
end

@testitem "stream reconstruction: a stream cut inside a circle" setup = [StreamVariants] begin
    streamed, batch = both(stream(readouts[1:end-5]))
    @test streamed == batch
    # stopped: the only repetition is incomplete and dropped, nothing is left to reconstruct
    stopped = stream(readouts[1:end-5]; parameters=merge(parameters, Dict(:ended_regularly => false)))
    @test_throws r"no repetition holds" with_logger(() -> reconstruct_stream(IOBuffer(stopped)), NullLogger())
end

@testitem "stream reconstruction: a noise readout after the first MRSI readout is not used" setup = [StreamVariants] begin
    noise = runs(:noise)[end]
    order = vcat(setdiff(eachindex(readouts), noise)[1:length(runs(:noise)) + 3], noise,
                 setdiff(eachindex(readouts), noise)[length(runs(:noise)) + 4:end])
    bytes = stream(readouts[order])
    streamed, calls, messages = delivered(bytes)
    @test streamed == both(bytes)[2]
    @test count(contains("noise or prescan readouts after the first"), messages) == 1
    @test streamed != both(stream(readouts))[1]
end

@testitem "stream reconstruction: drift readouts, estimated as they arrive" setup = [StreamVariants] begin
    dwell = 90_000
    drift(i) = MRSI.Readout(; type=:freqdrift, n_samples=50, n_channels=readouts[1].n_channels,
                            data=repeat(ComplexF32.(cis.(2pi * (10 + 3i) .* (0:49) .* dwell ./ 1e9)), 1, readouts[1].n_channels))
    # one drift readout before each group of reference readouts and MRSI circle, as the sequence acquires them
    function drifted(before)
        out = MRSI.Readout[]
        for (i, r) in pairs(readouts)
            before(r, i) && push!(out, drift(length(out)))
            push!(out, r)
        end
        return out
    end
    drift_parameters = merge(parameters, Dict(:freqdrift_dwelltime => dwell))
    with_drift(before) = stream(drifted(before); parameters=drift_parameters)
    bytes = with_drift((r, i) -> r.type === :reference && readouts[i-1].type !== :reference)
    for correction in (:per_circle, :per_TI)
        streamed, batch = both(bytes; frequency_drift_correction=correction)
        @test streamed == batch
        @test streamed[:mrsi] != both(bytes; frequency_drift_correction=nothing)[1][:mrsi]
    end
    # a caller's drift: replaced by the estimate with the correction on, applied as given with it off
    given = (:per_TI, MRSI.FrequencyDrift([1], [50.0]))
    @test both(bytes; frequency_drift_correction=:per_circle, frequency_drift=given) ==
          both(bytes; frequency_drift_correction=:per_circle)
    # the circles before the first drift readout wait for it, also when the stream pauses before it: here the first
    # reference circle and MRSI circle are complete then
    out = drifted((r, i) -> r.type === :reference && r.circle > 1 && readouts[i-1].type !== :reference)
    first_drift = findfirst(r -> r.type === :freqdrift, out)
    @test count(r -> r.type === :mrsi, out[1:first_drift]) >= 12
    late = stream(out; parameters=drift_parameters)
    head = late[1:length(stream(out[1:first_drift-1]; parameters=drift_parameters))-2]
    pipe = Base.BufferStream()
    write(pipe, head)
    task = Threads.@spawn with_logger(() -> reconstruct_stream(pipe; frequency_drift_correction=:per_circle,
                                                               frequency_drift=given), NullLogger())
    sleep(2)
    write(pipe, late[length(head)+1:end])
    close(pipe)
    @test fetch(task) == both(late; frequency_drift_correction=:per_circle)[2]
    streamed, batch = both(bytes; frequency_drift_correction=nothing, frequency_drift=given)
    @test streamed == batch
    @test streamed[:mrsi] != both(bytes; frequency_drift_correction=nothing)[1][:mrsi]
    # a first drift readout after the first MRSI readout
    @test ==(both(with_drift((r, i) -> r.type === :mrsi && r.adc == 1 && r.TI == 1); frequency_drift_correction=:per_circle)...)
end

@testitem "stream reconstruction: the prescan images are made while the stream arrives" setup = [StreamVariants] begin
    # the reference readouts once more, as a prescan on the same grid acquired before everything else
    prescan = [MRSI.Readout(; (f => getfield(r, f) for f in fieldnames(MRSI.Readout) if f !== :type)..., type=:prescan)
               for r in readouts[runs(:reference)]]
    noise = readouts[runs(:noise)]
    with_prescan = vcat(noise, prescan, readouts[length(noise)+1:end])
    prescan_parameters = Dict(:prescan_n_frequency => parameters[:n_frequency], :prescan_n_part => parameters[:n_part],
                              :prescan_n_fid => parameters[:reference_n_fid], :prescan_dwelltime => parameters[:reference_dwelltime])
    streamed, calls = delivered(stream(with_prescan; parameters=merge(parameters, prescan_parameters)))
    @test streamed == both(stream(with_prescan; parameters=merge(parameters, prescan_parameters)))[2]
    @test keys_of(calls) == vcat([(:prescan, 1)], per_repetition(1)) && calls[1][3] === streamed[:prescan][1]

    # a prescan whose circles lack ADCs (parameters that state ten times the FID points its ADCs hold) is left out
    # during the stream as at its end, and warned about once
    short = merge(parameters, prescan_parameters, Dict(:prescan_n_fid => 10 * parameters[:reference_n_fid]))
    bytes = stream(with_prescan; parameters=short)
    messages = Messages()
    streamed = with_logger(() -> reconstruct_stream(IOBuffer(bytes)), messages)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))), NullLogger())
    @test count(startswith("prescan left out"), logged(messages)) == 1
    @test !haskey(streamed, :prescan)

    # without a reference scan the prescan is the coil reference, brought onto the circles of the whole MRSI scan
    no_reference = filter(r -> r.type !== :reference, vcat(noise, prescan, two_repetitions[length(noise)+1:end]))
    @test ==(both(stream(no_reference; parameters=merge(parameters, prescan_parameters)))...)
end

@testitem "stream reconstruction: the provenance has no input file and no replay, as for a stream in memory" setup = [StreamVariants] begin
    bytes, spill = stream(readouts), tempname()
    function record(f)
        path = tempname()
        with_logger(() -> f(path), NullLogger())
        return read(path, String)
    end
    streamed = record(path -> reconstruct_stream(IOBuffer(bytes); spill_file=spill, provenance=path, hash_input=true))
    memory = record(path -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes)); provenance=path, hash_input=true))
    for json in (streamed, memory)
        @test occursin("\"Input\": null", json) && occursin("\"Julia\": null", json)
    end
    @test !occursin(basename(spill), streamed)
end

@testitem "online reconstruction: circles without TI counts are summed by partition and circle" begin
    using MRSITwix
    file = joinpath(pkgdir(MRSI), "test", "data", "test.dat")
    parameters, readouts = MRSITwix.read_measurement(file)
    fields(r) = Dict(f => getfield(r, f) for f in fieldnames(MRSI.Readout))
    # an older build states no TIs, so its circles are judged at the end of the repetition
    unstated = [MRSI.Readout(; merge(fields(r), Dict(:n_TI => 0))...) for r in readouts]
    imaging = findall(r -> r.type in (:mrsi, :reference), unstated)
    reversed = sort(imaging; by=i -> (unstated[i].repetition, unstated[i].partition, -unstated[i].circle, unstated[i].order))
    acquired = copy(unstated)
    for (i, order) in zip(reversed, sort([unstated[i].order for i in imaging]))
        acquired[i] = MRSI.Readout(; merge(fields(unstated[i]), Dict(:order => order))...)
    end
    online(readouts) = reconstruct_online(MRSI.measurement_info(parameters, readouts; filename=file))
    # the file acquires each partition's circles in order, so all three sum alike
    @test online(unstated) == online(readouts)
    @test online(acquired) == online(unstated)
end

@testitem "online reconstruction: incomplete data is reconstructed from what is there, with a warning" setup = [StreamVariants] begin
    info(readouts) = MRSI.measurement_info(parameters, readouts; filename=file)
    with(r; kw...) = MRSI.Readout(; (f => get(kw, f, getfield(r, f)) for f in fieldnames(MRSI.Readout))...)
    quiet(f) = with_logger(f, NullLogger())
    whole = quiet(() -> reconstruct_online(info(readouts)))
    @test_throws ArgumentError reconstruct_online(info(readouts); kspace_window=:blackman)   # before any work

    # a reference circle missing a TI is left out
    c = maximum(r.circle for r in readouts if r.type === :reference && r.n_TI == 2)
    gap = info(filter(r -> !(r.type === :reference && r.circle == c && r.TI == 2), readouts))
    @test_logs (:warn, r"reference repetition 1: 1 circles lack ADCs, left out \(SEG/circle 0/\d\)") match_mode=:any reconstruct_online(gap)
    @test_throws ErrorException quiet(() -> reconstruct_online(gap; strict=true))
    # also when every readout it holds is past the ADCs it needs
    @test_logs (:warn, r"reference repetition 1: 1 circles lack ADCs") match_mode=:any reconstruct_online(
        info(filter(r -> !(r.type === :reference && r.circle == c && r.adc == 1), readouts)))

    # a file holds the averages it acquired; a stream leaves out those its protocol does not state
    second = [with(r; average=2, order=r.order + 10^6, data=2 .* open(io -> MRSI.read_samples(io, r), file))
              for r in readouts if r.type === :mrsi]
    bytes = stream(vcat(readouts, second))
    @test MRSI.read_mrd(IOBuffer(bytes))[:mrsi][:n_averages] == 2
    @test quiet(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))))[:mrsi] != whole[:mrsi]
    result, _, messages = delivered(bytes)
    @test result[:mrsi] == whole[:mrsi]
    @test any(m -> occursin("mrsi: 96 readouts of averages the protocol does not state, left out", m), messages)
    @test_throws r"96 readouts of averages the protocol does not state" quiet(() -> reconstruct_stream(IOBuffer(bytes); strict=true))

    # a repetition without readouts keeps its place, zero-filled, and is not delivered
    third = vcat(readouts, again.(readouts[length(runs(:noise))+1:end], 3))
    streamed, batch = both(stream(third))
    @test streamed == batch && length(batch[:mrsi]) == 3 && iszero(batch[:mrsi][2])
    _, calls, messages = delivered(stream(third))
    @test [i for (key, i, _) in calls if key === :mrsi] == [1, 3]
    @test any(m -> occursin("mrsi: repetitions [2] have no complete circle, zero-filled", m), messages)

    # a stop within the reference scan of a repetition drops all of it, also with strict
    rest = again.(readouts[length(runs(:noise))+1:end])
    stopped = vcat(readouts, rest[1:findfirst(r -> r.type === :reference, rest)])
    stop = merge(parameters, Dict(:ended_regularly => false))
    result, calls, messages = delivered(stream(stopped; parameters=stop); strict=true)
    @test length(result[:mrsi]) == 1 && length(result[:reference]) == 1 && keys_of(calls) == per_repetition(1)
    @test any(m -> occursin("reference repetition 2: the measurement stopped in it, left out", m), messages)
    # density weighted, also a stop after the reference's first complete circle
    k = findfirst(r -> r.type === :reference, rest)
    after_first = vcat(readouts, rest[1:findlast(r -> r.type === :reference && (r.partition, r.circle) == (rest[k].partition, rest[k].circle), rest)])
    streamed, batch = both(stream(after_first; parameters=stop); strict=true, density_weighted=true)
    @test streamed == batch && length(batch[:reference]) == 1
    result, calls, messages = delivered(stream(after_first; parameters=stop); strict=true, density_weighted=true)
    @test keys_of(calls) == per_repetition(1)
    @test any(m -> occursin("reference repetition 2: the measurement stopped in it, left out", m), messages)
    # a stop before the last circle's second TI drops the reference, one after its first readout keeps it
    last_TI = findfirst(r -> r.type === :reference && r.circle == c && r.TI == 2, rest)
    for density_weighted in (false, true), (n, kept) in ((last_TI - 1, false), (last_TI, true))
        bytes = stream(vcat(readouts, rest[1:n]); parameters=stop)
        streamed, batch = both(bytes; strict=true, density_weighted)
        @test streamed == batch && length(batch[:reference]) == 1 + kept && length(batch[:mrsi]) == 1
        _, calls, _ = delivered(bytes; strict=true, density_weighted)
        @test keys_of(calls) == vcat(per_repetition(1), kept ? [(:reference_uncombined, 2), (:reference, 2)] : [])
    end

    # a last repetition whose circles all lack ADCs keeps its place when the measurement ended regularly
    short = vcat(readouts, filter(r -> !(r.type === :mrsi && r.adc == 1), rest))
    streamed, batch = both(stream(short))
    @test streamed == batch && length(batch[:mrsi]) == 2 && iszero(batch[:mrsi][2])
    # also one without any MRSI readout, which strict raises
    no_mrsi = stream(vcat(readouts, filter(r -> r.type !== :mrsi, rest)))
    streamed, batch = both(no_mrsi)
    @test streamed == batch && length(batch[:mrsi]) == 2 && iszero(batch[:mrsi][2]) && length(batch[:reference]) == 2
    @test_throws r"mrsi: repetitions \[2\] have no complete circle" quiet(() -> reconstruct_stream(IOBuffer(no_mrsi); strict=true))

    # a circle one repetition lacks, which a later one holds: seen in a file
    absent = filter(r -> !(r.type === :mrsi && r.repetition == 1 && r.circle == 3), two_repetitions)
    @test_logs (:warn, "mrsi repetition 1: circles not acquired, continuing without them: SEG 0: [3]") match_mode=:any reconstruct_online(MRSI.read_mrd(IOBuffer(stream(absent))))

    # a cylindrical acquisition (8 circles on each of 3 partitions) stopped once it holds the spherical layout's 2, 8 and
    # 2: kept, its absent circles a warning, also with strict
    cylinder(rs) = vcat(filter(r -> r.type !== :mrsi, rs), [with(r; partition=p) for p in -1:1 for r in rs if r.type === :mrsi])
    cut = filter(r -> !(r.type === :mrsi && r.partition == 1 && r.circle > 2), cylinder(rest))
    bytes = stream(vcat(cylinder(readouts), cut); parameters=merge(stop, Dict(:n_part => 3)))
    streamed, batch = both(bytes; strict=true)
    @test streamed == batch && length(batch[:mrsi]) == 2
    _, _, messages = delivered(bytes; strict=true)
    @test any(m -> occursin("mrsi repetition 2: circles not acquired, continuing without them: SEG 1: [3, 4, 5, 6, 7, 8]", m), messages)
end
