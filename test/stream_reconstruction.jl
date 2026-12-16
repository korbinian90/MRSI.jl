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

    # The stream reconstruction and its batch reconstruction, and what the stream reconstruction did while the
    # stream arrived (its debug message)
    function both(bytes; kw...)
        messages = Messages()
        streamed = with_logger(() -> reconstruct_stream(IOBuffer(bytes); kw...), messages)
        early = only(m for m in logged(messages) if startswith(m, "Stream reconstruction: done"))
        batch = with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes); kw...); kw...), NullLogger())
        return streamed, batch, early
    end

    # The readouts after the noise once more as repetition `rep`, its MRSI samples multiplied by `rep`
    function again(r, rep=2)
        data = r.type === :mrsi ? rep .* open(io -> MRSI.read_samples(io, r), file) : r.data
        return MRSI.Readout(; (f => getfield(r, f) for f in fieldnames(MRSI.Readout) if f ∉ (:repetition, :data))...,
                            repetition=rep, data)
    end
    acquired = readouts[length(runs(:noise))+1:end]
    two_repetitions = vcat(readouts, again.(acquired))
    # The stream reconstruction, the values it handed to `on_result` as (key, i, value), its debug message and its log
    function delivered(bytes; kw...)
        calls, messages = [], Messages()
        result = with_logger(() -> reconstruct_stream(IOBuffer(bytes); on_result=(c...) -> push!(calls, c), kw...), messages)
        early = only(m for m in logged(messages) if startswith(m, "Stream reconstruction: done"))
        return result, calls, early, logged(messages)
    end
    keys_of(calls) = [(key, i) for (key, i, _) in calls]
    per_repetition(n) = [(key, i) for i in 1:n for key in (:reference_uncombined, :reference, :mrsi)]
end

@testitem "stream reconstruction: the MRSI circles are added while the stream arrives" setup = [StreamVariants] begin
    streamed, batch, early = both(stream(readouts))
    @test streamed == batch
    @test occursin("MRSI repetitions [1]", early)
    @test streamed[:mrsi] == reconstruct_online(MRSITwix.read_scan_info(file))[:mrsi]
end

@testitem "stream reconstruction: circles are added before the stream ends" setup = [StreamVariants] begin
    bytes, pipe, messages, spill = stream(readouts), Base.BufferStream(), Messages(), tempname()
    write(pipe, bytes[1:end-2]) # all but the close message
    task = Threads.@spawn with_logger(() -> reconstruct_stream(pipe; spill_file=spill), messages)
    @test timedwait(() -> any(startswith("Stream reconstruction: added"), logged(messages)), 300) === :ok
    write(pipe, bytes[end-1:end])
    close(pipe)
    @test fetch(task) == both(bytes)[2]
    @test !isfile(spill)
end

@testitem "stream reconstruction: a partition whose circles arrive out of order is added at the end" setup = [StreamVariants] begin
    mrsi = runs(:mrsi)
    first_circle = filter(i -> readouts[i].circle == readouts[mrsi[1]].circle, mrsi)
    second_circle = filter(i -> readouts[i].circle == readouts[mrsi[1]].circle + 1, mrsi)
    order = collect(eachindex(readouts))
    order[vcat(first_circle, second_circle)] = vcat(second_circle, first_circle)
    streamed, batch, early = both(stream(readouts[order]))
    @test streamed == batch
    @test occursin("MRSI repetitions []", early)
end

@testitem "stream reconstruction: a stream cut inside a circle" setup = [StreamVariants] begin
    streamed, batch, early = both(stream(readouts[1:end-5]))
    @test streamed == batch
    @test occursin("MRSI repetitions [1]", early)
    # stopped: the only repetition is incomplete and dropped, nothing is left to reconstruct
    stopped = stream(readouts[1:end-5]; parameters=merge(parameters, Dict(:ended_regularly => false)))
    @test_throws r"no repetition holds" with_logger(() -> reconstruct_stream(IOBuffer(stopped)), NullLogger())
end

@testitem "stream reconstruction: a noise readout after the start leaves the work to the end" setup = [StreamVariants] begin
    noise = runs(:noise)[end]
    order = vcat(setdiff(eachindex(readouts), noise)[1:length(runs(:noise)) + 3], noise,
                 setdiff(eachindex(readouts), noise)[length(runs(:noise)) + 4:end])
    streamed, batch, early = both(stream(readouts[order]))
    @test streamed == batch
    @test occursin("computed [], prescan images false, MRSI repetitions []", early)
end

@testitem "stream reconstruction: drift readouts, estimated as they arrive" setup = [StreamVariants] begin
    dwell = 90_000
    drift(i) = MRSI.Readout(; type=:freqdrift, n_samples=50, n_channels=readouts[1].n_channels,
                            data=repeat(ComplexF32.(cis.(2pi * (10 + 3i) .* (0:49) .* dwell ./ 1e9)), 1, readouts[1].n_channels))
    # one drift readout before each group of reference readouts and MRSI circle, as the sequence acquires them
    function with_drift(before, source=readouts)
        out = MRSI.Readout[]
        for (i, r) in pairs(source)
            before(r, get(source, i - 1, r)) && push!(out, drift(length(out)))
            push!(out, r)
        end
        return stream(out; parameters=merge(parameters, Dict(:freqdrift_dwelltime => dwell)))
    end
    before_reference(r, previous) = r.type === :reference && previous.type !== :reference
    before_circle(r, _) = r.type === :mrsi && r.adc == 1 && r.TI == 1
    bytes = with_drift(before_reference)
    for correction in (:per_circle, :per_TI)
        streamed, batch, early = both(bytes; frequency_drift_correction=correction)
        @test streamed == batch
        @test occursin("computed [channel_mixing_matrix, frequency_drift]", early) && occursin("MRSI repetitions [1]", early)
        @test streamed[:mrsi] != both(bytes; frequency_drift_correction=nothing)[1][:mrsi]
    end
    # a caller's drift: replaced by the estimate with the correction on, applied as given with it off
    given = (:per_TI, MRSI.FrequencyDrift([1], [50.0]))
    @test both(bytes; frequency_drift_correction=:per_circle, frequency_drift=given)[1:2] ==
          both(bytes; frequency_drift_correction=:per_circle)[1:2]
    streamed, batch, early = both(bytes; frequency_drift_correction=nothing, frequency_drift=given)
    @test streamed == batch
    @test occursin("computed [channel_mixing_matrix]", early) && occursin("MRSI repetitions [1]", early)
    @test streamed[:mrsi] != both(bytes; frequency_drift_correction=nothing)[1][:mrsi]
    # a first drift readout after the start of the work: the circles are added at the end
    late = with_drift(before_circle)
    streamed, batch, early = both(late; frequency_drift_correction=:per_circle)
    @test streamed == batch
    @test occursin("computed [channel_mixing_matrix]", early) && occursin("MRSI repetitions []", early)

    # two repetitions: the first is finished with the drift readouts before it, and with a first drift readout after
    # the start of the work it is left to the end
    corrected(bytes) = with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes)); frequency_drift_correction=:per_circle),
                               NullLogger())
    bytes = with_drift(before_reference, two_repetitions)
    streamed, calls, early = delivered(bytes; frequency_drift_correction=:per_circle)
    @test streamed == corrected(bytes)
    @test occursin("computed [channel_mixing_matrix, frequency_drift], prescan images false, MRSI repetitions [2], finished repetitions [1]", early)
    late = with_drift(before_circle, two_repetitions)
    streamed, calls, early, messages = delivered(late; frequency_drift_correction=:per_circle)
    @test streamed == corrected(late)
    @test occursin("finished repetitions []", early) && keys_of(calls) == per_repetition(2)
    @test !any(contains("was delivered during the stream"), messages)
end

@testitem "stream reconstruction: the prescan images are made while the stream arrives" setup = [StreamVariants] begin
    # the reference readouts once more, as a prescan on the same grid acquired before everything else
    prescan = [MRSI.Readout(; (f => getfield(r, f) for f in fieldnames(MRSI.Readout) if f !== :type)..., type=:prescan)
               for r in readouts[runs(:reference)]]
    noise = readouts[runs(:noise)]
    with_prescan = vcat(noise, prescan, readouts[length(noise)+1:end])
    prescan_parameters = Dict(:prescan_n_frequency => parameters[:n_frequency], :prescan_n_part => parameters[:n_part],
                              :prescan_n_fid => parameters[:reference_n_fid], :prescan_dwelltime => parameters[:reference_dwelltime])
    streamed, batch, early = both(stream(with_prescan; parameters=merge(parameters, prescan_parameters)))
    @test streamed == batch
    @test haskey(streamed, :prescan)
    @test occursin("prescan images true", early) && occursin("MRSI repetitions [1]", early)
    streamed, calls = delivered(stream(with_prescan; parameters=merge(parameters, prescan_parameters)))
    @test keys_of(calls) == vcat([(:prescan, 1)], per_repetition(1)) && calls[1][3] === streamed[:prescan][1]

    # a prescan whose circles lack ADCs (parameters that state ten times the FID points its ADCs hold) is left out
    # during the stream as at its end, and warned about once
    short = merge(parameters, prescan_parameters, Dict(:prescan_n_fid => 10 * parameters[:reference_n_fid]))
    bytes = stream(with_prescan; parameters=short)
    messages = Messages()
    streamed = with_logger(() -> reconstruct_stream(IOBuffer(bytes)), messages)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))), NullLogger())
    @test count(startswith("prescan left out"), logged(messages)) == 1
    early = only(m for m in logged(messages) if startswith(m, "Stream reconstruction: done"))
    @test occursin("prescan images false", early) && occursin("MRSI repetitions [1]", early)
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

@testitem "stream reconstruction: each repetition is reconstructed and delivered when the next one begins" setup = [StreamVariants] begin
    bytes = stream(two_repetitions)
    streamed, calls, early = delivered(bytes)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))), NullLogger())
    @test length(streamed[:mrsi]) == 2 && streamed[:mrsi][1] != streamed[:mrsi][2]
    @test occursin("MRSI repetitions [2], finished repetitions [1]", early)
    # every value of the result once, repetition by repetition, and the result holds the values delivered
    @test keys_of(calls) == per_repetition(2)
    @test all(value === streamed[key][i] for (key, i, value) in calls)

    # a caller's Larmor frequency, which the info of a repetition does not hold: the repetitions are left to the end
    larmor = parameters[:larmor_frequency] + 1000
    streamed_larmor, calls, early, messages = delivered(bytes; larmor_frequency=larmor)
    @test streamed_larmor == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes)); larmor_frequency=larmor), NullLogger())
    @test occursin("finished repetitions []", early) && !any(contains("was delivered during the stream"), messages)

    # the first repetition is delivered before the stream ends
    pipe, first_delivered = Base.BufferStream(), Threads.Atomic{Bool}(false)
    write(pipe, bytes[1:end-2]) # all but the close message
    on_result(key, i, _) = (key, i) == (:mrsi, 1) && (first_delivered[] = true)
    task = Threads.@spawn with_logger(() -> reconstruct_stream(pipe; on_result), NullLogger())
    @test timedwait(() -> first_delivered[], 300) === :ok
    write(pipe, bytes[end-1:end])
    close(pipe)
    @test fetch(task) == streamed
end

@testitem "stream reconstruction: a stop in the second repetition keeps the first, delivered when the second began" setup = [StreamVariants] begin
    stopped = stream(two_repetitions[1:end-5]; parameters=merge(parameters, Dict(:ended_regularly => false)))
    streamed, calls, early = delivered(stopped)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(stopped))), NullLogger())
    @test length(streamed[:mrsi]) == 1
    @test occursin("finished repetitions [1]", early)
    # the reference of the stopped repetition comes at the end
    @test keys_of(calls) == vcat(per_repetition(1), [(:reference_uncombined, 2), (:reference, 2)])
end

@testitem "stream reconstruction: a readout of a repetition after the next began" setup = [StreamVariants] begin
    second = findfirst(r -> r.repetition == 2, two_repetitions)
    after_second(i) = stream(two_repetitions[vcat(setdiff(1:second, i), i, second+1:length(two_repetitions))])
    # the last ADC of its last circle: the circle is incomplete when the next repetition begins, and the repetition is
    # left to the end
    bytes = after_second(findlast(r -> r.type === :mrsi && r.repetition == 1, two_repetitions))
    streamed, calls, early, messages = delivered(bytes)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))), NullLogger())
    @test occursin("finished repetitions []", early)
    @test keys_of(calls) == per_repetition(2)
    @test !any(contains("was delivered during the stream"), messages)

    # a noise readout: the first repetition was delivered with the noise before it, and the result differs from it
    bytes = after_second(length(runs(:noise)))
    streamed, calls, early, messages = delivered(bytes)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))), NullLogger())
    @test occursin("finished repetitions []", early)
    @test keys_of(calls) == per_repetition(2)
    @test any(==("Stream reconstruction: mrsi 1 was delivered during the stream, and the end of the stream changed it"), messages)
    @test calls[3][1:2] == (:mrsi, 1) && calls[3][3] != streamed[:mrsi][1]

    # a circle of the first repetition after the third began: the second, finished without it, is not taken either
    three = vcat(two_repetitions, again.(acquired, 3))
    third = findfirst(r -> r.repetition == 3, three)
    circle = [i for (i, r) in pairs(three) if r.type === :mrsi && r.repetition == 1 && r.circle == 1]
    bytes = stream(three[vcat(setdiff(1:third, circle), circle, third+1:length(three))])
    streamed, calls, early = delivered(bytes)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))), NullLogger())
    @test occursin("MRSI repetitions [3], finished repetitions []", early)
    # the second during the stream, the first at the end
    @test keys_of(calls) == per_repetition(3)[[4:6; 1:3; 7:9]]
end

@testitem "stream reconstruction: a repetition without reference readouts" setup = [StreamVariants] begin
    three = vcat(two_repetitions, again.(acquired, 3))
    bytes = stream(filter(r -> r.type !== :reference || r.repetition != 2, three))
    streamed, calls, early = delivered(bytes; combine=false)
    batch = with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes)); combine=false), NullLogger())
    @test isequal(streamed, batch)
    @test length(streamed[:reference]) == length(streamed[:mrsi]) == 3
    @test occursin("finished repetitions [1]", early)
    # the second without reference during the stream, its reference at the end, where it is not taken
    @test keys_of(calls) == per_repetition(3)[[1:3; 6; 4:5; 7:9]]
end

@testitem "stream reconstruction: a failing on_result" setup = [StreamVariants] begin
    bytes = stream(two_repetitions)
    calls, failed = [], Ref(false)
    on_result(c...) = failed[] ? push!(calls, c) : (failed[] = true; error("closed"))
    messages = Messages()
    streamed = with_logger(() -> reconstruct_stream(IOBuffer(bytes); on_result), messages)
    @test any(startswith("Stream reconstruction: on_result failed"), logged(messages))
    # the rest is delivered at the end, once each
    @test sort(keys_of(calls)) == sort(per_repetition(2))
    @test_throws "closed" with_logger(() -> reconstruct_stream(IOBuffer(bytes); on_result=(_...) -> error("closed")), NullLogger())

    # a failed call with a value that a noise readout after the second repetition began changes: warned about, and
    # the value of the result delivered at the end
    second, noise = findfirst(r -> r.repetition == 2, two_repetitions), length(runs(:noise))
    bytes = stream(two_repetitions[vcat(setdiff(1:second, noise), noise, second+1:length(two_repetitions))])
    calls, messages = [], Messages()
    fails_first(c...) = (push!(calls, c); length(calls) == 1 && error("closed"))
    streamed = with_logger(() -> reconstruct_stream(IOBuffer(bytes); on_result=fails_first), messages)
    @test any(==("Stream reconstruction: reference_uncombined 1 was delivered during the stream, and the end of the stream changed it"),
              logged(messages))
    @test keys_of(calls) == vcat([(:reference_uncombined, 1)], per_repetition(2))
    @test calls[1][3] != streamed[:reference_uncombined][1] && calls[2][3] === streamed[:reference_uncombined][1]
end

@testitem "stream reconstruction: another nucleus is reconstructed as reconstruct_deuterium, repetition by repetition" setup = [StreamVariants] begin
    # test.dat as a 2H measurement: the Larmor frequency of 2H at its field
    two_h = Dict{Symbol,Any}(:larmor_frequency => round(Int, parameters[:larmor_frequency] * 6.536 / MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI))
    for (protocol, kw) in ((two_h, (;)), (two_h, (; zero_fill=true)), (two_h, (; n_fid=100)),
                           (merge(two_h, Dict(:protocol_n_circles => 9, :density_selection => 0)), (;)))
        bytes = stream(two_repetitions; parameters=merge(parameters, protocol))
        streamed, calls, early = delivered(bytes; kw...)
        batch = with_logger(() -> reconstruct_deuterium(MRSI.read_mrd(IOBuffer(bytes)); kw...), NullLogger())
        @test streamed == batch
        @test collect(keys(streamed)) == [:mrsi] && length(streamed[:mrsi]) == 2 && streamed[:mrsi][1] != streamed[:mrsi][2]
        @test occursin("finished repetitions [1]", early)
        @test keys_of(calls) == [(:mrsi, 1), (:mrsi, 2)]
        @test all(value === streamed[key][i] for (key, i, value) in calls)
    end
end

@testitem "stream reconstruction: a build without TI counts, whose next repetition shows a TI the first lacks" setup = [StreamVariants] begin
    # an older build leaves n_TI unset; in the first repetition one circle of two TIs carries its second TI's readouts
    # as more of the first, so the first repetition alone counts the circle complete and the whole measurement does not
    with(r; kw...) = MRSI.Readout(; (f => getfield(r, f) for f in fieldnames(MRSI.Readout) if !haskey(kw, f))..., kw...)
    circle = first(r.circle for r in readouts if r.type === :mrsi && r.n_TI == 2)
    n_first = count(r -> r.type === :mrsi && r.circle == circle && r.TI == 1, readouts)
    function old(r)
        r = with(r; n_TI=0)
        r.type === :mrsi && r.repetition == 1 && r.circle == circle && r.TI == 2 ? with(r; TI=1, adc=r.adc + n_first) : r
    end
    bytes = stream(old.(two_repetitions))
    streamed, calls, early, messages = delivered(bytes)
    @test streamed == with_logger(() -> reconstruct_online(MRSI.read_mrd(IOBuffer(bytes))), NullLogger())
    @test occursin("MRSI repetitions [], finished repetitions []", early)
    @test keys_of(calls) == per_repetition(2)
    @test any(==("Stream reconstruction: mrsi 1 was delivered during the stream, and the end of the stream changed it"), messages)
end

@testitem "stream reconstruction: no call of on_result starts after the reconstruction failed" setup = [StreamVariants] begin
    bytes, pipe = stream(two_repetitions), Base.BufferStream()
    calls, started = [], Threads.Atomic{Bool}(false)
    function slow_first(c...)
        push!(calls, c)
        started[] = true
        length(calls) == 1 && sleep(2)
    end
    write(pipe, bytes[1:end-100])
    task = Threads.@spawn with_logger(() -> reconstruct_stream(pipe; on_result=slow_first), NullLogger())
    @test timedwait(() -> started[], 300) === :ok
    write(pipe, bytes[end-99:end-10]) # the stream ends inside its last message
    close(pipe)
    @test_throws TaskFailedException fetch(task)
    @test keys_of(calls) == [(:reference_uncombined, 1)]
end
