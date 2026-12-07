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
    function with_drift(before)
        out = MRSI.Readout[]
        for (i, r) in pairs(readouts)
            before(r, i) && push!(out, drift(length(out)))
            push!(out, r)
        end
        return stream(out; parameters=merge(parameters, Dict(:freqdrift_dwelltime => dwell)))
    end
    bytes = with_drift((r, i) -> r.type === :reference && readouts[i-1].type !== :reference)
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
    late = with_drift((r, i) -> r.type === :mrsi && r.adc == 1 && r.TI == 1)
    streamed, batch, early = both(late; frequency_drift_correction=:per_circle)
    @test streamed == batch
    @test occursin("computed [channel_mixing_matrix]", early) && occursin("MRSI repetitions []", early)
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
