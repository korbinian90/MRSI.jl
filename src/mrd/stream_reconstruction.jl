"""
    reconstruct_stream(io; spill_file=tempname(), on_info=Returns(nothing), on_result=nothing, collect=true, kw...)

Reconstruct an MRD stream (docs/acquisition_schema.md) while it arrives, with the options of `reconstruct_online`, and
return what `reconstruct_online(read_mrd(io; kw...); kw...)` returns: both feed the same readouts to one
`Reconstruction`. `on_result(key, i, value)` gets each value of the result once it is final: the prescan images at the
first readout after the noise and prescan readouts, each repetition when the next one begins, the last at the end.
`on_info(info)` gets the `MeasurementInfo` before the first work, when a scan or a repetition begins and at the end:
the latest one holds all readouts of the repetitions delivered so far.
With `collect=false` a repetition is released once `on_result` took it, and the result is empty.
The samples are kept in `spill_file`, which is removed at the end. With `online=false` the radii come from the headers
of the whole measurement, so all of it is reconstructed at the end.
"""
function reconstruct_stream(io::IO; spill_file=tempname(), on_info=Returns(nothing), on_result=nothing, collect=true,
                            provenance=nothing, hash_input=false, kw...)
    collect || check_needs_no_result(; provenance, kw...)
    r, setup = nothing, nothing
    # the radii of the headers of the whole measurement: without `online` or with `effective_area`
    online = first(renamed_options(get(kw, :online, true), kw)) && !get(kw, :effective_area, false)
    unexpected = Dict{Symbol,Int}()
    try
        parameters, readouts = open(spill_file, "w+") do spill
            read_stream(io; spill, on_readout=function (readouts, _, parameters)
                h = readouts[end]
                # a stream judges a circle by its protocol's averages, so further ones are left out
                if !expected(h, parameters)
                    unexpected[h.type] = get(unexpected, h.type, 0) + 1
                    return
                end
                if isnothing(r)
                    (h.type in (:noise, :prescan) || !online) && return
                    flush(spill)
                    # its warnings come again with the info of the whole measurement
                    info = quietly(() -> early_info(parameters, filter(h -> expected(h, parameters), readouts);
                                                    filename=spill_file, kw...))
                    on_info(info)
                    r, setup = start_online(info; on_result, collect, reference_pending=true, kw...)
                end
                h.type in (:noise, :prescan) && return # late: not used, as `measurement_info` warns
                flush(spill) # the work reads the samples
                # the first readout of a scan or a repetition: the repetitions before it are complete
                if !haskey(r.info.scanInfos, h.type) || h.repetition > r.repetition
                    info = so_far(r.info, parameters, readouts)
                    on_info(info)
                    update!(r, info)
                end
                push!(r, h)
            end)
        end
        for (scan, n) in unexpected
            message = "$scan: $n readouts of averages the protocol does not state, left out"
            get(kw, :strict, false) ? error(message) : @warn(message)
        end
        final = measurement_info(parameters, filter(h -> expected(h, parameters), readouts); filename=spill_file, kw...)
        on_info(final)
        isnothing(r) && return reconstruct_online(final; on_result, collect, provenance, hash_input, kw...)
        quietly() do
            override_larmor_frequency!(final, get(kw, :larmor_frequency, nothing))
            override_nucleus!(final, get(kw, :gyromagnetic_ratio, :auto), get(kw, :n_fid, nothing))
        end
        update!(r, final)
        return finish_online!(r, setup, final; provenance, hash_input)
    finally
        isnothing(r) || stop!(r)
        rm(spill_file; force=true)
    end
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

expected(h, parameters) = !(h.type in (:mrsi, :reference) && h.average > max(get(parameters, :n_averages, 1), 1))

# The measurement as far as it arrived, on the parameters of the setup: a new info, as the work may read the one before
function so_far(info, parameters, readouts)
    scans = copy(info.scanInfos)
    for type in (:mrsi, :reference, :freqdrift)
        any(r -> r.type === type && expected(r, parameters), readouts) || continue
        haskey(info.scanInfos, type) ||
            (scans[type] = scan_info(info[:mrsi].general, parameters, type, filter(h -> expected(h, parameters), readouts)); continue)
        # the scan as the setup left it (such as a stated n_fid), with the headers so far; its layout is reported once
        before = info[type]
        headers = filter(r -> r.type === type && expected(r, parameters), readouts)
        so_far = Dict{Symbol,Any}(:headers => headers, :n_rep => last(headers).repetition)
        scans[type] = ScanInfo(before.general, merge(before.individual, so_far), before.layout_reported)
    end
    return MeasurementInfo(scans)
end

quietly(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
