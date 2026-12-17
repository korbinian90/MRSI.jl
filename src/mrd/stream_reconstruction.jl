"""
    reconstruct_stream(io; spill_file=tempname(), on_result=nothing, kw...)

Reconstruct an MRD stream (docs/acquisition_schema.md) while it arrives, with the options of `reconstruct_online`, and
return what `reconstruct_online(read_mrd(io; kw...); kw...)` returns: both feed the same readouts to one
`Reconstruction`. `on_result(key, i, value)` gets each value of the result once it is final: the prescan images at the
first readout after the noise and prescan readouts, each repetition when the next one begins, the last at the end.
The samples are kept in `spill_file`, which is removed at the end.
"""
function reconstruct_stream(io::IO; spill_file=tempname(), on_result=nothing, provenance=nothing, hash_input=false, kw...)
    r, setup, info = nothing, nothing, nothing
    try
        parameters, readouts = open(spill_file, "w+") do spill
            read_stream(io; spill, on_readout=function (readouts, _, parameters)
                h = readouts[end]
                if isnothing(r)
                    h.type in (:noise, :prescan) && return
                    flush(spill)
                    # its warnings come again with the info of the whole measurement
                    info = quietly(() -> early_info(parameters, readouts; filename=spill_file, kw...))
                    r, setup = start_online(info; on_result, reference_pending=true, kw...)
                end
                # the first readout of a scan
                haskey(info.scanInfos, h.type) ||
                    (info.scanInfos[h.type] = scan_info(info[:mrsi].general, parameters, h.type, Readout[]))
                flush(spill) # the work reads the samples
                push!(r, h)
            end)
        end
        final = measurement_info(parameters, readouts; filename=spill_file, kw...)
        quietly(() -> override_larmor_frequency!(final, get(kw, :larmor_frequency, nothing)))
        isnothing(r) && return reconstruct_online(final; provenance, hash_input, kw...)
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

quietly(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
