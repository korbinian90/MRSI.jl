# Names kept for one release, each with a deprecation warning.

export reconstruct_like_ICE

const OLD_SCAN_TYPES = Dict(:ONLINE => :mrsi, :PATREFSCAN => :reference, :PATREFANDIMASCAN => :prescan,
                            :NOISADJSCAN => :noise, :PHASCOR => :freqdrift)
const OLD_RESULT_KEYS = Dict(:mrsi => :ONLINE, :reference => :PATREFSCAN, :reference_uncombined => :PATREFSCAN_UNCOMBINED,
                             :prescan => :PATREFANDIMASCAN)

# The scan type an old scan symbol is now called, `nothing` for any other key
function renamed_scan_type(key::Symbol)
    scan = get(OLD_SCAN_TYPES, key, nothing)
    isnothing(scan) || Base.depwarn("the scan type $(repr(key)) is deprecated, use $(repr(scan))", :renamed_scan_type)
    return scan
end

# The scans of a `MeasurementInfo` under their current names
function renamed_scan_types(scans)
    any(in(keys(OLD_SCAN_TYPES)), keys(scans)) || return scans
    return Dict{Symbol,valtype(scans)}(something(renamed_scan_type(k), k) => v for (k, v) in scans)
end

function renamed_reference(reference)
    reference === :first_navigators || return reference
    Base.depwarn("frequency_drift_reference=:first_navigators is deprecated, use :first_freqdrift_readouts", :renamed_reference)
    return :first_freqdrift_readouts
end

function renamed_mode(mode)
    mode === :ice || return mode
    Base.depwarn("do_hamming_filter_z=:ice is deprecated, use :online", :renamed_mode)
    return :online
end

renamed_pipeline(pipeline::Symbol) = pipeline === :ice ? (Base.depwarn("the pipeline :ice is deprecated, use :online", :renamed_pipeline); :online) : pipeline

# `kw` with the old option names and values replaced by the current ones. Keyword pairs in, keyword pairs out:
# callers splat the result as keywords and iterate it as pairs.
function renamed_options(kw)
    old_online = haskey(kw, :ice)
    old_mode = get(kw, :do_hamming_filter_z, nothing) === :ice
    old_reference = get(kw, :frequency_drift_reference, nothing) === :first_navigators
    (old_online || old_mode || old_reference) || return kw
    options = Dict{Symbol,Any}(kw)
    if old_online
        Base.depwarn("the keyword `ice` is deprecated, use `online`", :renamed_options)
        haskey(options, :online) && throw(ArgumentError("both `ice` and `online` are given"))
        options[:online] = pop!(options, :ice)
    end
    haskey(options, :do_hamming_filter_z) && (options[:do_hamming_filter_z] = renamed_mode(options[:do_hamming_filter_z]))
    old_reference && (options[:frequency_drift_reference] = renamed_reference(options[:frequency_drift_reference]))
    return pairs((; options...))
end

# The same for a function with an explicit `online` keyword: its value, and the rest of `kw`
function renamed_options(online, kw)
    haskey(kw, :ice) || return online, renamed_options(kw)
    Base.depwarn("the keyword `ice` is deprecated, use `online`", :renamed_options)
    return kw[:ice], renamed_options(pairs(Base.structdiff((; kw...), (; ice=nothing))))
end

# For a function whose only other keywords are its own
function renamed_online(online, kw)
    online, rest = renamed_options(online, kw)
    isempty(rest) || throw(ArgumentError("unsupported keyword argument(s): $(join(keys(rest), ", "))"))
    return online
end

"""
    reconstruct_like_ICE(scan_info_or_file; ice=true, kw...)

Now `reconstruct_online` (keyword `online`). Returns the scans under their former keys `:ONLINE`, `:PATREFSCAN`,
`:PATREFSCAN_UNCOMBINED` and `:PATREFANDIMASCAN`.
"""
function reconstruct_like_ICE(args...; kw...)
    Base.depwarn("`reconstruct_like_ICE` is deprecated, use `reconstruct_online`, which names the scans " *
                 ":mrsi, :reference, :reference_uncombined and :prescan", :reconstruct_like_ICE)
    result = reconstruct_online(args...; kw...)
    return Dict{Symbol,Any}(get(OLD_RESULT_KEYS, k, k) => v for (k, v) in result)
end
