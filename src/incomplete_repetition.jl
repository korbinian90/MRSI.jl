# A measurement that stops inside a repetition (cut file, user stop, failure), handled as the online
# reconstruction does it: a circle the acquisition did not finish stays out of the volume, and
# a last repetition that lacks circles of the protocol's spherical layout is zero-filled with a
# warning after a regular acquisition end, and dropped after a stop or failure.

# Partition slots and the circles each holds in the protocol's spherical layout. A density-weighted
# protocol enumerates the partitions over as many slots as it has circles.
function protocol_layout(info)
    n_circles = something(info[:protocol_n_circles], 0)
    n_circles > 0 || (n_circles = max_n_circles(info))
    n_slots = n_circles == max_n_circles(info) ? info[:n_part] : n_circles
    return n_slots, vcat(calculate_n_circles_per_part(n_slots, n_circles))[1:n_slots]
end

# The ADCs each TI and average of the circle of readout `h` needs
adcs_needed(h, info, n_TI) = cld(info[:n_fid] * get_n_points_on_circle(h, info[:oversampling_factor]) ÷ n_TI, h[:n_adc_points])

# The ADCs of each circle of `info`, keyed (repetition, partition slot, circle): `adcs[k]` present per [TI, average],
# `n_TI(k)` its TIs, `needed(k)` the ADCs each TI and average needs, `complete(k)` whether it holds them
function circle_adcs(info::ScanInfo, n_slots, n_ave)
    headers = info[:headers]
    n_TI_max = max(maximum(h -> h[:TI], headers), maximum(h -> h[:n_TI], headers))
    key(h) = (h[:REP], h[:SEG] + n_slots ÷ 2 + 1, h[:circle])

    first_header = Dict{NTuple{3,Int},Readout}()
    adcs = Dict{NTuple{3,Int},Matrix{Int}}()
    for h in headers
        k = key(h)
        haskey(adcs, k) || (adcs[k] = zeros(Int, n_TI_max, n_ave); first_header[k] = h)
        adcs[k][h[:TI], h[:ave]] += 1
    end
    acquired = acquired_TIs(headers)
    function n_TI(k)
        declared = first_header[k][:n_TI]
        return declared > 0 ? declared : acquired[(first_header[k][:SEG], k[3])]
    end
    needed(k) = adcs_needed(first_header[k], info, n_TI(k))
    complete(k) = all(>=(needed(k)), adcs[k][1:n_TI(k), :])
    return (; key, adcs, n_TI, needed, complete)
end

# The TIs of a circle are in its headers; older builds leave them out, then the most any repetition acquired count,
# keyed (partition, circle)
function acquired_TIs(headers)
    acquired = Dict{NTuple{2,Int},Int}()
    for h in headers
        k = (h[:SEG], h[:circle])
        acquired[k] = max(get(acquired, k, 0), h[:TI])
    end
    return acquired
end

"""
    incomplete_circles_problem(info::ScanInfo)

How many circles of a scan lack ADCs for the FID points its parameters state, as text, or `nothing` when none does.
"""
function incomplete_circles_problem(info::ScanInfo)
    headers = info[:headers]
    isempty(headers) && return nothing
    (; adcs, n_TI, needed, complete) = circle_adcs(info, info[:n_part], maximum(h -> h[:ave], headers))
    short = sort!([k for k in keys(adcs) if !complete(k)])
    isempty(short) && return nothing
    k = first(short)
    return "$(length(short)) of its $(length(adcs)) circles lack ADCs " *
           "(the first has $(minimum(adcs[k][1:n_TI(k), :])) of the $(needed(k)) it needs)"
end

"""
    descriptions = apply_incomplete_repetition!(info::ScanInfo; strict=false)

Leave the circles whose ADCs are not all in the headers out of `info[:headers]`, in every
repetition. If the last repetition lacks circles of the protocol's spherical layout, it is
dropped when the measurement did not end regularly (`info[:ended_regularly]`), and otherwise kept,
so that its missing circles reconstruct
as zeros. A circle that no earlier repetition completed does not count as missing. All of it
is warned about, with the number of complete circles; `strict=true` raises instead of
leaving circles out or zero-filling, except for the last repetition after a stop.
Returns what was done, for the provenance record.
"""
function apply_incomplete_repetition!(info::ScanInfo; strict=false)
    headers = info[:headers]
    isempty(headers) && return String[]
    ended = get(info.general, :ended_regularly, true)
    type = first(headers).type
    n_slots, layout = protocol_layout(info)
    n_ave = max(maximum(h -> h[:ave], headers), haskey(info, :n_averages) ? info[:n_averages] : 1)
    report(message) = strict ? error(message) : @warn(message)
    (; key, adcs, n_TI, needed, complete) = circle_adcs(info, n_slots, n_ave)

    descriptions = String[]
    label(k) = "$(k[2] - n_slots ÷ 2 - 1)/$(k[3]) ($(minimum(adcs[k][1:n_TI(k), :]))/$(needed(k)) ADCs)"
    left_out = sort!([k for k in keys(adcs) if !complete(k)])
    last_rep = headers[end][:REP]
    for rep in unique(first.(left_out))
        circles = filter(k -> k[1] == rep, left_out)
        listed = join(label.(circles[1:min(end, 10)]), ", ") * (length(circles) > 10 ? ", ..." : "")
        push!(descriptions, "repetition $rep: $(length(circles)) incomplete circles left out")
        message = "$type repetition $rep leaves out $(length(circles)) incomplete circles, as SEG/circle (ADCs present/needed): $listed"
        # the circles a stop cut short are no missing data
        !ended && rep == last_rep ? @warn(message) : report(message)
    end

    done = Set(k for k in keys(adcs) if complete(k))
    earlier = Set(k[2:3] for k in done if k[1] < last_rep)
    in_layout = [(slot, circle) for slot in 1:n_slots for circle in 1:layout[slot]]
    expected = any(h -> h[:REP] < last_rep, headers) ? filter(in(earlier), in_layout) : in_layout
    present = count(sc -> (last_rep, sc...) in done, expected)
    circles_text = "$present of the $(length(expected)) circles of the protocol's spherical layout"
    ending = ended ? "the measurement ended regularly" : "the measurement did not end regularly (stopped, failed or cut)"
    incomplete = present < length(expected)
    has_circles = any(k -> k[1] == last_rep, done)
    drop_last = incomplete && (!ended || !has_circles)
    if incomplete && ended
        report("$type repetition $last_rep ends with $circles_text, " *
               (has_circles ? "the missing circles reconstruct as zeros" : "nothing of it is reconstructed"))
    elseif incomplete
        @warn "$type repetition $last_rep is incomplete and dropped: $circles_text were complete, $ending"
    elseif !ended
        @warn "$type: $ending, after repetition $last_rep held all $(length(expected)) circles of the protocol's spherical layout, which is kept"
    end
    incomplete && push!(descriptions, "repetition $last_rep $(drop_last ? "dropped" : "zero-filled"): $circles_text were complete")
    (drop_last || !isempty(left_out)) && filter!(h -> !(drop_last && h[:REP] == last_rep) && key(h) in done, headers)
    isempty(headers) && error(isempty(done) ? "$type: no circle has all its ADCs, nothing to reconstruct" :
        "$type: no repetition holds the $(length(expected)) circles of the protocol's spherical layout, $ending")
    return descriptions
end
