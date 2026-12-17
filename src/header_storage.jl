"""
    circles = initialize_circle_array(info)

Returns empty Circle array of size [nPart][nCircles], sized by the highest circle
each partition holds in the headers, whatever the layout: spherical, cylindrical
or any other shape.
Each Circle can store all headers corresponding to that part and circle.
"""
function initialize_circle_array(info)
    [[Circle(info) for _ in 1:maximum(c; init=0)] for c in acquired_circles(info)]
end

# The circle labels each partition holds in the headers
function acquired_circles(info)
    circles = [Set{Int}() for _ in 1:info[:n_part]]
    for h in info[:headers]
        part = part_from_one(h, info)
        checkbounds(Bool, circles, part) ||
            error("$(h.type): partition $(h[:SEG]) is outside the $(info[:n_part]) partitions of the protocol")
        h[:circle] <= max_n_circles(info) ||
            error("$(h.type): circle $(h[:circle]) is beyond the $(max_n_circles(info)) circles of the protocol")
        push!(circles[part], h[:circle])
    end
    return circles
end

partition_label(part, info) = part - info[:n_part] ÷ 2 - 1

# Once per scan: a scan is sorted per repetition, for the coil compression and for each reconstruction
function report_circle_layout!(info)
    info.layout_reported[] && return nothing
    circles = acquired_circles(info) # checks the layout, until it passes
    Threads.atomic_xchg!(info.layout_reported, true) && return nothing
    type = first(info[:headers]).type
    segs = "SEG $(partition_label(1, info)) to $(partition_label(info[:n_part], info))"
    @info "$type: circles per partition ($segs): $(length.(circles))"
    empty = [partition_label(p, info) for p in eachindex(circles) if isempty(circles[p])]
    isempty(empty) || @warn "$type: no circles in partition(s) SEG $empty, continuing without them"
    counts = length.(circles)
    # An even partition count n runs SEG -n/2 to n/2 - 1, the first n of its n + 1 spherical counts
    spherical = vcat(circles_per_part(info))[1:info[:n_part]]
    cylindrical = max_n_circles(info)
    counts == spherical || all(==(cylindrical), counts) ||
        @warn "$type: circles per partition $counts match neither the spherical layout $spherical " *
              "nor the cylindrical layout of $cylindrical per partition, continuing with the acquired circles"
    return nothing
end

# store headers in circle_array
function store!(circle_array, header, info)
    circle = circle_array[part_from_one(header, info)][header[:circle]]
    store!(circle, header)
end

# store headers in circle as [TI][average][adc]
function store!(c::Circle, h::Readout)
    # initialize header array dynamically (for old dats size is not known in advance)
    if isnothing(c.headers)
        c.headers = [[Readout[]]]
    end
    while length(c.headers) < h[:TI]
        push!(c.headers, [Readout[]])
    end
    while length(c.headers[h[:TI]]) < h[:ave]
        push!(c.headers[h[:TI]], Readout[])
    end
    # store header
    push!(c.headers[h[:TI]][h[:ave]], h)
end

"""
    circles = sort_into_circles(info, i_rep=1)

All circles acquired in repetition `i_rep`, as one flat vector.

Headers are placed by `[part][circle]` while sorting, but that grouping is not
returned: every consumer wants the circles, and each one knows its own partition
through `circle[:part]`. Group by that if you need per-partition access.
"""
function sort_into_circles(dat_info, i_rep=1)
    report_circle_layout!(dat_info)
    circles = initialize_circle_array(dat_info)   # [part][circle], ragged
    for head in dat_info[:headers]
        if head[:REP] == i_rep
            store!(circles, head, dat_info)
        end
    end
    absent = ["SEG $(partition_label(p, dat_info)): $(findall(c -> isnothing(c.headers), circles[p]))"
              for p in eachindex(circles) if any(c -> isnothing(c.headers), circles[p])]
    isempty(absent) || @warn "$(first(dat_info[:headers]).type) repetition $i_rep: circles not acquired, " *
                             "continuing without them: $(join(absent, "; "))"
    return filter(c -> !isnothing(c.headers), collect(Iterators.flatten(circles)))
end
