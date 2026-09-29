"""
    circles = initialize_circle_array(info)

Returns empty Circle array of size [nPart][nCircles], with the circles each
partition holds in the headers: fewer towards the edge of the slab for a
spherical k-space coverage, the same number in every partition for a cylindrical one.
Each Circle can store all headers corresponding to that part and circle.
"""
function initialize_circle_array(info)
    [[Circle(info) for _ in 1:n] for n in circles_per_part_acquired(info)]
end

function circles_per_part_acquired(info)
    n = zeros(Int, info[:n_part])
    for h in info[:headers]
        part = part_from_one(h, info)
        checkbounds(Bool, n, part) ||
            error("$(h.type): partition $(h[:SEG]) is outside the $(info[:n_part]) partitions of the protocol")
        h[:circle] <= max_n_circles(info) ||
            error("$(h.type): circle $(h[:circle]) is beyond the $(max_n_circles(info)) circles of the protocol")
        n[part] = max(n[part], h[:circle])
    end
    empty = findall(==(0), n) .- info[:n_part] ÷ 2 .- 1
    isempty(empty) || error("$(first(info[:headers]).type): no circles in partition(s) $empty")
    return n
end

# store headers in circle_array
function store!(circle_array, header, info)
    circle = circle_array[part_from_one(header, info)][header[:circle]]
    store!(circle, header)
end

# store headers in circle as [TI][average][adc]
function store!(c::Circle, h::ScanHeaderVD)
    # initialize header array dynamically (for old dats size is not known in advance)
    if isnothing(c.headers)
        c.headers = [[ScanHeaderVD[]]]
    end
    while length(c.headers) < h[:TI]
        push!(c.headers, [ScanHeaderVD[]])
    end
    while length(c.headers[h[:TI]]) < h[:ave]
        push!(c.headers[h[:TI]], ScanHeaderVD[])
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
    circles = initialize_circle_array(dat_info)   # [part][circle], ragged
    for head in dat_info[:headers]
        if head[:REP] == i_rep
            store!(circles, head, dat_info)
        end
    end
    return collect(Iterators.flatten(circles))
end
