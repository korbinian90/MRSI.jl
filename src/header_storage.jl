"""
    circles = initialize_circle_array(info)

Returns empty Circle array of size [nPart][nCircles]
Each Circle can store all headers corresponding to that part and circle.
"""
function initialize_circle_array(info)
    [[Circle(info) for _ in 1:circles_per_part(info)[i]] for i in 1:info[:n_part]]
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

function sort_into_circles(dat_info, i_rep=1)
    circles = initialize_circle_array(dat_info)
    for head in dat_info[:headers]
        if head[:REP] == i_rep
            store!(circles, head, dat_info)
        end
    end
    return circles
end
