"""
    headers = initialize_header_storage(info)

Returs empty Circle array of size [nPart][nCircles]
Each Circle can store all headers corresponding to that part and circle.
"""
function initialize_header_storage(info)
    [[Circle(info) for _ in 1:info[:circles_per_part][i]] for i in 1:info[:n_part]]
end

function store!(header_array, header, info)
    circle = get_circle(header_array, header, info)
    store!(circle, header)
    return circle
end

function get_circle(header_array, header, info)
    header_array[part_from_one(header, info)][header[:circle]]
end

# store headers as [TI][average][adc]
function store!(c::Circle, h::ScanHeaderVD)
    if isnothing(c.headers)
        c.headers = [[ScanHeaderVD[]]]
    end
    while length(c.headers) < h[:TI]
        push!(c.headers, [ScanHeaderVD[]])
    end
    while length(c.headers[h[:TI]]) < h[:ave]
        push!(c.headers[h[:TI]], ScanHeaderVD[])
    end
    push!(c.headers[h[:TI]][h[:ave]], h)
end

function sort_into_circles(dat_info, i_rep=1)
    headers_sorted_into_circles = initialize_header_storage(dat_info)
    for head in dat_info[:headers]
        if head[:REP] == i_rep
            store!(headers_sorted_into_circles, head, dat_info)
        end
    end
    return headers_sorted_into_circles
end
