using TestItemRunner

@testsnippet KSpaceWindowSlot begin
    using MRSITwix
    using MRSI
    datfile = "$(@__DIR__)/data/test.dat"   # grid 16, 8 circles, equidistant, states no window
    slot = MRSITwix.KSPACE_WINDOW_SLOT

    # alICEProgramPara as read_twix_protocol returns it, `values` counted from 0
    protocol(values=Dict{Int,Int}(); n=38) = Dict("Meas" => Dict("alICEProgramPara" => [get(values, i, 0) for i in 0:n-1]))
    ascconv(text) = Dict("Meas" => MRSITwix.parse_buffer("### ASCCONV BEGIN ###\n$text\n### ASCCONV END ###\n"))

    # a scan of grid 16 with a circle count alFree[0], the card's Density selection and a stated window
    function scan(; circles=8, selection=1, window=nothing)
        general = Dict{Symbol,Any}(:protocol_n_circles => circles, :density_selection => selection,
                                   :protocol_kspace_window => window)
        return MRSI.ScanInfo(general, Dict{Symbol,Any}(:n_frequency => 16, :n_part => 1))
    end

    # test.dat with its protocol values changed, and the partitions of its ONLINE scan for a plan
    function changed(; n_part=nothing, kw...)
        info = read_scan_info(datfile)
        general = merge(info[:ONLINE].general, Dict{Symbol,Any}(kw...))
        individual(t, s) = t === :ONLINE && !isnothing(n_part) ? merge(s.individual, Dict{Symbol,Any}(:n_part => n_part)) : s.individual
        return MRSI.MeasurementInfo(Dict(t => MRSI.ScanInfo(general, individual(t, s)) for (t, s) in info.scanInfos))
    end

    # A copy of test.dat whose alICEProgramPara slots (slot => digit) are set by replacing their single-digit zeros,
    # and with `replace` (pairs of equal length) applied, so the file keeps its size and offsets.
    function patched_file(digits; replace=())
        bytes = read(datfile)
        key = codeunits("alICEProgramPara\">")
        found = findnext(key, bytes, 1)
        while !isnothing(found)
            open = findnext(==(UInt8('{')), bytes, last(found))
            close = findnext(==(UInt8('}')), bytes, open)
            i, p = -1, open + 1
            while p < close
                if isdigit(Char(bytes[p]))
                    q = p
                    while isdigit(Char(bytes[q+1]))
                        q += 1
                    end
                    i += 1
                    if haskey(digits, i)
                        p == q && bytes[p] == UInt8('0') || error("slot $i is not a single-digit zero")
                        bytes[p] = UInt8(digits[i])
                    end
                    p = q
                end
                p += 1
            end
            found = findnext(key, bytes, close)
        end
        for (old, new) in replace
            length(old) == length(new) || error("a replacement must keep the length")
            hit = findnext(codeunits(old), bytes, 1)
            isnothing(hit) && error("$old not in test.dat")
            while !isnothing(hit)
                bytes[hit] = codeunits(new)
                hit = findnext(codeunits(old), bytes, last(hit))
            end
        end
        path = tempname() * ".dat"
        write(path, bytes)
        return path
    end
    # test.dat with 9 circles instead of 8, density weighted where the circle count decides
    nine_circles = ("alFree[0]\t = \t8" => "alFree[0]\t = \t9",)
end

@testitem "kspace window slot: the slot states the window, 0 or absent leaves it to the card" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    @test MRSITwix.KSPACE_WINDOW_FIELD == "alICEProgramPara[$slot]"
    @test isnothing(MRSITwix.stated_kspace_window(protocol()))
    @test MRSITwix.stated_kspace_window(protocol(Dict(slot => 1))) === :none
    @test MRSITwix.stated_kspace_window(protocol(Dict(slot => 2))) === :hamming
    @test MRSITwix.stated_kspace_window(protocol(Dict(slot => 3))) === :hann
    # the neighbouring slots do not count
    @test isnothing(MRSITwix.stated_kspace_window(protocol(Dict(slot - 1 => 2, slot + 1 => 3))))

    # a short array, none at all, and the slot omitted from the protocol text (the parser pads the gaps)
    @test isnothing(MRSITwix.stated_kspace_window(protocol(; n=slot)))
    @test isnothing(MRSITwix.stated_kspace_window(Dict("Meas" => Dict())))
    sparse = ascconv("alICEProgramPara[6] = 50\nalICEProgramPara[$(slot + 5)] = 5")
    @test !(sparse["Meas"]["alICEProgramPara"][slot+1] isa Real)
    @test isnothing(MRSITwix.stated_kspace_window(sparse))
    @test MRSITwix.stated_kspace_window(ascconv("alICEProgramPara[$slot] = 3")) === :hann

    # the scan info carries it
    @test isnothing(read_scan_info(datfile)[:ONLINE][:protocol_kspace_window])
    for (digit, window) in zip("123", (:none, :hamming, :hann))
        file = patched_file(Dict(slot => digit))
        @test read_scan_info(file)[:ONLINE][:protocol_kspace_window] === window
        rm(file)
    end
end

@testitem "kspace window slot: any other value is an error" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    for value in (4, 5, 9, -1, 255)
        @test_throws Regex("alICEProgramPara\\[$slot\\] = $value is not a k-space window \\(0 not set, 1 off, 2 Hamming, 3 Hann\\)") MRSITwix.stated_kspace_window(protocol(Dict(slot => value)))
    end
    file = patched_file(Dict(slot => '4'))
    @test_throws Regex("alICEProgramPara\\[$slot\\] = 4 is not a k-space window") read_scan_info(file)
    rm(file)
end

@testitem "kspace window slot: with a stated window the circle count decides the layout, the Density selection is not read" setup = [KSpaceWindowSlot] begin
    for window in (:none, :hamming, :hann), selection in (0, 1, 20)
        @test !MRSI.is_density_weighted(scan(; circles=8, selection, window))
        @test MRSI.is_density_weighted(scan(; circles=31, selection, window))
        @test MRSI.is_density_weighted(scan(; circles=7, selection, window))
    end
    for circles in (nothing, 0)
        @test_throws r"states its k-space window, but no circle count" MRSI.is_density_weighted(scan(; circles, window=:none))
    end
    # without one the card's rule holds, contradictions included
    @test !MRSI.is_density_weighted(scan())
    @test MRSI.is_density_weighted(scan(; circles=31, selection=0))
    @test_throws r"equidistant, but its circle count 31 is not half the grid" MRSI.is_density_weighted(scan(; circles=31, selection=1))
    @test_throws r"density weighted, but its circle count 8 is half the grid" MRSI.is_density_weighted(scan(; circles=8, selection=0))
    @test_throws r"The density selection is 20" MRSI.is_density_weighted(scan(; selection=20))
end

@testitem "kspace window slot: Hamming or Hann with a density-weighted circle count warns, and raises when strict" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    for (window, name) in ((:hamming, "Hamming"), (:hann, "Hann"))
        message = "The protocol states the $name window of equidistant sampling, but its circle count 31 is not half the grid of 16"
        weighted = scan(; circles=31, window)
        @test_logs (:warn, message * ": reconstructed density weighted, with the window in plane") MRSI.check_stated_kspace_window(weighted)
        @test_throws ErrorException(message) MRSI.check_stated_kspace_window(weighted; strict=true)
        @test_logs MRSI.check_stated_kspace_window(scan(; window); strict=true)   # equidistant
    end
    # off goes with any circle count, equidistant included
    for circles in (8, 31)
        @test_logs MRSI.check_stated_kspace_window(scan(; circles, window=:none); strict=true)
    end
    # nothing stated: not checked here, the card's contradiction is refused where the layout is decided
    @test_logs MRSI.check_stated_kspace_window(scan(; circles=31, selection=1); strict=true)

    # read_scan_info checks it, with its strict switch
    file = patched_file(Dict(slot => '2'); replace=nine_circles)
    @test_throws r"states the Hamming window of equidistant sampling, but its circle count 9" read_scan_info(file; strict=true)
    @test_logs (:warn, r"states the Hamming window .* reconstructed density weighted") match_mode=:any read_scan_info(file)
    rm(file)
    file = patched_file(Dict(slot => '2'))
    @test_logs read_scan_info(file; strict=true)
    rm(file)
end

@testitem "kspace window slot: each stated window reconstructs as that window's option, on the equidistant path" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    files = Dict(code => patched_file(Dict(slot => Char('0' + code))) for code in 1:3)
    ice(f; kw...) = reconstruct_like_ICE(f; kw...)[:ONLINE]
    card = ice(datfile)
    @test ice(files[2]) == card   # a stated Hamming is the card's, bit for bit
    @test ice(files[3]) == ice(datfile; kspace_window=:hann) != card
    @test ice(files[1]) == ice(datfile; kspace_window=:none) == ice(datfile; do_hamming_filter=false, do_hamming_filter_z=false)
    @test ice(files[1]) != card
    # an option overrides the stated window
    @test ice(files[3]; kspace_window=:hamming) == ice(files[1]; kspace_window=:hamming) == card

    deuterium(f; kw...) = reconstruct_deuterium(f; kw...)[:ONLINE]
    @test deuterium(files[2]) == deuterium(datfile)
    @test deuterium(files[3]) == deuterium(datfile; kspace_window=:hann) != deuterium(datfile)
    @test deuterium(files[1]) == deuterium(datfile; kspace_window=:none) != deuterium(datfile)
    foreach(rm, values(files))
end

@testitem "kspace window slot: every reconstruction entry point takes the stated window" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    hann_file = patched_file(Dict(slot => '3'))
    online(file) = read_scan_info(file)[:ONLINE]

    # reconstruct(file), reconstruct(::ScanInfo) and reconstruct(::Circle)
    hamming, hann = reconstruct(datfile), reconstruct(datfile; kspace_window=:hann)
    @test hann != hamming
    @test reconstruct(hann_file) == hann
    @test reconstruct(hann_file; kspace_window=:hamming) == hamming
    @test reconstruct(online(hann_file)) == reconstruct(online(datfile); kspace_window=:hann)
    circle = first(MRSI.sort_into_circles(online(hann_file)))
    @test reconstruct(circle) == reconstruct(circle; kspace_window=:hann) != reconstruct(circle; kspace_window=:hamming)

    # reconstruct_repetition and reconstruct_uncombined
    repetition(file; kw...) = MRSI.reconstruct_repetition(read_scan_info(file), 1; kw...)
    @test repetition(hann_file) == repetition(datfile; kspace_window=:hann) != repetition(datfile)
    uncombined(file; kw...) = reconstruct_uncombined(file; kw...)[:ONLINE]
    @test uncombined(hann_file) == uncombined(datfile; kspace_window=:hann) != uncombined(datfile)

    # the prescan as coil reference
    reference(file; kw...) = MRSI.prescan_coil_reference(MRSI.MeasurementInfo(Dict(:ONLINE => online(file), :PATREFANDIMASCAN => online(file))); ice=true, kw...)
    @test reference(hann_file) == reference(datfile; kspace_window=:hann) != reference(datfile)

    # the Part1 parity entry point keeps Hamming
    @test MRSI.reconstruct_like_MATLAB_full(hann_file) == MRSI.reconstruct_like_MATLAB_full(datfile)
    @test MRSI.reconstruct_like_MATLAB_full(hann_file; kspace_window=:hann) != MRSI.reconstruct_like_MATLAB_full(datfile)
    rm(hann_file)
end

@testitem "kspace window slot: on the density-weighted path a stated Hamming or Hann applies in plane, off is the card's" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    # test.dat as a density-weighted protocol of 9 circles, once from the card and once with a stated window
    card = changed(; protocol_n_circles=9, density_selection=0)
    stated(window) = changed(; protocol_n_circles=9, protocol_kspace_window=window)
    @test MRSI.is_density_weighted(card[:ONLINE]) && MRSI.is_density_weighted(stated(:none)[:ONLINE])

    weighted(info; kw...) = reconstruct_deuterium(info; kw...)[:ONLINE][1]
    unwindowed = weighted(card)
    @test weighted(stated(:none)) == unwindowed
    for window in (:hamming, :hann)
        @test weighted(stated(window)) == weighted(card; do_hamming_filter=true, kspace_window=window) != unwindowed
    end
    @test weighted(stated(:hamming)) != weighted(stated(:hann))
    # the window is part of the per-circle step that do_dens_comp=false skips
    @test weighted(card; do_hamming_filter=true, do_dens_comp=false) == weighted(card; do_dens_comp=false)
end

@testitem "kspace window slot: the plan resolves the window and names where it came from" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    field = MRSI.STATED_WINDOW_SOURCE
    card = reconstruction_plan(:ice, read_scan_info(datfile))
    @test (card.kspace_window, card.kspace_window_source, card.do_hamming_filter) == (:hamming, MRSI.DENSITY_SELECTION_SOURCE, true)
    for pipeline in (:ice, :deuterium)
        for (window, filtered) in ((:none, false), (:hamming, true), (:hann, true))
            p = reconstruction_plan(pipeline, changed(; n_part=5, protocol_kspace_window=window))
            @test (p.kspace_window, p.kspace_window_source) == (window, field)
            @test p.do_hamming_filter == p.z_apodization == filtered
        end
        p = reconstruction_plan(pipeline, changed(; protocol_kspace_window=:hann); kspace_window=:hamming)
        @test (p.kspace_window, p.kspace_window_source) == (:hamming, "kspace_window option")
        p = reconstruction_plan(pipeline, changed(; n_part=5); kspace_window=:none)
        @test (p.kspace_window, p.do_hamming_filter, p.z_apodization) == (:none, false, false)

        # density weighted: only a stated Hamming or Hann applies, and in plane only
        p = reconstruction_plan(pipeline, changed(; n_part=5, protocol_n_circles=9, density_selection=0))
        @test p.density_weighted && !p.do_hamming_filter && !p.z_apodization
        for (window, filtered) in ((:none, false), (:hamming, true), (:hann, true))
            p = reconstruction_plan(pipeline, changed(; n_part=5, protocol_n_circles=9, protocol_kspace_window=window))
            @test p.density_weighted && p.do_hamming_filter == filtered && !p.z_apodization
        end
    end
end

@testitem "kspace window slot: the provenance names the field the window came from" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    record(f, info; kw...) = mktemp() do path, io
        close(io)
        f(info; provenance=path, kw...)
        read(path, String)
    end
    field = MRSI.STATED_WINDOW_SOURCE

    card = record(reconstruct_like_ICE, read_scan_info(datfile))
    @test occursin("\"Hamming filter in plane on", card) && !occursin(field, card)
    hann = record(reconstruct_like_ICE, changed(; protocol_kspace_window=:hann))
    @test occursin("\"Hann ($field) filter in plane on", hann)
    @test occursin("\"Hann (kspace_window=:hann) filter in plane on", record(reconstruct_like_ICE, read_scan_info(datfile); kspace_window=:hann))
    off = record(reconstruct_like_ICE, changed(; protocol_kspace_window=:none))
    @test !occursin("filter in plane", off)
    @test occursin("\"Reason\": \"k-space window off ($field)\"", off)
    @test occursin("k-space window off (kspace_window=:none)", record(reconstruct_like_ICE, read_scan_info(datfile); kspace_window=:none))

    weighted = record(reconstruct_deuterium, changed(; protocol_n_circles=9, protocol_kspace_window=:hann))
    @test occursin("the protocol states a window, Hann ($field), applied on top of it in plane and not along z", weighted)
    unwindowed = record(reconstruct_deuterium, changed(; protocol_n_circles=9, density_selection=0))
    @test occursin("neither effective-area density compensation nor a Hamming filter is applied, in plane or along z", unwindowed)
    asked = record(reconstruct_deuterium, changed(; protocol_n_circles=9, density_selection=0); do_hamming_filter=true)
    @test occursin("do_hamming_filter=true applies a Hamming window on top of it in plane and not along z", asked)
end
