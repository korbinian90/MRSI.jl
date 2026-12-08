using TestItemRunner

@testsnippet ProtocolSlots begin
    using MRSITwix
    # a raw protocol of grid `grid` with card entries alFree[i] and slots alICEProgramPara[i], both counted from 0
    function twix(; free=Dict{Int,Any}(), slots=Dict{Int,Int}(), name="csi_fid_ViennaCrt", grid=16)
        alfree = Any[get(free, i, Dict()) for i in 0:maximum(keys(free); init=-1)]
        yaps = Dict("sWipMemBlock" => Dict("alFree" => alfree), "sKSpace" => Dict("lBaseResolution" => grid),
                    "tSequenceFileName" => name)
        return Dict("MeasYaps" => yaps, "Meas" => Dict("alICEProgramPara" => [get(slots, i, 0) for i in 0:37]))
    end
    settings(p) = (MRSITwix.protocol_n_circles(p), MRSITwix.density_selection(p), MRSITwix.coil_combine_setting(p))
end

@testitem "protocol slots: 0 or absent leaves the settings to the card" setup = [ProtocolSlots] begin
    using MRSITwix
    @test (MRSITwix.SAMPLING_SLOT, MRSITwix.CIRCLES_SLOT, MRSITwix.COIL_COMBINE_SLOT) == (26, 27, 28)
    card = twix(; free=Dict(0 => 8, 4 => 1, 5 => 2))
    @test settings(card) == (8, 1, 2)
    @test settings(twix()) == (nothing, 0, 0)

    # a short array, and the slots omitted from the protocol text (the parser pads the gaps)
    short = merge(card, Dict("Meas" => Dict("alICEProgramPara" => zeros(Int, 26))))
    @test settings(short) == (8, 1, 2)
    text = "### ASCCONV BEGIN ###\nalICEProgramPara[6] = 50\nalICEProgramPara[36] = 5\n### ASCCONV END ###\n"
    sparse = merge(card, Dict("Meas" => MRSITwix.parse_buffer(text)))
    @test !(sparse["Meas"]["alICEProgramPara"][27] isa Real)
    @test settings(sparse) == (8, 1, 2)
end

@testitem "protocol slots: a stated setting wins over the card" setup = [ProtocolSlots] begin
    using MRSITwix
    # the card says density weighted with 31 circles and no combination
    stated = twix(; free=Dict(0 => 31, 4 => 0, 5 => 2), slots=Dict(26 => 2, 27 => 8, 28 => 2))
    @test settings(stated) == (8, 1, 1)
    for (code, mode) in zip(1:4, 0:3)
        @test MRSITwix.coil_combine_setting(twix(; slots=Dict(28 => code))) == mode
    end
    # it also wins over the rule that reads alFree[5] of DMI sequences as no combination
    dmi = (; free=Dict(5 => 1024), name="fn_Deep_DMI_CRT_31P")
    @test MRSITwix.coil_combine_setting(twix(; dmi...)) == 2
    @test MRSITwix.coil_combine_setting(twix(; dmi..., slots=Dict(28 => 2))) == 1

    # a card entry that is no density selection is not read once the sampling is stated
    old_build = Dict(0 => 6, 4 => 1200)
    @test MRSITwix.density_selection(twix(; free=old_build, grid=12)) == 176
    @test MRSITwix.density_selection(twix(; free=old_build, slots=Dict(26 => 2), grid=12)) == 1
    # density weighted, with the circle count from the slot or the card
    @test MRSITwix.density_selection(twix(; slots=Dict(26 => 1, 27 => 31))) == 0
    @test MRSITwix.density_selection(twix(; free=Dict(0 => 31), slots=Dict(26 => 1))) == 0
end

@testitem "protocol slots: other values, and a sampling the circle count contradicts, are errors" setup = [ProtocolSlots] begin
    using MRSITwix
    for value in (3, 4, -1, 255)
        @test_throws Regex("alICEProgramPara\\[26\\] = $value is no k-space sampling \\(0 not set, 1 density weighted, 2 equidistant\\)") MRSITwix.density_selection(twix(; free=Dict(0 => 8), slots=Dict(26 => value)))
    end
    for value in (5, 9, -1)
        @test_throws Regex("alICEProgramPara\\[28\\] = $value is no coil combination mode") MRSITwix.coil_combine_setting(twix(; slots=Dict(28 => value)))
    end
    @test_throws r"alICEProgramPara\[27\] = -1 is no circle count" MRSITwix.protocol_n_circles(twix(; slots=Dict(27 => -1)))

    @test_throws r"alICEProgramPara\[26\] = 2 states equidistant sampling, but the circle count 31 is not half the grid of 16" MRSITwix.density_selection(twix(; slots=Dict(26 => 2, 27 => 31)))
    @test_throws r"alICEProgramPara\[26\] = 2 states equidistant sampling, but no circle count is set" MRSITwix.density_selection(twix(; slots=Dict(26 => 2)))
    @test_throws r"alICEProgramPara\[26\] = 1 states density-weighted sampling, but the circle count 8 is half the grid of 16" MRSITwix.density_selection(twix(; free=Dict(0 => 8), slots=Dict(26 => 1)))
end

@testitem "protocol slots: test.dat with its card values stated in the slots reconstructs bit for bit" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    # test.dat: equidistant, 8 circles, alFree[5] absent (auto)
    stated = patched_file(Dict(26 => '2', 27 => '8', 28 => '1'))
    card_scan, stated_scan = read_scan_info(datfile)[:mrsi], read_scan_info(stated)[:mrsi]
    for key in (:density_selection, :protocol_n_circles, :coil_combine_setting)
        @test stated_scan[key] == card_scan[key]
    end
    @test reconstruct_online(stated)[:mrsi] == reconstruct_online(datfile)[:mrsi]

    none = patched_file(Dict(28 => '3'))
    @test read_scan_info(none)[:mrsi][:coil_combine_setting] == 2
    weighted = patched_file(Dict(26 => '1'))
    @test_throws r"alICEProgramPara\[26\] = 1 states density-weighted sampling, but the circle count 8 is half the grid of 16" read_scan_info(weighted)
    foreach(rm, (stated, none, weighted))
end
