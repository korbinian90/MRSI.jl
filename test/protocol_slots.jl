using TestItemRunner

@testsnippet ProtocolSlots begin
    using MRSITwix
    # a protocol of grid 16 with card entries alFree[i] and slots alICEProgramPara[i], both counted from 0
    function twix(; free=Dict(), slots=Dict(), name="csi_fid_ViennaCrt", para=[get(slots, i, 0) for i in 0:37])
        alfree = Any[get(free, i, Dict()) for i in 0:maximum(keys(free); init=-1)]
        yaps = Dict("sWipMemBlock" => Dict("alFree" => alfree), "sKSpace" => Dict("lBaseResolution" => 16),
                    "tSequenceFileName" => name)
        return Dict("MeasYaps" => yaps, "Meas" => Dict("alICEProgramPara" => para))
    end
    settings(p) = (MRSITwix.protocol_n_circles(p), MRSITwix.density_selection(p), MRSITwix.coil_combine_setting(p))
end

@testitem "protocol slots: unset slots leave the settings to the card" setup = [ProtocolSlots] begin
    card = Dict(0 => 8, 4 => 1, 5 => 2)
    padded = MRSITwix.parse_buffer("### ASCCONV BEGIN ###\nalICEProgramPara[36] = 5\n### ASCCONV END ###\n")
    for para in ([0 for _ in 0:37], zeros(Int, 26), Int[], padded["alICEProgramPara"])
        @test settings(twix(; free=card, para)) == (8, 1, 2)
    end
    @test settings(twix()) == (nothing, 0, 0)
end

@testitem "protocol slots: a set slot wins over the card" setup = [ProtocolSlots] begin
    @test settings(twix(; free=Dict(0 => 31, 4 => 0, 5 => 2), slots=Dict(26 => 2, 27 => 8, 28 => 2))) == (8, 1, 1)
    @test [MRSITwix.coil_combine_setting(twix(; slots=Dict(28 => c))) for c in 1:4] == 0:3
    # over the DMI file-name rule for alFree[5], and over a card value that is no density selection
    @test MRSITwix.coil_combine_setting(twix(; free=Dict(5 => 1024), slots=Dict(28 => 2), name="fn_Deep_DMI_CRT")) == 1
    @test MRSITwix.density_selection(twix(; free=Dict(0 => 8, 4 => 1200), slots=Dict(26 => 2))) == 1
    @test MRSITwix.density_selection(twix(; slots=Dict(26 => 1, 27 => 31))) == 0
end

@testitem "protocol slots: other values and a sampling that does not fit the circle count are errors" setup = [ProtocolSlots] begin
    @test_throws "alICEProgramPara[26] = 3 is not a k-space sampling" MRSITwix.density_selection(twix(; slots=Dict(26 => 3)))
    @test_throws "alICEProgramPara[27] = -1 is not a circle count" MRSITwix.protocol_n_circles(twix(; slots=Dict(27 => -1)))
    @test_throws "alICEProgramPara[28] = 5 is not a coil combination mode" MRSITwix.coil_combine_setting(twix(; slots=Dict(28 => 5)))
    for (slots, n) in ((Dict(26 => 2, 27 => 31), 31), (Dict(26 => 2), 0), (Dict(26 => 1, 27 => 8), 8))
        @test_throws "does not fit the circle count $n at grid 16" MRSITwix.density_selection(twix(; slots))
    end
end

@testitem "protocol slots: test.dat with its card values in the slots reconstructs bit for bit" setup = [KSpaceWindowSlot] begin
    using MRSITwix
    stated = patched_file(Dict(26 => '2', 27 => '8', 28 => '1'))   # equidistant, 8 circles, auto
    @test reconstruct_online(stated)[:mrsi] == reconstruct_online(datfile)[:mrsi]
    weighted = patched_file(Dict(26 => '1'))
    @test_throws "does not fit the circle count 8 at grid 16" read_scan_info(weighted)
    foreach(rm, (stated, weighted))
end
