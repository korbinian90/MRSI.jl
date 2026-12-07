using TestItemRunner
@testitem "quantification_protocol" begin
    using MRSITwix
    p = quantification_protocol("$(@__DIR__)/data/test.dat")
    @test p == (;
        tr_s=0.6,
        flip_deg=42.0,
        te_s=0.0013,
        reference_amplitude_v=237.822418213,
        b0_t=6.98093605042,
        slab_thickness_mm=400.0,
        voi_thickness_mm=50.0,
        matrix=(16, 16, 1),
        fov_mm=(220.0, 220.0),
        slab_position_mm=(10.0, 4.0, 17.0),  # read_scan_info orders it (Cor, Sag, Tra)
        slab_normal=(0.0, 0.0, 1.0),
        voi_position_mm=(10.0, 4.0, 17.0),
    )
end

@testitem "quantification_protocol: unset entries" begin
    using MRSITwix
    # the parser pads the gap at alTR[0] with an empty Dict
    protocol = Dict("alTR" => Any[Dict(), 5], "sVoI" => Dict("sPosition" => Dict("dTra" => 2.5)))
    @test_throws "no alTR[0]" MRSITwix.protocol_number(protocol, "alTR", 1)
    @test MRSITwix.protocol_number(protocol, "alTR", 2) == 5
    @test_throws "no sKSpace.lPartitions" MRSITwix.protocol_number(protocol, "sKSpace", "lPartitions")
    @test MRSITwix.patient_vector(protocol, "sVoI", "sPosition") == (0.0, 0.0, 2.5)
    @test MRSITwix.patient_vector(protocol, "sVoI", "sNormal") == (0.0, 0.0, 0.0)
end
