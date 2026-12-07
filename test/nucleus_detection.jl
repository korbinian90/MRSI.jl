using TestItemRunner

@testitem "nucleus detection: gamma from the Larmor frequency and the nominal B0" begin
    @test MRSI.detect_gyromagnetic_ratio(297_223_354, 6.98093605042) == MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI
    @test MRSI.detect_gyromagnetic_ratio(18_912_702, 2.89362001419) == MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H
end

@testitem "nucleus detection: 31P" begin
    gamma = only(g for (name, g) in MRSI.NUCLEI if name == "31P")
    # a 3 T system's 31P frequency, and the 7 T one
    @test MRSI.detect_gyromagnetic_ratio(49_888_344, 2.89362001419) == gamma
    @test MRSI.detect_gyromagnetic_ratio(120_300_000, 6.98093605042) == gamma
    # a 2H and a 31P scan of one session give one field
    @test 49.888344 / gamma ≈ 18.918109 / MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H rtol = 1e-4
end

@testitem "nucleus detection: a protocol without the field or the frequency is an error" begin
    @test_throws ErrorException MRSI.detect_gyromagnetic_ratio(297_223_354, 0.0)
    @test_throws ErrorException MRSI.detect_gyromagnetic_ratio(0, 6.98093605042)
end

@testitem "nucleus detection: a given gyromagnetic ratio needs no field" begin
    using MRSITwix
    using MRSI
    filename = "$(@__DIR__)/data/test.dat"
    parameters, readouts = MRSITwix.read_measurement(filename)
    parameters[:nominal_b0] = 0.0
    @test_throws r"no nominal field strength" MRSI.measurement_info(parameters, readouts; filename)
    gamma = MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI
    @test MRSI.measurement_info(parameters, readouts; filename, gyromagnetic_ratio=gamma)[:mrsi][:gyromagnetic_ratio] == gamma
end

@testitem "nucleus detection: the raw protocol gives the field, 0 where it has none" begin
    using MRSITwix
    using MRSI
    # the protocol fields the general parameters read, with the nominal B0 present or not
    function protocol_twix(; b0=nothing)
        consistency = isnothing(b0) ? Dict{String,Any}() : Dict{String,Any}("flNominalB0" => b0)
        slice = Dict{String,Any}("dThickness" => 10)
        return Dict{String,Any}(
            "Dicom" => Dict{String,Any}("flReadoutOSFactor" => 2.0),
            "Meas" => Dict{String,Any}("alICEProgramPara" => zeros(Int, 24)),
            "MeasYaps" => Dict{String,Any}(
                "sTXSPEC" => Dict{String,Any}("asNucleusInfo" => [Dict{String,Any}("lFrequency" => 297_223_354)]),
                "sProtConsistencyInfo" => consistency,
                "sSpecPara" => Dict{String,Any}("sVoI" => Dict{String,Any}("dReadoutFOV" => 220, "dPhaseFOV" => 220),
                                                "lVectorSize" => 1024),
                "sSliceArray" => Dict{String,Any}("asSlice" => [slice]),
                "sCoilSelectMeas" => Dict{String,Any}("aRxCoilSelectData" => [Dict{String,Any}("asList" => [Dict()])]),
                "sKSpace" => Dict{String,Any}("lPhaseEncodingLines" => 16),
                "tSequenceFileName" => "csi_fid"))
    end
    @test MRSITwix.create_general_dict_from_twix(protocol_twix(; b0=6.98093605042))[:nominal_b0] == 6.98093605042
    @test MRSITwix.create_general_dict_from_twix(protocol_twix())[:nominal_b0] == 0
end
