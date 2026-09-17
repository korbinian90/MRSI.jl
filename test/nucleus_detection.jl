using TestItemRunner

@testsnippet ProtocolHeaders begin
    using MRSI
    # Only the protocol fields the nucleus detection reads.
    function protocol_twix(; larmor_hz, b0=nothing)
        consistency = isnothing(b0) ? Dict{String,Any}() : Dict{String,Any}("flNominalB0" => b0)
        return Dict{String,Any}("MeasYaps" => Dict{String,Any}(
            "sTXSPEC" => Dict{String,Any}("asNucleusInfo" => [Dict{String,Any}("lFrequency" => larmor_hz)]),
            "sProtConsistencyInfo" => consistency))
    end
end

@testitem "nucleus detection: gamma from the Larmor frequency and the nominal B0" setup = [ProtocolHeaders] begin
    @test MRSI.detect_gyromagnetic_ratio(protocol_twix(larmor_hz=297_223_354, b0=6.98093605042)) ==
        MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI
    @test MRSI.detect_gyromagnetic_ratio(protocol_twix(larmor_hz=18_912_702, b0=2.89362001419)) ==
        MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H
end

@testitem "nucleus detection: a protocol without the field or the frequency is an error" setup = [ProtocolHeaders] begin
    @test_throws ErrorException MRSI.detect_gyromagnetic_ratio(protocol_twix(larmor_hz=297_223_354))
    @test_throws ErrorException MRSI.detect_gyromagnetic_ratio(protocol_twix(larmor_hz=0, b0=6.98093605042))
end
