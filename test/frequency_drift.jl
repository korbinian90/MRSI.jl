using TestItemRunner

@testitem "frequency drift: navigator dwell" begin
    # a navigator FID 40 Hz off resonance, sampled at the navigator dwell
    t = (0:49) .* MRSI.NAVIGATOR_DWELLTIME_NS ./ 1e9
    fid = cis.(2pi * 40 .* t)
    @test MRSI.spec_max_freq(fid; larmor_frequency=297.2e6) ≈ -40 atol = 1
    # the same samples read at another dwell give another frequency
    @test !isapprox(MRSI.spec_max_freq(fid; larmor_frequency=297.2e6, dwelltime=45_000), -40; atol=1)
end
