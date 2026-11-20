using TestItemRunner

@testsnippet ReadoutCopy begin
    using MRSI
    # `h` with the fields in `kw` changed
    changed(h::MRSI.Readout; kw...) = MRSI.Readout(; merge((; (f => getfield(h, f) for f in fieldnames(MRSI.Readout))...), kw)...)
end

@testitem "readout: the counters by name, the samples it holds" setup = [ReadoutCopy] begin
    samples = ComplexF32[1 2; 3 4; 5 6]
    h = MRSI.Readout(; circle=3, partition=-1, average=2, repetition=4, adc=5, TI=2, n_samples=3, n_channels=2, n_TI=2,
                     data=samples)
    @test (h[:circle], h[:SEG], h[:ave], h[:REP], h[:adc], h[:TI], h[:n_adc_points], h[:n_TI]) == (3, -1, 2, 4, 5, 2, 3, 2)
    @test_throws ErrorException h[:LIN]
    @test MRSI.open_source(io -> MRSI.read_samples(io, h), nothing) === samples
    @test changed(h; circle=4)[:circle] == 4 && changed(h; circle=4).data === samples
end
