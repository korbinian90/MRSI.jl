using TestItemRunner

@testsnippet NoiseReadouts begin
    using MRSI
    # pseudo-random numbers in [-0.5, 0.5) in closed form, independent of an RNG
    hsh(i, c, k) = mod(sin(12.9898i + 78.233c + 37.719k) * 43758.5453, 1) - 0.5
    readout(n, n_cha, k) = ComplexF32[complex(hsh(i, c, k), hsh(i, c, k + 100)) for i in 1:n, c in 1:n_cha]
    # centred power by the definition of the DFT
    centred_power(x) = (L = length(x); circshift([abs2(sum(x[n + 1] * cis(-2pi * k * n / L) for n in 0:(L - 1))) for k in 0:(L - 1)], L ÷ 2))
end

@testitem "noise spectrum: segments, mean and centring" setup = [NoiseReadouts] begin
    L = 8
    readouts = [readout(19, 2, k) for k in 1:3] # two segments of 8 per channel, 3 samples dropped
    expected = sum(centred_power(ComplexF64.(r[s:(s + L - 1), c])) for r in readouts, c in 1:2, s in (1, 9)) ./ 12
    @test MRSI.noise_spectrum(readouts, L) ≈ sqrt.(expected) rtol = 1e-12
    # the remainder does not count
    @test MRSI.noise_spectrum([r[1:16, :] for r in readouts], L) == MRSI.noise_spectrum(readouts, L)
    # a shorter readout is zero-padded to one segment
    short = [readout(5, 1, 7)]
    @test MRSI.noise_spectrum(short, L) ≈ sqrt.(centred_power([ComplexF64.(short[1][:, 1]); zeros(3)])) rtol = 1e-12
    # an odd length is centred as fftshift centres it
    @test MRSI.noise_spectrum(readouts, 7) ≈ sqrt.(sum(centred_power(ComplexF64.(r[s:(s + 6), c])) for r in readouts, c in 1:2, s in (1, 8)) ./ 12) rtol = 1e-12
end

@testitem "noise spectrum: frequency axis from the noise dwell" setup = [NoiseReadouts] begin
    L = 64
    dt = 10_000 / 1e9
    f = MRSI.noise_spectrum_frequencies(L, Dict(:noise_dwelltime => 10_000))
    @test f[L ÷ 2 + 1] == 0
    @test f[2] - f[1] ≈ 1 / (L * dt)
    @test f[1] ≈ -1 / (2dt)
    # a line 5 bins above the carrier, as stored, peaks there
    line = [ComplexF32.(cis.(2pi * 5 / (L * dt) .* (0:(4L - 1)) .* dt)) for _ in 1:2]
    spectrum = MRSI.noise_spectrum(reshape.(line, :, 1), L)
    @test f[argmax(spectrum)] ≈ 5 / (L * dt)
    @test maximum(spectrum) ≈ L rtol = 1e-6
end

@testitem "noise spectrum of a measurement" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSITwix.read_scan_info(file)
    readouts = MRSI.read_direct(scan_info[:NOISADJSCAN])
    L = scan_info[:vec_size]
    spectrum = MRSI.noise_spectrum(scan_info)
    @test length(spectrum) == L
    @test all(isfinite, spectrum) && all(>(0), spectrum)
    n = size(readouts[1], 1) ÷ L
    power = sum(abs2.(MRSI.FFTW.fftshift(MRSI.FFTW.fft(ComplexF64.(r[(s - 1) * L .+ (1:L), c])))) for r in readouts for c in axes(r, 2) for s in 1:n)
    @test spectrum ≈ sqrt.(power ./ (length(readouts) * size(readouts[1], 2) * n)) rtol = 1e-12
    # another length, as a protocol with another vector size gives
    @test length(MRSI.noise_spectrum(scan_info; n_points=512)) == 512
    # the noise dwell of the measurement; a measurement without one has no axis
    @test MRSI.noise_spectrum_frequencies(L, scan_info) == MRSI.noise_spectrum_frequencies(L, Dict(:noise_dwelltime => 10_000))
    @test_throws r"noise dwell" MRSI.noise_spectrum_frequencies(L, Dict(:noise_dwelltime => nothing))
end

@testitem "noise spectrum: none without noise readouts" setup = [NoiseReadouts] begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    online_only = MRSI.MeasurementInfo(Dict(:ONLINE => MRSITwix.read_scan_info(file)[:ONLINE]))
    @test isnothing(@test_logs (:info, r"No NOISADJSCAN") MRSI.noise_spectrum(online_only))
    @test isnothing(@test_logs (:warn, r"no noise spectrum") MRSI.noise_spectrum([readout(16, 1, 1)], 0))
    @test isnothing(@test_logs (:warn, r"holds no samples") MRSI.noise_spectrum(Matrix{ComplexF32}[], 8))
end

@testitem "noise spectrum: a measurement of noise readouts only, and one cut short" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = MRSITwix.read_scan_info(file)
    noise_only = MRSI.MeasurementInfo(Dict(:NOISADJSCAN => info[:NOISADJSCAN]))
    @test MRSI.noise_spectrum(noise_only) == MRSI.noise_spectrum(info)
    # the file ends inside the first noise readout
    short = joinpath(mktempdir(), "short.dat")
    write(short, read(file, first(info[:NOISADJSCAN][:headers]).data.position + 100))
    noise_only[:filename] = short
    @test isnothing(@test_logs (:warn, r"cannot be read.*no noise spectrum") MRSI.noise_spectrum(noise_only))
end
