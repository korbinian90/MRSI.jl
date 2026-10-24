using TestItemRunner

@testitem "frequency drift: navigator dwell" begin
    # a navigator FID 40 Hz off resonance, sampled at the navigator dwell
    t = (0:49) .* MRSI.NAVIGATOR_DWELLTIME_NS ./ 1e9
    fid = cis.(2pi * 40 .* t)
    @test MRSI.spec_max_freq(fid; larmor_frequency=297.2e6) ≈ -40 atol = 1
    # the same samples read at another dwell give another frequency
    @test !isapprox(MRSI.spec_max_freq(fid; larmor_frequency=297.2e6, dwelltime=45_000), -40; atol=1)
end

@testsnippet DriftNavigators begin
    using MRSI

    larmor_3T = 123.23e6
    larmor_7T = 297.22e6
    dt = MRSI.NAVIGATOR_DWELLTIME_NS / 1e9

    # pseudo-random numbers in [0, 1) in closed form: the data depend neither on an RNG nor on the Julia version
    hsh(i, c, k) = mod(sin(12.9898i + 78.233c + 37.719k) * 43758.5453, 1)

    # One navigator [50 samples, channels]. The `strong` channels hold water at f_water Hz (plus up to +-spread per
    # channel) and the CH2 lipid line 3.4 ppm below it; `lipid` is the power of the lipid peak over the water peak of
    # the summed spectrum. Then `weak` channels with only water at weak_freq, at weak_power of a strong channel, and
    # `dry` channels with only lipid (a coil that sees the scalp but no brain).
    function navigator(larmor; strong, dry=0, weak=0, f_water=0.0, spread=0.0, lipid=0.0, weak_freq=0.0, weak_power=1e-3, noise=0.01, seed=1)
        nch = strong + weak + dry
        t = (0:49) .* dt
        a = [0.5 + hsh(seed, c, 1) for c in 1:nch]
        l = [0.5 + hsh(seed, c, 2) for c in 1:nch]
        carriers = [1:strong; (strong + weak + 1):nch]
        l .*= sqrt(lipid * sum(abs2, a[1:strong]) / sum(abs2, l[carriers]))
        lipid_shift = -3.4e-6 * larmor
        x = zeros(ComplexF64, 50, nch)
        for c in 1:nch
            if c <= strong
                f = f_water + spread * (2hsh(seed, c, 3) - 1)
                x[:, c] .= a[c] .* cis.(2pi * f .* t .+ 2pi * hsh(seed, c, 6)) .+
                           l[c] .* cis.(2pi * (f + lipid_shift) .* t .+ 2pi * hsh(seed, c, 4))
            elseif c <= strong + weak
                x[:, c] .= sqrt(weak_power) .* cis.(2pi * weak_freq .* t .+ 2pi * hsh(seed, c, 5))
            else
                x[:, c] .= l[c] .* cis.(2pi * (f_water + lipid_shift) .* t .+ 2pi * hsh(seed, c, 4))
            end
        end
        x .+= noise .* [complex(hsh(n, c, 100 + seed) - 0.5, hsh(n, c, 200 + seed) - 0.5) for n in 1:50, c in 1:nch]
        return ComplexF32.(x)
    end

    # drift (Hz) of the summed power estimator and of the per-channel peak estimator, at 32768-point zero filling
    summed(A, larmor) = MRSI.spec_summed_power_freq(A; larmor_frequency=larmor, len=32768)
    channel_peaks(A, larmor) = MRSI.spec_max_freq(A; larmor_frequency=larmor, len=32768)

    # PHASCOR scan of a measurement in a file, one navigator per entry, laid out as read_direct expects it
    function phascor_info(navigators, larmor, dir)
        nch = size(first(navigators), 2)
        path = joinpath(dir, "phascor.bin")
        heads = NamedTuple[]
        open(path, "w") do io
            for A in navigators
                start = position(io)
                write(io, vcat(zeros(ComplexF32, 4, nch), A))
                push!(heads, (; data_position=(start, 4 + size(A, 1))))
            end
        end
        general = Dict{Symbol,Any}(:larmor_frequency => larmor)
        phascor = MRSI.ScanInfo(general, Dict{Symbol,Any}(:headers => heads, :filename => path, :n_channels => nch))
        return MRSI.MeasurementInfo(Dict(:PHASCOR => phascor, :ONLINE => MRSI.ScanInfo(general, Dict{Symbol,Any}())))
    end
end

@testsnippet DriftCorrectionInputs begin
    using MRSI, Logging

    hsh(i, c, k) = mod(sin(12.9898i + 78.233c + 37.719k) * 43758.5453, 1)

    # Two repetitions (one circle each) of 2 TIs x 2 averages, one ADC per TI and average, in a file with a navigator
    # block before every ADC but the very first (nothing to correct that one with). One channel, 4 samples after 4
    # leading ones. The ADC dwell is stretched so that these few samples carry a visible phase.
    adc_order = [(1, 1, 1), (1, 2, 1), (1, 1, 2), (1, 2, 2), (2, 1, 1), (2, 2, 1), (2, 1, 2), (2, 2, 2)]   # (repetition, TI, average)
    navigator_drift = [-30.0, 20.0, -10.0, 45.0, 15.0, -25.0, 60.0]   # Hz, the navigator before ADC 2 to 8
    info = Dict{Symbol,Any}(:oversampling_factor => 1, :dwelltime => 16_000_000, :n_channels => 1)

    # file path, the drift with the file position of each navigator, and the headers circles[repetition][TI][average][ADC]
    function drift_correction_inputs(dir)
        path = joinpath(dir, "adcs.bin")
        positions = Int[]
        circles = [[[Any[] for _ in 1:2] for _ in 1:2] for _ in 1:2]
        open(path, "w") do io
            for (a, (rep, ti, ave)) in enumerate(adc_order)
                if a > 1
                    push!(positions, position(io))
                    write(io, zeros(ComplexF32, 8, 1))
                end
                start = position(io)
                write(io, ComplexF32[complex(hsh(a, n, 1) - 0.5, hsh(a, n, 2) - 0.5) for n in 1:8, _ in 1:1])
                ice_param = [0, 0, 0, 0, 0, 8, 0, 0, 2]   # 8 points on the circle, 2 TIs
                push!(circles[rep][ti][ave], MRSI.ScanHeaderVD(nothing, "ONLINE", nothing, ice_param, (start, 8)))
            end
        end
        return path, MRSI.FrequencyDrift(positions, navigator_drift), circles
    end

    # the samples of both TIs of one circle, averaged over its averages, as the reconstruction reads them
    function corrected(path, drift, circle, mode)
        open(path) do io
            [vec(MRSI.read_one_TI_with_frequency_drift_correction(io, circle[ti], info, (mode, drift), circle)) for ti in 1:2]
        end
    end
end

@testitem "frequency drift: summed power finds the line of a navigator" setup = [DriftNavigators] begin
    fid = cis.(2pi * 40 .* (0:49) .* dt)
    @test MRSI.spec_summed_power_freq(fid; larmor_frequency=297.2e6) ≈ -40 atol = 0.5
    @test MRSI.spec_summed_power_freq(reshape(fid, :, 1); larmor_frequency=297.2e6) == MRSI.spec_summed_power_freq(fid; larmor_frequency=297.2e6)
    # the same samples read at another dwell give another frequency
    @test !isapprox(MRSI.spec_summed_power_freq(fid; larmor_frequency=297.2e6, dwelltime=45_000), -40; atol=1)
    @test summed(navigator(larmor_3T; strong=26, f_water=40.0), larmor_3T) ≈ -40 atol = 0.5
    # the sign: a line at -30 Hz is a drift of +30 Hz
    @test summed(navigator(larmor_7T; strong=32, f_water=-30.0), larmor_7T) ≈ 30 atol = 0.5
    # single and double precision data give the same value
    A = navigator(larmor_3T; strong=26, f_water=40.0)
    @test summed(ComplexF64.(A), larmor_3T) == summed(A, larmor_3T)
    @test_throws ErrorException MRSI.spec_summed_power_freq(zeros(ComplexF32, 50, 4); larmor_frequency=larmor_3T)
end

@testitem "frequency drift: channels pinned at the window edge move the per-channel estimate, not the summed power" setup = [DriftNavigators] begin
    # 3T: coils that see scalp lipid but no brain have no water. Their strongest bin in the search window is its first bin,
    # a drift of +209.6 Hz. The 20 % trimmed mean over 26 channels drops 5 per tail, so the sixth pinned channel counts.
    legacy = Float64[]
    new = Float64[]
    for dry in 4:7
        A = navigator(larmor_3T; strong=26 - dry, dry, f_water=40.0, lipid=0.5)
        @test channel_peaks(A[:, end], larmor_3T) ≈ 209.6 atol = 0.1
        push!(legacy, channel_peaks(A, larmor_3T))
        push!(new, summed(A, larmor_3T))
    end
    @test legacy[3] - legacy[2] > 10      # 6 pinned channels instead of 5: one more in the trimmed set
    @test legacy[4] - legacy[3] > 10
    @test all(isapprox.(new, -40; atol=1.5))
    @test maximum(new) - minimum(new) < 1.5
end

@testitem "frequency drift: weak channels at the trim boundary move the per-channel estimate, not the summed power" setup = [DriftNavigators] begin
    # 7T: each coil sees its own region, so the per-channel peaks spread, and a channel with 0.25 % of the power of the
    # others has the same weight in the trimmed mean. Six per tail are trimmed from 32 to 33 channels.
    legacy = Float64[]
    new = Float64[]
    for weak in (6, 7)
        A = navigator(larmor_7T; strong=26, weak, f_water=7.0, spread=10.0, weak_freq=190.0, weak_power=2.5e-3, noise=0.002)
        push!(legacy, channel_peaks(A, larmor_7T))
        push!(new, summed(A, larmor_7T))
    end
    @test abs(legacy[2] - legacy[1]) > 5
    @test new[1] ≈ -6.2 atol = 0.5
    @test abs(new[2] - new[1]) < 0.05
end

@testitem "frequency drift: relative to the first navigators, causal" begin
    x = [10.0, 12.0, 11.0, 13.0, 14.0, 20.0, 30.0]
    # value i minus the mean of the first min(i, 5) values: a running mean until 5 navigators exist, then fixed
    ref = [10.0, 11.0, 11.0, 11.5, 12.0, 12.0, 12.0]
    @test MRSI.drift_relative_to_first(x) ≈ x .- ref
    @test MRSI.drift_relative_to_first(x)[1] == 0
    @test MRSI.drift_relative_to_first(x, 2) ≈ x .- [10.0, 11.0, 11.0, 11.0, 11.0, 11.0, 11.0]
    @test MRSI.drift_relative_to_first([3.0, 5.0]) ≈ [0.0, 1.0]
    @test isempty(MRSI.drift_relative_to_first(Float64[]))
    # a value never depends on a later one
    y = copy(x)
    y[6:end] .= [-50.0, 77.0]
    @test MRSI.drift_relative_to_first(y)[1:5] == MRSI.drift_relative_to_first(x)[1:5]
    # the zero is the reference, so a constant offset of the whole series drops out
    @test MRSI.drift_relative_to_first(x .+ 41.0) ≈ MRSI.drift_relative_to_first(x)
end

@testitem "frequency drift: options of the navigator fit on a measurement" setup = [DriftNavigators] begin
    f_water = [40.0, 42.0, 41.0, 43.0, 44.0, 50.0, 60.0, 70.0]
    navigators = [navigator(larmor_3T; strong=26, f_water=f, lipid=0.5, seed=1) for f in f_water]
    mktempdir() do dir
        info = phascor_info(navigators, larmor_3T, dir)
        default = MRSI.get_frequency_drift_with_positions(info)
        absolute = MRSI.get_frequency_drift_with_positions(info; frequency_drift_reference=:absolute)
        legacy = MRSI.get_frequency_drift_with_positions(info; frequency_drift_estimator=:channel_peaks, frequency_drift_reference=:absolute)

        # the defaults: summed power, relative to the first navigators
        @test MRSI.FREQUENCY_DRIFT_DEFAULTS == (; correction=:first_TI, estimator=:summed_power, reference=:first_navigators)
        @test maximum(abs, absolute.drift .+ f_water) < 3     # the lipid pulls all values by the same 1.9 Hz
        @test default.drift ≈ MRSI.drift_relative_to_first(absolute.drift)
        @test default.drift[1] == 0
        @test default.positions == absolute.positions == legacy.positions
        @test length(unique(default.positions)) == length(f_water)
        @test default.drift ≈ MRSI.drift_relative_to_first(-f_water) atol = 0.5
        # the earlier estimator, as origin/main computes it for these navigators (single precision FFT: a flipped bin
        # of one channel moves it by 0.017 Hz)
        main_series = [-42.0252, -43.9750, -43.0213, -44.9922, -46.0095, -51.9858, -62.0100, -71.9918]
        @test maximum(abs, legacy.drift .- main_series) < 0.1
        # and relative to the first navigators, written out
        relative = MRSI.get_frequency_drift_with_positions(info; frequency_drift_estimator=:channel_peaks)
        @test maximum(abs, relative.drift .- [x - sum(main_series[1:min(i, 5)]) / min(i, 5) for (i, x) in enumerate(main_series)]) < 0.1

        # causal: the first values do not change when later navigators do
        changed = [navigators[1:5]; [navigator(larmor_3T; strong=26, f_water=-80.0, lipid=0.5) for _ in 6:8]]
        later = MRSI.get_frequency_drift_with_positions(phascor_info(changed, larmor_3T, dir))
        @test later.drift[1:5] == default.drift[1:5]
        @test all(later.drift[6:8] .> 100)
    end
    @test_throws ArgumentError MRSI.check_frequency_drift_options(; correction=:per_ti, estimator=:summed_power, reference=:absolute)
    @test_throws ArgumentError MRSI.check_frequency_drift_options(; correction=:first_TI, estimator=:centroid, reference=:absolute)
    @test_throws ArgumentError MRSI.check_frequency_drift_options(; correction=nothing, estimator=:summed_power, reference=:relative)
    @test_nowarn MRSI.check_frequency_drift_options(; correction=nothing, estimator=:channel_peaks, reference=:absolute)
    for correction in MRSI.FREQUENCY_DRIFT_CORRECTIONS
        @test_nowarn MRSI.check_frequency_drift_options(; correction, estimator=:summed_power, reference=:first_navigators)
    end
    # refused before the data are touched
    info = MRSI.read_scan_info("$(@__DIR__)/data/test.dat")
    @test_throws ArgumentError MRSI.handle_prescans(info; frequency_drift_estimator=:peak)
    # the mode used stays among the options, which is where the provenance reads it
    @test MRSI.handle_prescans(info)[:frequency_drift_correction] == :first_TI
    @test MRSI.handle_prescans(info; frequency_drift_correction=:per_circle)[:frequency_drift_correction] == :per_circle
end

@testitem "frequency drift: the first TI of an average gives the drift of all its TIs" begin
    head(position) = (; data_position=(position, 10))
    drifts = MRSI.FrequencyDrift([100, 200, 300, 400], [1.0, 2.0, 3.0, 4.0])
    drift(mode, h, all, ave) = MRSI.frequency_drift_for_average(mode, drifts, h, all, ave)

    # two TIs, one average: a navigator before each TI (positions 100 and 200)
    two_TI = [[[head(150)]], [[head(250)]]]
    @test drift(:per_TI, two_TI[1][1][1], two_TI, 1) == 1
    @test drift(:per_TI, two_TI[2][1][1], two_TI, 1) == 2
    @test drift(:first_TI, two_TI[1][1][1], two_TI, 1) == 1
    @test drift(:first_TI, two_TI[2][1][1], two_TI, 1) == 1
    @test drift(:per_circle_mean, two_TI[2][1][1], two_TI, 1) == 1.5
    @test drift(:per_circle, two_TI[2][1][1], two_TI, 1) == 1

    # two averages of two TIs: each average has its own first TI, unlike :per_circle
    averaged = [[[head(150)], [head(350)]], [[head(250)], [head(450)]]]
    @test [drift(:first_TI, averaged[ti][ave][1], averaged, ave) for ti in 1:2, ave in 1:2] == [1.0 3.0; 1.0 3.0]
    @test [drift(:per_TI, averaged[ti][ave][1], averaged, ave) for ti in 1:2, ave in 1:2] == [1.0 3.0; 2.0 4.0]
    @test [drift(:per_circle, averaged[ti][ave][1], averaged, ave) for ti in 1:2, ave in 1:2] == fill(1.0, 2, 2)
    @test [drift(:per_circle_mean, averaged[ti][ave][1], averaged, ave) for ti in 1:2, ave in 1:2] == fill(2.5, 2, 2)

    # one TI: the first TI is the TI itself, with or without averages
    one_TI = [[[head(150)], [head(350)]]]
    @test [drift(:first_TI, one_TI[1][ave][1], one_TI, ave) for ave in 1:2] == [drift(:per_TI, one_TI[1][ave][1], one_TI, ave) for ave in 1:2] == [1.0, 3.0]

    @test_throws ErrorException drift(:per_tI, two_TI[1][1][1], two_TI, 1)
    @test MRSI.FREQUENCY_DRIFT_DEFAULTS.correction == :first_TI
end

@testitem "frequency drift: corrected samples of the TIs, averages and repetitions" setup = [DriftCorrectionInputs] begin
    # Samples (4 per entry; repetition 1 TI 1, repetition 1 TI 2, repetition 2 TI 1, repetition 2 TI 2) that origin/main
    # produces from these inputs for its three modes, and for :first_TI its :per_TI with the navigator of the first TI
    # of the same average. The first ADC has no navigator before it (drift 0); :per_circle takes that one for repetition 1.
    expected = Dict(
        :per_TI => [
            [0.1973103+0.1460274im, -0.2217495-0.1285537im, -0.01013333+0.3769166im, -0.07957313+0.1512005im],
            [0.1761568-0.1134652im, 0.4242503-0.1579368im, 0.2600998+0.02302511im, -0.2241746-0.1792194im],
            [-0.08672371+0.2647929im, -0.2962581+0.2725504im, 0.1832138+0.1438712im, 0.03023592+0.1727692im],
            [0.09340656-0.3254713im, 0.1250088-0.3284993im, 0.02510161-0.3746812im, 0.3835787-0.09693728im]],
        :first_TI => [
            [0.1973103+0.1460274im, -0.2217495-0.1285537im, -0.01013333+0.3769166im, -0.07957313+0.1512005im],
            [0.1761568-0.1134652im, 0.4173803+0.1752883im, -0.006647872+0.2610323im, 0.2809852-0.05849081im],
            [-0.08672371+0.2647929im, -0.2962581+0.2725504im, 0.1832138+0.1438712im, 0.03023592+0.1727692im],
            [0.09340656-0.3254713im, -0.1047848-0.06176933im, 0.2816186+0.1041068im, -0.01549935-0.1566334im]],
        :per_circle_mean => [
            [0.1973103+0.1460274im, -0.340822+5.799532e-05im, 0.233955+0.3065766im, -0.1888969+0.2355283im],
            [0.1761568-0.1134652im, 0.3696572+0.01226747im, 0.2432021+0.08891813im, -0.01670468-0.08497987im],
            [-0.08672371+0.2647929im, 0.008266211-0.01580752im, 0.1751891-0.2704645im, 0.2478654-0.228139im],
            [0.09340656-0.3254713im, -0.03702014-0.3234875im, -0.3188999-0.2585266im, -0.1933795+0.2959518im]],
        :per_circle => [
            [0.1973103+0.1460274im, -0.3381418-0.04265879im, 0.1503624+0.3551271im, -0.2623357+0.1494511im],
            [0.1761568-0.1134652im, 0.3652048+0.05850106im, 0.2134484+0.1466065im, 0.01575156-0.08516169im],
            [-0.08672371+0.2647929im, 0.01516175-0.009398341im, 0.3214079+0.02322209im, 0.2202408+0.2549091im],
            [0.09340656-0.3254713im, 0.1328037-0.297284im, 0.0729174-0.4040002im, -0.2897316-0.2025802im]],
    )
    mktempdir() do dir
        path, drift, circles = drift_correction_inputs(dir)
        with_logger(NullLogger()) do   # the first ADC has no navigator: that warns
            for (mode, golden) in expected
                got = [corrected(path, drift, circles[rep], mode)[ti] for rep in 1:2 for ti in 1:2]
                for (g, e) in zip(got, golden)
                    @test g ≈ e rtol = 1e-5
                end
            end
        end
    end
end

@testitem "frequency drift: scalp lipid leaking into the search window (3T)" setup = [DriftNavigators] begin
    # At 3T the lipid line (-3.4 ppm, -419 Hz from water) lies only about one main lobe of the 4.5 ms navigator
    # (+-222 Hz) beyond the window edge at -1.7 ppm (-209.6 Hz), so its tail reaches into the window.
    f_water = 40.0

    # The lipid pulls the value by a constant, which the relative reference removes; a common shift of water and lipid is
    # measured one to one, also with lipid as strong as the water peak.
    for lipid in (0.0, 0.5, 1.0, 2.0)
        lo = summed(navigator(larmor_3T; strong=26, f_water=f_water - 20, lipid), larmor_3T)
        hi = summed(navigator(larmor_3T; strong=26, f_water=f_water + 20, lipid), larmor_3T)
        @test hi - lo ≈ -40 atol = 0.3
        @test (lo + hi) / 2 ≈ -f_water atol = 3
    end

    # A change of the lipid content during the scan (motion) moves the value, by a few Hz for a threefold change
    jumps = map(1:12) do seed
        before = summed(navigator(larmor_3T; strong=26, f_water, lipid=0.5, seed), larmor_3T)
        after = summed(navigator(larmor_3T; strong=26, f_water, lipid=1.5, seed), larmor_3T)
        after - before
    end
    @test 1 < maximum(abs, jumps) < 6

    # Lipid as strong as the water at the window edge: the peak is a line below the window and not water. That is
    # flagged; the drift is some 270 Hz off (the centroid around the window edge).
    for lipid in (0.3, 2.0)
        peak = MRSI.summed_power_peak(navigator(larmor_3T; strong=26, f_water=100.0, lipid); larmor_frequency=larmor_3T, len=32768)
        @test !peak.at_window_start
        @test peak.drift ≈ -100 atol = 3
    end
    A = navigator(larmor_3T; strong=26, f_water=100.0, lipid=20.0)
    peak = MRSI.summed_power_peak(A; larmor_frequency=larmor_3T, len=32768)
    @test peak.at_window_start
    @test peak.drift - (-100) > 200
    mktempdir() do dir
        info = phascor_info([A, A], larmor_3T, dir)
        @test_logs (:warn, r"2 of 2 navigators have their strongest line at the lower edge of the search window") MRSI.get_frequency_drift_with_positions(info)
    end
end

@testitem "frequency drift: water within the window is found exactly" setup = [DriftNavigators] begin
    # The +-150 Hz of the centroid fit between the window edge (-209.6 Hz at 3T) and the line for water from -60 Hz
    # upwards; closer to the edge the centroid is cut by the window and pulled away from it (about 9 Hz at -100 Hz).
    for f_water in (-50.0, 0.0, 50.0, 100.0, 150.0)
        @test summed(navigator(larmor_3T; strong=26, f_water), larmor_3T) ≈ -f_water atol = 0.5
    end
    @test summed(navigator(larmor_3T; strong=26, f_water=-40.0), larmor_3T) - summed(navigator(larmor_3T; strong=26, f_water=-10.0), larmor_3T) ≈ 30 atol = 0.5
end

@testitem "frequency drift: the centroid takes the power within +-150 Hz of the strongest bin" setup = [DriftNavigators] begin
    # A line at 0 Hz in channel 1 and one at +220 Hz with 98 % of its power in channel 2: the strongest bin is at 0 Hz and
    # the line at 220 Hz reaches into the +-150 Hz around it only with its flank. A centroid whose bounds follow its own
    # result would creep towards that line (to a drift of -40 Hz instead of -16 Hz). Expected from the summed power
    # spectrum by direct summation over the bins.
    len = 16384
    x = ComplexF64[ones(50) 0.99 .* cis.(2pi * 220 .* (0:49) .* dt)]
    df = 1 / (len * dt)
    bins = round(Int, -400 / df):round(Int, 600 / df)
    power = [sum(c -> abs2(sum(n -> x[n + 1, c] * cis(-2pi * k * n / len), 0:49)), 1:2) for k in bins]
    peak = bins[argmax(power)]
    @test abs(peak) <= 1     # the flank of the weak line tips the strongest bin to +1
    inside = abs.(bins .- peak) .<= round(Int, 150 / df)
    centroid = sum(bins[inside] .* power[inside]) / sum(power[inside]) * df     # Hz
    @test centroid ≈ 16.3 atol = 0.2
    @test MRSI.spec_summed_power_freq(x; larmor_frequency=larmor_7T) ≈ -centroid atol = 1e-6
    # the same with the channels swapped, and with the weak line at -220 Hz
    @test MRSI.spec_summed_power_freq(x[:, [2, 1]]; larmor_frequency=larmor_7T) ≈ -centroid atol = 1e-6
    @test MRSI.spec_summed_power_freq(conj.(x); larmor_frequency=larmor_7T) ≈ centroid atol = 1e-6
end

@testitem "frequency drift: lipid is far outside the search window at 7T" setup = [DriftNavigators] begin
    # -3.4 ppm is -1010 Hz from water, 505 Hz beyond the window edge: even a lipid peak ten times the water changes the
    # value by less than 1 Hz
    clean = summed(navigator(larmor_7T; strong=32, f_water=7.0), larmor_7T)
    fat = summed(navigator(larmor_7T; strong=32, f_water=7.0, lipid=10.0), larmor_7T)
    @test clean ≈ -7 atol = 0.5
    @test abs(fat - clean) < 1
end
