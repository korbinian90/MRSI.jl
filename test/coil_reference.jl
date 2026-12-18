using TestItemRunner

@testsnippet CoilReferenceData begin
    using MRSITwix
    using MRSI
    datfile = "$(@__DIR__)/data/test.dat"

    # test.dat with other protocol settings, and the scans it is given (the reference scan of test.dat is not among them)
    function measurement(; scans=(:mrsi,), general=(;))
        info = read_scan_info(datfile)
        online = info[:mrsi]
        changed = merge(online.general, Dict{Symbol,Any}(pairs(general)))
        pool = Dict(:mrsi => online, :reference => info[:reference], :prescan => online)
        return MRSI.MeasurementInfo(Dict(s => MRSI.ScanInfo(changed, pool[s].individual) for s in scans))
    end

    # the same scan with another grid, partition count or FID length, as a finer or odd prescan
    function regridded(scan; n_frequency=scan[:n_frequency], n_part=scan[:n_part], n_fid=scan[:n_fid])
        individual = merge(scan.individual, Dict{Symbol,Any}(:n_frequency => n_frequency, :n_part => n_part, :n_fid => n_fid))
        return MRSI.ScanInfo(scan.general, individual)
    end
end

@testitem "the protocol's combination settings are read from the header" setup = [CoilReferenceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    @test info[:coil_combine_setting] == 0              # absent alFree[5] is 0, auto
    @test info[:uncombined_images] === false
    @test info[:protocol_n_fid_patref] == info[:reference][:n_fid]
end

@testitem "the combination settings of the raw protocol" begin
    using MRSITwix
    using MRSI
    twix(; free=Any[], meas=Dict(), yaps=Dict(), name="csi_fid_ViennaCrt") =
        Dict("MeasYaps" => merge(Dict("sWipMemBlock" => Dict("alFree" => free), "tSequenceFileName" => name), yaps),
             "Meas" => meas)
    alfree5(value) = Any[Dict(), Dict(), Dict(), Dict(), Dict(), value]
    @test MRSITwix.coil_combine_setting(twix()) == 0
    @test MRSITwix.coil_combine_setting(twix(; free=alfree5(2))) == 2
    @test MRSITwix.coil_combine_setting(twix(; free=alfree5(0x80000001))) == 0x80000001

    # 1H scans acquired with DMI sequences wrote other values into alFree[5] and mean no combination
    backslash = Char(92)
    for name in ("fn_bs_dw_crt_v2", "%CustomerSeq%$(backslash)fn_bs_dw_crt_v2", "fn_csi_DMI_b", "C:/seq/fn_csi_DMI_b")
        @test MRSITwix.coil_combine_setting(twix(; free=alfree5(0x80000001), name)) == 2
        @test MRSITwix.coil_combine_setting(twix(; free=alfree5(3), name)) == 2
        @test MRSITwix.coil_combine_setting(twix(; free=alfree5(1), name)) == 1
    end
    @test MRSITwix.coil_combine_setting(twix(; free=alfree5(-1), name="fn_csi_but_not_the_family")) == -1

    # an empty ucUncombImages is the default, a set one is read from either copy of the protocol
    @test !MRSITwix.uncombined_images(twix(; meas=Dict("ucUncombImages" => Int64[])))
    @test MRSITwix.uncombined_images(twix(; meas=Dict("ucUncombImages" => Int64[1])))
    @test MRSITwix.uncombined_images(twix(; yaps=Dict("ucUncombImages" => 1)))
    @test !MRSITwix.uncombined_images(twix(; yaps=Dict("ucUncombImages" => 0)))
end

@testitem "coil_combine_mode: the four modes" begin
    for mode in 0:3
        @test MRSI.coil_combine_mode(mode) == mode
    end
    @test_throws ArgumentError MRSI.coil_combine_mode(0x80000001)
    @test_throws ArgumentError MRSI.coil_combine_mode(-1)
    @test_throws r"The coil combination mode 4 is none of" MRSI.coil_combine_mode(4)
end

@testitem "coil_combination_requested: when the protocol asks for the combination" begin
    requested(; proton=true, uncombined_images=false, mode=0, patref_expected=true, n_channels=4, prescan_usable=false) =
        MRSI.coil_combination_requested(; proton, uncombined_images, mode, patref_expected, n_channels, prescan_usable)

    # a patref is expected: combine, in the modes that do
    for mode in (0, 1, 3), n_channels in (1, 4)
        @test requested(; mode, n_channels)
    end
    # not for another nucleus, with uncombined images requested, or in mode 2, whatever else holds
    @test !requested(; proton=false, mode=1)
    @test !requested(; uncombined_images=true, mode=1)
    for patref_expected in (true, false), n_channels in (1, 4)
        @test !requested(; mode=2, patref_expected, n_channels)
        @test !requested(; mode=1, uncombined_images=true, patref_expected, n_channels)
    end
    # MUSICAL off, no patref: the prescan is the expected reference; a single channel in auto mode takes it when it
    # can be the reference, and needs none otherwise
    @test requested(; patref_expected=false, mode=0, n_channels=4)
    @test !requested(; patref_expected=false, mode=0, n_channels=1)
    @test requested(; patref_expected=false, mode=0, n_channels=1, prescan_usable=true)
    @test !requested(; mode=2, patref_expected=false, n_channels=1, prescan_usable=true)
    @test requested(; patref_expected=false, mode=1, n_channels=1)
    @test requested(; patref_expected=false, mode=3, n_channels=1)
end

@testitem "protocol_combines_channels reads the protocol and the scans of a measurement" setup = [CoilReferenceData] begin
    patref = measurement(; scans=(:mrsi, :reference))
    @test MRSI.protocol_combines_channels(patref)
    @test !MRSI.protocol_combines_channels(measurement(; scans=(:mrsi, :reference), general=(; uncombined_images=true)))
    @test !MRSI.protocol_combines_channels(measurement(; scans=(:mrsi, :reference), general=(; coil_combine_setting=2)))
    @test !MRSI.protocol_combines_channels(measurement(; scans=(:mrsi, :reference), general=(; gyromagnetic_ratio=6.536)))

    # one channel, MUSICAL off ([7] = 0) in auto mode passes on; the announcement of a patref that was not acquired
    # (a stale [7]) keeps the prescan as the expected reference
    off = (; protocol_n_fid_patref=0)
    @test !MRSI.protocol_combines_channels(measurement(; general=off))
    @test MRSI.protocol_combines_channels(measurement())
    @test MRSI.protocol_combines_channels(measurement(; general=(; off..., coil_combine_setting=1)))
    @test MRSI.protocol_combines_channels(measurement(; general=(; off..., n_channels=4)))
    # a patref in the measurement is expected whatever the protocol announces
    @test MRSI.protocol_combines_channels(measurement(; scans=(:mrsi, :reference), general=off))
end

@testitem "the prescan is the coil reference on the MRSI grid or resampled from a finer one" setup = [CoilReferenceData] begin
    using MRSITwix
    online = read_scan_info(datfile)[:mrsi]
    n = online[:n_frequency]
    problem(prescan, mrsi=online) = MRSI.prescan_choice_problem(MRSI.MeasurementInfo(Dict(:mrsi => mrsi, :prescan => prescan)))

    @test isnothing(problem(online))
    @test isnothing(problem(regridded(online; n_frequency=2n)))
    @test isnothing(problem(regridded(online; n_part=3)))
    @test isnothing(problem(regridded(online; n_frequency=2n, n_part=3)))

    # a finer MRSI than prescan, an even number of MRSI partitions, a prescan without point 2
    @test occursin("coarser", problem(regridded(online; n_frequency=n ÷ 2)))
    @test occursin("even number of partitions (2)", problem(regridded(online; n_part=2), regridded(online; n_part=2)))
    @test occursin("1 FID points", problem(regridded(online; n_fid=1)))
    # no prescan at all
    @test occursin("no prescan", MRSI.prescan_choice_problem(MRSI.MeasurementInfo(Dict(:mrsi => online))))
end

@testitem "no coil reference: the single channel passes on, several channels are refused" setup = [CoilReferenceData] begin
    kw = (; do_noise_decorrelation=false, n_compressed_coils=0)
    two_channels = (; channel_mixing_matrix=ComplexF32[1 0.5im])

    # one channel, nothing to combine with: the online reconstruction passes it on, with the channel axis of the combined layout
    online_only = measurement()
    single = @test_logs (:warn, r"single channel needs no coil reference") match_mode=:any MRSI.reconstruct_online(online_only; kw..., combine=true)
    uncombined = MRSI.reconstruct_online(online_only; kw..., combine=false)[:mrsi][1]
    @test single[:mrsi][1] == dropdims(uncombined; dims=5)

    # several channels: no data-derived substitute, and the error names the way out
    err = try
        MRSI.reconstruct_online(online_only; kw..., two_channels...)
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("no reference scan", err.msg) && occursin("combine=false", err.msg)

    # asked not to combine, they are kept, and a prescan on the MRSI grid is their reference
    @test size(MRSI.reconstruct_online(online_only; kw..., two_channels..., combine=false)[:mrsi][1]) == (16, 16, 1, 144, 2)
    with_prescan = measurement(; scans=(:mrsi, :prescan))
    combined = MRSI.reconstruct_online(with_prescan; kw..., two_channels...)[:mrsi][1]
    @test size(combined) == (16, 16, 1, 144)
    @test combined == MRSI.reconstruct_online(with_prescan; kw..., two_channels..., coil_reference=:prescan)[:mrsi][1]
end

@testitem "one channel without a reference scan is combined against the prescan" setup = [CoilReferenceData] begin
    kw = (; do_noise_decorrelation=false, n_compressed_coils=0)
    reco(info; extra...) = MRSI.reconstruct_online(info; kw..., extra...)[:mrsi][1]
    passed_on = dropdims(reco(measurement(); combine=false); dims=5)

    # a reference scan the protocol announces but the measurement lacks, and none announced
    for general in ((;), (; protocol_n_fid_patref=0))
        info = measurement(; scans=(:mrsi, :prescan), general)
        @test MRSI.protocol_combines_channels(info)
        combined = reco(info)
        @test size(combined) == (16, 16, 1, 144)
        @test combined == reco(info; coil_reference=:prescan)
        @test combined != passed_on
        # the combination is one factor per voxel
        factor = passed_on[:, :, :, [3]] ./ combined[:, :, :, [3]]
        @test passed_on ≈ combined .* factor rtol = 1e-4
    end
    @test_logs (:warn, r"announces a reference scan that was not acquired") match_mode=:any reco(measurement(; scans=(:mrsi, :prescan)))
    logs, _ = Test.collect_test_logs(() -> reco(measurement(; scans=(:mrsi, :prescan), general=(; protocol_n_fid_patref=0))))
    @test !any(l -> occursin("not acquired", string(l.message)), logs)
    # also when the prescan is asked for, and only while the reference scan is missing
    @test_logs (:warn, r"announces a reference scan that was not acquired") match_mode=:any reco(measurement(; scans=(:mrsi, :prescan)); coil_reference=:prescan)
    logs, _ = Test.collect_test_logs(() -> reco(measurement(; scans=(:mrsi, :reference, :prescan)); coil_reference=:prescan))
    @test !any(l -> occursin("not acquired", string(l.message)), logs)

    # a finer prescan is its reference as well
    finer = measurement(; scans=(:mrsi, :prescan), general=(; protocol_n_fid_patref=0))
    finer = MRSI.MeasurementInfo(Dict(:mrsi => finer[:mrsi], :prescan => regridded(finer[:prescan]; n_frequency=32)))
    @test MRSI.protocol_combines_channels(finer)
end

@testitem "a prescan whose circles lack ADCs is left out, and an error in strict mode" setup = [ReadoutCopy] begin
    using MRSITwix
    using MRSI
    filename = "$(@__DIR__)/data/test.dat"
    parameters, readouts = MRSITwix.read_measurement(filename)
    # no reference scan, and the MRSI readouts again as the prescan, before them
    scans = [[changed(r; type=:prescan) for r in readouts if r.type == :mrsi]; filter(r -> r.type != :reference, readouts)]
    for (prescan, mrsi) in (:prescan_n_frequency => :n_frequency, :prescan_n_part => :n_part, :prescan_n_fid => :n_fid,
                            :prescan_dwelltime => :dwelltime)
        parameters[prescan] = parameters[mrsi]
    end
    complete = MRSI.measurement_info(parameters, scans; filename)
    @test haskey(complete, :prescan) && isnothing(MRSI.prescan_choice_problem(complete))

    # parameters that state twice the FID points the prescan ADCs hold
    parameters[:prescan_n_fid] *= 2
    short = @test_logs (:warn, r"prescan left out, the reconstruction continues without it: \d+ of its \d+ circles lack ADCs") match_mode=:any MRSI.measurement_info(parameters, scans; filename)
    @test !haskey(short, :prescan)
    @test occursin("the prescan is left out", MRSI.prescan_choice_problem(short))
    @test any(startswith("prescan left out: "), MRSI.old_headers_applied(short[:mrsi]))
    @test !any(startswith("prescan left out"), MRSI.old_headers_applied(complete[:mrsi]))
    @test_throws r"prescan: \d+ of its \d+ circles lack ADCs" MRSI.measurement_info(parameters, scans; filename, strict=true)

    # the single channel then passes on uncombined
    kw = (; do_noise_decorrelation=false, n_compressed_coils=0)
    passed_on = MRSI.reconstruct_online(short; kw...)[:mrsi][1]
    @test passed_on == dropdims(MRSI.reconstruct_online(short; kw..., combine=false)[:mrsi][1]; dims=5)
    @test passed_on != MRSI.reconstruct_online(complete; kw...)[:mrsi][1]
end

@testitem "reconstruct_online combines the channels as the protocol asks" setup = [CoilReferenceData] begin
    kw = (; do_noise_decorrelation=false, n_compressed_coils=0)
    patref = (:mrsi, :reference)
    combined(info; extra...) = MRSI.reconstruct_online(info; kw..., extra...)[:mrsi][1]

    # with a patref the default is the combination, as before
    reference = combined(measurement(; scans=patref))
    @test size(reference) == (16, 16, 1, 144)
    @test reference == combined(measurement(; scans=patref); combine=true)

    # uncombined images and mode 2 keep the channel axis, and combine=true wins over the protocol
    for general in ((; uncombined_images=true), (; coil_combine_setting=2))
        info = measurement(; scans=patref, general)
        @test MRSI.no_combination_cause(info) == (haskey(general, :uncombined_images) ?
            "uncombined images are requested" : "the protocol's combination mode 2 asks for no combination")
        @test size(combined(info)) == (16, 16, 1, 144, 1)
        @test combined(info) == combined(info; combine=false)
        @test combined(info; combine=true) == reference
    end

    # a patref in the measurement is combined with whatever the protocol announces about it,
    # and one channel without a patref announced is passed on as it is
    @test combined(measurement(; scans=patref, general=(; protocol_n_fid_patref=0))) == reference
    passed_on = combined(measurement(; general=(; protocol_n_fid_patref=0)))
    @test size(passed_on) == (16, 16, 1, 144, 1)
    @test passed_on == combined(measurement(); combine=false)
    @test isnothing(MRSI.no_combination_cause(measurement(; scans=patref)))
    @test isnothing(MRSI.no_combination_cause(measurement(; general=(; coil_combine_setting=2, gyromagnetic_ratio=6.536))))
end

@testitem "a drift correction without drift readouts is warned about once" setup = [CoilReferenceData] begin
    using Logging
    kw =(; do_noise_decorrelation=false, n_compressed_coils=0)
    text = "Frequency drift correction requested, but no drift readouts arrived: no drift correction"
    requested = measurement(; scans=(:mrsi, :reference), general=(; protocol_do_freq_drift_correction=true))
    @test_logs (:warn, text) match_mode = :any MRSI.reconstruct_online(requested; kw...)
    off = measurement(; scans=(:mrsi, :reference), general=(; protocol_do_freq_drift_correction=false))
    logger = Test.TestLogger()
    Logging.with_logger(() -> MRSI.reconstruct_online(off; kw...), logger)
    @test !any(r -> r.message == text, logger.logs)
    logger = Test.TestLogger()
    Logging.with_logger(() -> MRSI.reconstruct_online(requested; kw..., frequency_drift_correction=nothing), logger)
    @test !any(r -> r.message == text, logger.logs)
end

@testitem "several channels the protocol keeps uncombined are warned about with the cause" setup = [CoilReferenceData] begin
    info = measurement(; scans=(:mrsi, :reference), general=(; coil_combine_setting=2))
    @test_logs (:warn, "Coil combination off: the protocol's combination mode 2 asks for no combination. The 4 channels stay uncombined, " *
                       "and FIRE maps coil-combined data only") MRSI.warn_no_combination(info, false, 4)
    @test_logs MRSI.warn_no_combination(info, false, 1)
    @test_logs MRSI.warn_no_combination(info, true, 4)
    @test_logs MRSI.warn_no_combination(measurement(; scans=(:mrsi, :reference)), false, 4)
end

@testitem "explicit weights or a named reference are a request to combine, in the plan and in the reconstruction" setup = [CoilReferenceData] begin
    patref = (:mrsi, :reference)
    mode_2 = measurement(; scans=patref, general=(; coil_combine_setting=2))
    weights = ones(ComplexF32, 16, 16, 1, 1, 1)

    @test !MRSI.default_combine(mode_2)
    @test !MRSI.default_combine(mode_2; coil_reference=:auto)
    @test MRSI.default_combine(mode_2; coil_weights=weights)
    @test MRSI.default_combine(mode_2; coil_reference=:refscan)

    # the plan resolves the same default as the reconstruction
    @test !reconstruction_plan(:online, mode_2).combine
    @test isnothing(reconstruction_plan(:online, mode_2).coil_source)
    @test reconstruction_plan(:online, mode_2; coil_weights=weights).coil_source === :supplied
    @test reconstruction_plan(:online, mode_2; combine=true).coil_source === :refscan
    @test reconstruction_plan(:online, measurement(; scans=patref)).coil_source === :refscan

    kw = (; do_noise_decorrelation=false, n_compressed_coils=0)
    combined = MRSI.reconstruct_online(mode_2; kw..., coil_weights=weights)[:mrsi][1]
    @test size(combined) == (16, 16, 1, 144)
    @test combined == MRSI.reconstruct_online(mode_2; kw..., combine=true, coil_weights=weights)[:mrsi][1]
    @test size(MRSI.reconstruct_online(mode_2; kw...)[:mrsi][1]) == (16, 16, 1, 144, 1)
    @test size(MRSI.reconstruct_online(mode_2; kw..., coil_reference=:refscan)[:mrsi][1]) == (16, 16, 1, 144)
end

@testitem "another nucleus is never combined, and does not read the combination mode" setup = [CoilReferenceData] begin
    deuterium = (; gyromagnetic_ratio=6.536, coil_combine_setting=4)
    @test !MRSI.protocol_combines_channels(measurement(; scans=(:mrsi, :reference), general=deuterium))
    # for 1H a value that is no mode is an error, as in the online reconstruction
    @test_throws ArgumentError MRSI.protocol_combines_channels(measurement(; general=(; coil_combine_setting=4)))
end

@testitem "the channels of the data decide whether a single channel passes on, and the check comes first" setup = [CoilReferenceData] begin
    online_only = measurement(; general=(; n_channels=4, n_compressed_coils=4))
    info = online_only
    @test MRSI.data_channels(info) == 4
    @test MRSI.data_channels(info; n_compressed_coils=3) == 3
    @test MRSI.data_channels(info; n_compressed_coils=0) == 4
    @test MRSI.data_channels(info; n_compressed_coils=:from_dat) == 4
    @test MRSI.data_channels(info; channel_mixing_matrix=ones(ComplexF32, 4, 2)) == 2
    @test MRSI.data_channels(measurement(; general=(; n_channels=4, n_compressed_coils=2))) == 2

    # the identity bypasses the compression, as it does in handle_prescans, and so does a direct call without a matrix
    compressed = measurement(; general=(; n_channels=4, n_compressed_coils=1))
    @test MRSI.data_channels(compressed) == 1
    @test MRSI.data_channels(compressed; channel_mixing_matrix=MRSI.I) == 4
    @test_throws r"4 channels have no coil reference" MRSI.reconstruct_repetition(compressed, 1)

    # a mixing matrix to one channel leaves nothing to combine, also in the plan
    @test reconstruction_plan(:online, online_only; data_channels=1).coil_source === :single_channel
    @test_throws r"4 channels have no coil reference" reconstruction_plan(:online, online_only)

    # several channels without a reference fail before the coil compression is calculated (which needs a prescan)
    @test_throws r"3 channels have no coil reference" MRSI.reconstruct_online(online_only; n_compressed_coils=3)
end

@testitem "coil compression needs the prescan, not the drift readouts, as in the online reconstruction" begin
    # a protocol with the drift correction off has no drift readouts
    @test MRSI.compressed_coil_count(10, 32, (:noise, :mrsi, :prescan)) == 10
    @test MRSI.compressed_coil_count(10, 32, (:noise, :mrsi, :reference, :prescan, :freqdrift)) == 10
    @test (@test_logs (:warn, r"no prescan: keeping all 32") MRSI.compressed_coil_count(10, 32, (:mrsi, :freqdrift))) == 32
    # no compression asked for, or not to fewer channels
    for n in (0, 32, 40)
        @test (@test_logs MRSI.compressed_coil_count(n, 32, (:mrsi, :prescan))) == 32
    end
end

@testitem "reconstruct_online warns of a missing reference scan only when the protocol announces one" setup = [CoilReferenceData] begin
    without_reference(general) = MRSI.reconstruct_online(measurement(; general); do_noise_decorrelation=false,
                                                         n_compressed_coils=0, combine=false)
    @test_logs (:warn, "No reference scan in this measurement: no reference scan is returned") match_mode=:any without_reference((;))
    logs, _ = Test.collect_test_logs(() -> without_reference((; protocol_n_fid_patref=0)))
    @test !any(l -> occursin("no reference scan is returned", string(l.message)), logs)
end
