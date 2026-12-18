using TestItemRunner
@testitem "reconstruct" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    image = reconstruct(file)
    @test size(image) == (16, 16, 1, 144)
end

@testitem "ADCs past those a circle needs are not read" begin
    using MRSITwix
    struct Unreadable end
    MRSI.read_samples(_, ::Unreadable, ::MRSI.Readout) = error("a surplus ADC was read")
    filename = "$(@__DIR__)/data/test.dat"
    parameters, readouts = MRSITwix.read_measurement(filename)
    # the first of the six ADCs of each reference TI holds all its FID points
    surplus(r) = r.type === :reference && r.adc > 1
    unreadable = [surplus(r) ? MRSI.Readout(; (f => getfield(r, f) for f in fieldnames(MRSI.Readout) if f !== :data)...,
                                            data=Unreadable()) : r for r in readouts]
    reference(rs) = reconstruct_online(MRSI.measurement_info(parameters, rs; filename); combine=false)[:reference_uncombined][1]
    @test any(surplus, readouts)
    @test reference(unreadable) == reference(readouts)
end

@testitem "reconstruct_online hands the prescan over without the Hamming windows" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = MRSITwix.read_scan_info(file)
    # test.dat has no prescan of its own, so its water reference stands in for one
    with_prescan = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi], :reference => info[:reference], :prescan => info[:reference]))
    kw = (; do_noise_decorrelation=false, n_compressed_coils=0)

    reco = MRSI.reconstruct_online(with_prescan; kw...)
    prescan = reco[:prescan][1]
    # the reference scan of the same data keeps its filter
    filtered = MRSI.combine_prescan(reco[:reference_uncombined][1])
    unfiltered = MRSI.reconstruct_online(with_prescan; kw..., do_hamming_filter=false, do_hamming_filter_z=false)[:prescan][1]

    @test unfiltered != filtered
    @test prescan == unfiltered
    # pipeline_cli passes both filters explicitly
    @test MRSI.reconstruct_online(with_prescan; kw..., do_hamming_filter=true, do_hamming_filter_z=true)[:prescan][1] == unfiltered
end

@testitem "reconstruct_online combines with the prescan, which stays unfiltered towards FIRE" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = MRSITwix.read_scan_info(file)
    # a measurement without a reference scan, whose prescan is the scan itself
    without_patref = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi], :prescan => info[:mrsi]))
    kw = (; do_noise_decorrelation=false, n_compressed_coils=0)

    reco = MRSI.reconstruct_online(without_patref; kw...) # the prescan is on the MRSI grid, so it is the reference
    @test !haskey(reco, :reference)
    @test reco[:mrsi][1] == MRSI.reconstruct_online(without_patref; kw..., coil_reference=:prescan)[:mrsi][1]
    uncombined = MRSI.reconstruct_online(without_patref; kw..., combine=false)
    reference = MRSI.prescan_coil_reference(without_patref; online=true)
    @test reco[:mrsi][1] == MRSI.coil_combine(uncombined[:mrsi][1], reference; ref_point_for_combine=2)

    # the reference copy carries the MRSI's filter, the prescan handed on does not
    unfiltered = MRSI.reconstruct_online(without_patref; kw..., combine=false, do_hamming_filter=false,
                                           do_hamming_filter_z=false)[:prescan][1]
    @test reco[:prescan][1] == unfiltered
    @test MRSI.combine_prescan(reference) != unfiltered
end

@testitem "unfiltered_prescan_kw switches both Hamming windows off" begin
    kw = Dict{Symbol,Any}(:do_hamming_filter => true, :do_hamming_filter_z => :online, :ref_point_for_combine => 5)
    unfiltered = MRSI.unfiltered_prescan_kw(kw)
    @test unfiltered[:do_hamming_filter] === false
    @test unfiltered[:do_hamming_filter_z] === false
    @test unfiltered[:ref_point_for_combine] == 5
    @test kw[:do_hamming_filter] === true
end

@testitem "reconstruct without a reference scan passes a single channel on and refuses several" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSITwix.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => scan_info[:mrsi]))

    # one channel needs no coil reference: its data come back unchanged, not weighted by themselves
    uncombined = MRSI.reconstruct_repetition(online_only, 1; combine=false)
    csi = @test_logs (:warn, r"single channel needs no coil reference") match_mode=:any MRSI.reconstruct_repetition(online_only, 1)
    @test size(csi) == (16, 16, 1, 144)
    @test csi == dropdims(uncombined; dims=5)

    # several channels would need a reference of their own, which the online reconstruction does not replace by the data
    two_channels = (; channel_mixing_matrix=ComplexF32[1 0.5im])
    @test_throws r"2 channels have no coil reference" MRSI.reconstruct_repetition(online_only, 1; two_channels...)
    @test size(MRSI.reconstruct_repetition(online_only, 1; two_channels..., combine=false)) == (16, 16, 1, 144, 2)
    @test_throws ArgumentError MRSI.reconstruct_repetition(online_only, 1; coil_reference=:refscan)

    # the B0 field map has nothing to be estimated on
    @test_throws ArgumentError MRSI.reconstruct_repetition(online_only, 1; do_B0_correction=true)
end

@testitem "plan: where the coil weights come from, in the online reconstruction's order" begin
    source(combine, weights, refscan, reference, problem, n_channels) =
        MRSI.coil_weight_source(combine, weights, refscan, reference, problem, n_channels)
    # not combined, or weights from the caller
    @test isnothing(source(false, true, true, :auto, nothing, 4))
    @test source(true, true, false, :auto, "no prescan", 4) === :supplied
    # patref > prescan > a single channel on its own > nothing
    @test source(true, false, true, :auto, nothing, 4) === :refscan
    @test source(true, false, false, :auto, nothing, 4) === :prescan
    @test source(true, false, false, :auto, "no prescan", 1) === :single_channel
    @test source(true, false, false, :auto, "no prescan", 4) === :unavailable
    # insisting on one of them
    @test source(true, false, true, :prescan, nothing, 4) === :prescan
    @test source(true, false, true, :refscan, nothing, 4) === :refscan
    @test source(true, true, true, :prescan, nothing, 4) === :supplied
    @test isnothing(source(false, false, true, :prescan, nothing, 4))
    @test isnothing(MRSI.check_coil_reference(:auto))
    @test isnothing(MRSI.check_coil_reference(:prescan))
    @test isnothing(MRSI.check_coil_reference(:refscan))
    @test_throws ArgumentError MRSI.check_coil_reference(:patref)
    # a scan is only required where it is the source
    @test isnothing(MRSI.check_reference_source(:refscan, false, true))
    @test isnothing(MRSI.check_reference_source(:prescan, true, false))
    @test isnothing(MRSI.check_reference_source(:supplied, false, false))
    @test isnothing(MRSI.check_reference_source(nothing, false, false))
    @test_throws ArgumentError MRSI.check_reference_source(:prescan, false, true)
    @test_throws ArgumentError MRSI.check_reference_source(:refscan, true, false)
    @test isnothing(MRSI.check_B0_reference(false, false))
    @test_throws ArgumentError MRSI.check_B0_reference(true, false)
end

@testitem "reconstruct with externally supplied coil-combine weights" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSITwix.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => scan_info[:mrsi]))

    uncombined = MRSI.reconstruct_repetition(online_only, 1; combine=false)
    # Stand-in for the weights a water-reference pass would hand over.
    weights = uncombined[:, :, :, [1], :]

    combined = MRSI.reconstruct_repetition(online_only, 1; coil_weights=weights)

    @test size(combined) == size(uncombined)[1:4]
    # supplied weights, or no combination, do not need the prescan that coil_reference names
    @test MRSI.reconstruct_repetition(online_only, 1; coil_weights=weights, coil_reference=:prescan) == combined
    @test MRSI.reconstruct_repetition(online_only, 1; combine=false, coil_reference=:prescan) == uncombined
    # the normalisation is applied when the weights are used, so supplying them
    # gives the same result as deriving them from a reference of its own
    @test combined ≈ apply_coil_weights_and_combine(uncombined, weights)
end

@testitem "reconstruct_uncombined passes a failure on" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSITwix.read_scan_info(file)

    # an integer array cannot hold the complex samples
    @test_throws Exception MRSI.reconstruct_uncombined(scan_info; scans=[:reference], datatype=Int)
end

@testitem "lipid_decon without a reference scan needs a brain_mask" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSITwix.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => scan_info[:mrsi]))

    @test_throws ArgumentError MRSI.reconstruct_repetition(online_only, 1; lipid_decon=:L2)
end

@testitem "coil compression without a noise scan" begin
    general = Dict{Symbol,Any}(:n_channels => 4, :n_compressed_coils => 4)
    scan_info = MRSI.MeasurementInfo(
        Dict(:mrsi => MRSI.ScanInfo(general, Dict{Symbol,Any}()))
    )

    @test !haskey(scan_info, :noise)
    @test (@test_logs (:warn, r"No noise scan") MRSI.coil_compression_and_noise_decorrelation(scan_info)) == MRSI.I(4)
    @test MRSI.coil_compression_and_noise_decorrelation(scan_info, :from_dat, false) == MRSI.I(4)
    # asked for explicitly, it has to run
    @test_throws ArgumentError MRSI.coil_compression_and_noise_decorrelation(scan_info, :from_dat, true)
end

@testitem "noise decorrelation divides one channel by the noise sigma, as the online reconstruction does" begin
    # 18 points before point 19, then noise of magnitude m
    m, n_noise = 2.0f0, 1000
    samples = reshape(vcat(fill(ComplexF32(1e3), 18), [m * cis(Float32(2pi * k / 7)) for k in 1:n_noise]), :, 1)
    noise = MRSI.ScanInfo(Dict{Symbol,Any}(:filename => nothing, :n_channels => 1),
                          Dict{Symbol,Any}(:headers => [MRSI.Readout(; type=:noise, n_samples=size(samples, 1), data=samples)]))
    general = Dict{Symbol,Any}(:n_channels => 1, :n_compressed_coils => 1)
    scan_info = MRSI.MeasurementInfo(Dict(:mrsi => MRSI.ScanInfo(general, Dict{Symbol,Any}()), :noise => noise))

    # sigma^2 = 0.5 * mean |n|^2 from point 19
    @test only(MRSI.coil_compression_and_noise_decorrelation(scan_info)) ≈ sqrt(2) / m rtol = 1e-6
end

@testitem "reconstruct_deuterium noise-decorrelates as the online reconstruction does" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = MRSITwix.read_scan_info(file)
    noise = MRSI.read_flat(info[:noise])[19:end, :]
    @test size(noise, 2) == 1
    sigma = sqrt(0.5 * sum(abs2, ComplexF64.(noise)) / length(noise))

    decorrelated = MRSI.reconstruct_deuterium(file)[:mrsi][1]
    plain = MRSI.reconstruct_deuterium(file; do_noise_decorrelation=false)[:mrsi][1]
    @test decorrelated ≈ plain / sigma rtol = 1e-5
    @test MRSI.reconstruct_deuterium(file; channel_mixing_matrix=MRSI.channel_mixing_matrix(file))[:mrsi][1] == decorrelated

    # the record names the channels the reconstruction kept, not the 0 that switches compression off
    record = tempname() * ".json"
    MRSI.reconstruct_deuterium(file; n_compressed_coils=0, provenance=record)
    json = read(record, String)
    @test occursin("from the noise scan", json)
    @test !occursin("compressed to 0", json)
    rm(record)

    # without a noise scan it warns and skips, as the online reconstruction does
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi]))
    @test (@test_logs (:warn, r"No noise scan") match_mode = :any MRSI.reconstruct_deuterium(online_only)[:mrsi][1]) == plain
end

@testitem "plan: noise decorrelation follows the noise scan unless asked for" begin
    @test MRSI.applies_noise_decorrelation(:auto, true)
    @test !MRSI.applies_noise_decorrelation(:auto, false)
    @test MRSI.applies_noise_decorrelation(true, true)
    @test !MRSI.applies_noise_decorrelation(false, false)
    @test_throws ArgumentError MRSI.applies_noise_decorrelation(true, false)
end

@testitem "reconstruct_deuterium preserves detected gyromagnetic ratio by default" begin
    using MRSITwix
    # a 1H phantom through this path came out as a blurred blob: forcing the 2H ratio
    # shrinks every k-space radius by a factor of 6.5
    file = "$(@__DIR__)/data/test.dat"
    reference = MRSITwix.read_scan_info(file)[:mrsi]
    @test MRSI.gyromagnetic_ratio(reference) == MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI

    info = MRSITwix.read_scan_info(file)
    csi = MRSI.reconstruct_deuterium(info)[:mrsi][1]
    @test MRSI.gyromagnetic_ratio(info[:mrsi]) == MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI
    @test info[:mrsi][:radii] == reference[:radii]
    @test MRSI.reconstruct_deuterium(file)[:mrsi][1] == csi

    # an explicit ratio still wins, and the radii follow it
    ratio = MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H / MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI
    MRSI.reconstruct_deuterium(info; gyromagnetic_ratio=MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H)
    @test MRSI.gyromagnetic_ratio(info[:mrsi]) == MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H
    @test info[:mrsi][:radii] ≈ reference[:radii] .* ratio

    # FID points beyond those the ADCs hold leave no circle to reconstruct
    @test_throws r"No MRSI circle holds the ADCs of its \d+ FID points" MRSI.reconstruct_deuterium(file; n_fid=10 * reference[:n_fid])
    # strict reaches the reconstruction, not only the reading
    @test_throws r"mrsi repetition 1: \d+ circles lack ADCs" MRSI.reconstruct_deuterium(file; strict=true, n_fid=10 * reference[:n_fid])
end

@testitem "reconstruct_deuterium density_weighted overrides the detection" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    @test !MRSI.is_density_weighted(MRSITwix.read_scan_info(file)[:mrsi])

    auto = MRSI.reconstruct_deuterium(file)[:mrsi][1]
    @test MRSI.reconstruct_deuterium(file; density_weighted=false)[:mrsi][1] == auto

    # the density-weighted path skips the density compensation and the Hamming filter
    forced = MRSI.reconstruct_deuterium(MRSITwix.read_scan_info(file); density_weighted=true)[:mrsi][1]
    @test size(forced) == size(auto)
    @test forced != auto

    provenance = tempname() * ".json"
    MRSI.reconstruct_deuterium(file; density_weighted=true, provenance)
    record = read(provenance, String)
    @test occursin(r"\"DensityWeighted\":\s*true", record)
    @test occursin("density_weighted=true", record)   # the reproduction command keeps the override
end

@testitem "denoising without TensorMPPCA names the package to load" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    csi_list = MRSI.reconstruct_deuterium(file)[:mrsi]

    # off needs nothing
    @test MRSI.denoise_reconstruction(csi_list, false) === csi_list
    @test isnothing(MRSI.denoise_provenance(csi_list, false))

    @test_throws "TensorMPPCA" MRSI.reconstruct_deuterium(file; denoise=true)
    @test_throws "TensorMPPCA" MRSI.denoise_reconstruction(csi_list, true)
    @test_throws "TensorMPPCA" MRSI.denoise_provenance(csi_list, true)
    @test_throws "TensorMPPCA" denoise_tmppca(first(csi_list), (2, 2, 1))
end

@testitem "fov_shift_rotation defaults to :siemens and is passed on" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSITwix.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => scan_info[:mrsi]))
    scan_info[:slice_normal] = [0.10411584125907071, 0.9891004919611717, 0.10411584125907071]  # oblique
    scan_info[:in_plane_rotation] = 0.3

    default = MRSI.reconstruct_repetition(online_only, 1; combine=false)
    explicit_siemens = MRSI.reconstruct_repetition(online_only, 1; combine=false, fov_shift_rotation=:siemens)
    legacy = MRSI.reconstruct_repetition(online_only, 1; combine=false, fov_shift_rotation=:matlab_legacy)

    @test default == explicit_siemens
    @test default != legacy
end

@testitem "unknown fov_shift_rotation throws an ArgumentError up front" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSITwix.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => scan_info[:mrsi]))

    # not a TaskFailedException from inside the threaded loop
    @test_throws ArgumentError MRSI.reconstruct(online_only[:mrsi]; fov_shift_rotation=:matlab_legasy)
    @test_throws ArgumentError MRSI.reconstruct_repetition(online_only, 1; fov_shift_rotation=:bogus)
end

@testitem "reconstruct_like_MATLAB_full defaults to fov_shift_rotation=:matlab_legacy" begin
    using MRSITwix
    scan_info = MRSITwix.read_scan_info("$(@__DIR__)/data/test.dat")
    scan_info[:slice_normal] = [0.10411584125907071, 0.9891004919611717, 0.10411584125907071]
    scan_info[:in_plane_rotation] = 0.3

    default = MRSI.reconstruct_like_MATLAB_full(scan_info; combine=false)
    matlab = MRSI.reconstruct_like_MATLAB_full(scan_info; combine=false, fov_shift_rotation=:matlab_legacy)
    siemens = MRSI.reconstruct_like_MATLAB_full(scan_info; combine=false, fov_shift_rotation=:siemens)

    @test default == matlab
    @test default != siemens
end
