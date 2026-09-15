using TestItemRunner
@testitem "reconstruct" begin
    file = "$(@__DIR__)/data/test.dat"
    image = reconstruct(file)
    @test size(image) == (16, 16, 1, 144)
end

@testitem "reconstruct without a PATREFSCAN" begin
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSI.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:ONLINE => scan_info[:ONLINE]))

    csi = MRSI.reconstruct_repetition(online_only, 1)

    # Nothing supplied the coil-combine weights, so the channels are still there.
    @test ndims(csi) == 5
    @test size(csi)[1:4] == (16, 16, 1, 144)
end

@testitem "reconstruct with externally supplied coil-combine weights" begin
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSI.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:ONLINE => scan_info[:ONLINE]))

    uncombined = MRSI.reconstruct_repetition(online_only, 1)
    # Stand-in for the weights a water-reference pass would hand over.
    weights = uncombined[:, :, :, [1], :]

    combined = MRSI.reconstruct_repetition(online_only, 1; coil_weights=weights)

    @test size(combined) == size(uncombined)[1:4]
    # the normalisation is applied when the weights are used, so supplying them
    # gives the same result as deriving them from a reference of its own
    @test combined ≈ apply_coil_weights_and_combine(uncombined, weights)
end

@testitem "lipid_decon without a PATREFSCAN needs a brain_mask" begin
    file = "$(@__DIR__)/data/test.dat"
    scan_info = MRSI.read_scan_info(file)
    online_only = MRSI.MeasurementInfo(Dict(:ONLINE => scan_info[:ONLINE]))

    @test_throws ArgumentError MRSI.reconstruct_repetition(online_only, 1; lipid_decon=:L2)
end

@testitem "coil compression without a NOISADJSCAN" begin
    general = Dict{Symbol,Any}(:n_channels => 4, :n_compressed_coils => 4)
    scan_info = MRSI.MeasurementInfo(
        Dict(:ONLINE => MRSI.ScanInfo(general, Dict{Symbol,Any}()))
    )

    @test !haskey(scan_info, :NOISADJSCAN)
    @test MRSI.coil_compression_and_noise_decorrelation(scan_info) == MRSI.I(4)
end

@testitem "reconstruct_deuterium preserves detected gyromagnetic ratio by default" begin
    file = "$(@__DIR__)/data/test.dat"
    info = MRSI.read_scan_info(file)
    detected_gyro = MRSI.gyromagnetic_ratio(info[:ONLINE])
    @test detected_gyro ≈ MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI

    # reconstruct_deuterium on MeasurementInfo should keep the detected ratio when :auto
    MRSI.reconstruct_deuterium(info)
    @test MRSI.gyromagnetic_ratio(info[:ONLINE]) ≈ detected_gyro

    # explicit override should update it
    MRSI.reconstruct_deuterium(info; gyromagnetic_ratio=MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H)
    @test MRSI.gyromagnetic_ratio(info[:ONLINE]) ≈ MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H
end

