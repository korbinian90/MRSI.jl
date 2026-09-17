using TestItemRunner

@testsnippet CoilData begin
    using MRSI
    # deterministic, non-symmetric (nx, ny, nz, n_fid, n_cha) test pattern
    coil_data(n_fid) = ComplexF32[cis(0.7i + 1.3j + 0.11k + 0.37f + 0.9c) * (1 + 0.1c)
                                  for i in 1:3, j in 2:3, k in 1:1, f in 1:n_fid, c in 1:4]
end

@testitem "coil_combine returns only the data by default" setup = [CoilData] begin
    data = coil_data(6)
    refscan = coil_data(8)

    combined = MRSI.coil_combine(data, refscan)

    @test combined isa AbstractArray
    @test size(combined) == size(data)[1:4]
end

@testitem "coil_combine is deriving the weights then applying them" setup = [CoilData] begin
    data = coil_data(6)
    refscan = coil_data(8)

    weights = coil_combine_weights(refscan)
    @test size(weights) == (size(data)[1:3]..., 1, size(data, 5))

    # weights derived once can combine a scan with no reference of its own, and
    # take the same code path as coil_combine, so the two agree bit for bit.
    reused = apply_coil_weights_and_combine(data, weights)
    classic = coil_combine(data, refscan)
    @test reused == classic

    # the plain conj(refscan_pt), the array MRSI_Reconstruction.m stores as
    # weights.Data in WaterReference.mat, with no normalisation folded in
    @test weights == conj(refscan[:, :, :, [5], :])

    # the keywords reach the derivation
    @test coil_combine_weights(refscan; combine_method=:phase_only) != weights
    @test coil_combine_weights(refscan; ref_point_for_combine=2) != weights
    @test_throws ArgumentError coil_combine_weights(refscan; combine_method=:nonsense)
end

@testitem "weights taken from a file reproduce the reconstruction's own combination" begin
    using MRSI
    file = "$(@__DIR__)/data/test.dat"

    # MRSI_Reconstruction.m combines at FID point 4, so that is the point to use
    # when the weights are meant to be interchangeable with its WaterReference.mat
    weights = coil_combine_weights(file; ref_point_for_combine=4)
    @test !isnothing(weights)
    @test size(weights, 4) == 1

    # deriving and applying is the same path coil_combine takes, so handing the
    # weights in has to give back exactly what deriving them internally gives
    internal = MRSI.reconstruct(file; ref_point_for_combine=4)
    external = MRSI.reconstruct(file; coil_weights=weights)
    @test internal == external
end

@testitem "coil_combine_weights clamps the reference point to the scan, and says so" setup = [CoilData] begin
    short = coil_data(3)
    clamped = @test_logs (:warn, r"outside the 3 FID points") coil_combine_weights(short; ref_point_for_combine=5)
    @test clamped == coil_combine_weights(short; ref_point_for_combine=3)
    @test_logs coil_combine_weights(coil_data(8); ref_point_for_combine=5)
end
