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

    # the convenience form is exactly the two steps, so weights derived once can
    # combine a scan that has no reference of its own
    @test apply_coil_weights_and_combine(data, weights) == coil_combine(data, refscan)

    # the keywords reach the derivation
    @test coil_combine_weights(refscan; combine_method=:phase_only) != weights
    @test coil_combine_weights(refscan; ref_point_for_combine=2) != weights
    @test_throws ArgumentError coil_combine_weights(refscan; combine_method=:nonsense)
end
