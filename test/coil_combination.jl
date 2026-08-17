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

@testitem "coil_combine can also return the applied weights" setup = [CoilData] begin
    data = coil_data(6)
    refscan = coil_data(8)

    plain = MRSI.coil_combine(data, refscan)
    combined, weights = MRSI.coil_combine(data, refscan; return_weights=true)

    @test combined == plain
    # The weights are what produced it, so re-applying them reproduces the result.
    @test size(weights) == (size(data)[1:3]..., 1, size(data, 5))
    @test MRSI.combine(data, weights) ≈ combined
end
