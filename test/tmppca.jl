using TestItemRunner

@testsnippet TMPPCAData begin
    using MRSI

    # Integer LCG so the test input is bit-identical to the MATLAB script that
    # produced the reference numbers below (an analytic perturbation would stay
    # low-rank and never exercise the Marchenko-Pastur cutoff).
    function lcg_noise(dims...)
        n = prod(dims)
        x = UInt64(12345)
        v = Vector{Float64}(undef, n)
        for t in 1:n
            x = (1664525 * x + 1013904223) % 4294967296
            v[t] = x / 4294967296 - 0.5
        end
        return reshape(v, dims)
    end

    low_rank(dims=(5, 5, 4, 6)) =
        [cos(0.7i + 1.1j + 0.3k) * sin(0.5t) for i in 1:dims[1], j in 1:dims[2],
                                                 k in 1:dims[3], t in 1:dims[4]]

    golden_data() = low_rank() .+ 0.5 .* lcg_noise(5, 5, 4, 6)

    # MATLAB's median, without pulling in Statistics
    function med(v)
        s = sort(collect(v))
        n = length(s)
        return isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2
    end

    frobenius(a) = sqrt(sum(abs2, a))
end

# Reference values from denoise_recursive_tensor.m (Olesen/Jespersen,
# https://github.com/sunenj/Tensor-MP-PCA) run in MATLAB R2026a on exactly this
# input. Regenerating requires MATLAB.
@testitem "tmppca: matches the MATLAB reference (real)" setup = [TMPPCAData] begin
    den, sig, p, gain = denoise_tmppca(golden_data(), (3, 3, 3))

    @test frobenius(den) ≈ 12.5124290464604 rtol = 1e-9
    @test sum(den) ≈ 32.9538375933203 rtol = 1e-9
    @test med(filter(!isnan, sig)) ≈ 0.0194554184360325 rtol = 1e-9
    @test sum(filter(!isnan, p)) ≈ 100
    @test maximum(filter(!isnan, p)) == 1
    @test den[1, 1, 1, 1] ≈ -0.377516395889525 rtol = 1e-9
    @test den[3, 3, 2, 4] ≈ 0.858684321796192 rtol = 1e-9
end

@testitem "tmppca: matches the MATLAB reference (complex, MRSI_Reconstruction.m grouping)" setup = [TMPPCAData] begin
    data = golden_data()
    data = reshape(complex.(data, circshift(data, (1, 0, 0, 0))), 5, 5, 4, 6, 1)

    den, sig, p, gain = denoise_tmppca(data, (3, 3, 3); indices=[[4], [5], [1, 2], [3]])

    @test frobenius(den) ≈ 17.8779604652777 rtol = 1e-9
    @test real(sum(den)) ≈ 33.5257871873141 rtol = 1e-9
    @test imag(sum(den)) ≈ 33.4530048517344 rtol = 1e-9
    @test sum(filter(!isnan, p)) ≈ 500
    @test med(filter(!isnan, sig)) ≈ 0.0493598181979265 rtol = 1e-9
end

@testitem "tmppca: noise-free low-rank data survives untouched" setup = [TMPPCAData] begin
    data = low_rank((6, 6, 5, 8))
    den, _, _, _ = denoise_tmppca(data, (3, 3, 3))
    @test frobenius(den .- data) / frobenius(data) < 1e-8
end

@testitem "tmppca: reduces the error against the clean signal" setup = [TMPPCAData] begin
    clean = low_rank((8, 8, 6, 10))
    noisy = clean .+ 0.5 .* lcg_noise(8, 8, 6, 10)

    den, sig, _, gain = denoise_tmppca(noisy, (3, 3, 3))

    @test frobenius(den .- clean) < frobenius(noisy .- clean)
    @test 0.05 < sqrt(med(filter(!isnan, sig))) < 0.5   # true noise sd is 0.5/sqrt(12)
    @test all(>=(1), filter(isfinite, gain))
end

@testitem "tmppca: structureless data collapses and leaves P at zero" setup = [TMPPCAData] begin
    den, _, p, _ = denoise_tmppca(lcg_noise(5, 5, 4, 6), (3, 3, 3))
    @test maximum(filter(!isnan, p)) == 0
    @test all(iszero, den)   # every voxel is covered by some window here
end

@testitem "tmppca: uncovered voxels keep their original values" setup = [TMPPCAData] begin
    data = golden_data()
    # with stride 2 the z corners are 1 only, so z=4 is never inside a window
    den, sig, p, _ = denoise_tmppca(data, (3, 3, 3); stride=(2, 2, 2))

    @test size(den) == size(data)
    @test den[:, :, 4, :] == data[:, :, 4, :]
    @test all(isnan, sig[:, :, 4])
    @test den[:, :, 1:3, :] != data[:, :, 1:3, :]
end

@testitem "tmppca: preserves shape and element type" setup = [TMPPCAData] begin
    data = ComplexF32.(reshape(golden_data(), 5, 5, 4, 6, 1))
    den, sig, p, gain = denoise_tmppca(data, (3, 3, 3); indices=[[4], [5], [1, 2], [3]])

    @test size(den) == size(data)
    @test eltype(den) == ComplexF32
    @test size(sig) == (5, 5, 4)
    @test size(gain) == (5, 5, 4)
    @test size(p)[1:3] == (5, 5, 4)
end

@testitem "tmppca: reconstruct_deuterium denoise keyword dispatch" setup = [TMPPCAData] begin
    csi = ComplexF32.(reshape(golden_data(), 5, 5, 4, 6, 1))

    @test MRSI.denoise_reconstruction(csi, false) === csi

    patch = size(csi, 1) ÷ 4
    expected = first(denoise_tmppca(csi, (patch, patch, patch); indices=[[4], [5], [1, 2], [3]]))
    @test MRSI.denoise_reconstruction(csi, true) == expected
    @test MRSI.denoise_reconstruction(csi, (;)) == expected
    @test MRSI.denoise_reconstruction(csi, (; window=(3, 3, 3))) != expected
end

@testitem "tmppca: repetitions are denoised together" setup = [TMPPCAData] begin
    # one repetition per noise realisation, sharing the same underlying signal
    noise = lcg_noise(5, 5, 4, 6)
    reps = [ComplexF32.(reshape(low_rank() .+ 0.5 .* circshift(noise, (0, 0, 0, i)), 5, 5, 4, 6, 1))
            for i in 0:2]
    options = (; window=(3, 3, 3))

    joint = MRSI.denoise_reconstruction(reps, options)
    stacked = reshape(cat(reps...; dims=6), 5, 5, 4, 6, 3)
    expected = first(denoise_tmppca(stacked, options.window; indices=[[4], [5], [1, 2], [3]]))

    @test length(joint) == length(reps)
    @test all(size(c) == (5, 5, 4, 6, 1) for c in joint)
    @test cat(joint...; dims=6) == reshape(expected, 5, 5, 4, 6, 1, 3)

    # the whole point: this is not the same as denoising each repetition alone
    @test joint != [MRSI.denoise_reconstruction(r, options) for r in reps]

    @test MRSI.denoise_reconstruction(reps, false) === reps
    @test MRSI.denoise_reconstruction(reps[1:1], options) == [MRSI.denoise_reconstruction(reps[1], options)]
end

@testitem "tmppca: the patch loop leaves BLAS as it found it" setup = [TMPPCAData] begin
    BLAS = MRSI.BLAS

    before = BLAS.get_num_threads()
    denoise_tmppca(golden_data(), (3, 3, 3))
    @test BLAS.get_num_threads() == before

    # and does not touch it at all when asked not to
    BLAS.set_num_threads(max(1, before))
    denoise_tmppca(golden_data(), (3, 3, 3); blas_threads=nothing)
    @test BLAS.get_num_threads() == max(1, before)
end

@testitem "tmppca: chunk size stays within its memory budget" setup = [TMPPCAData] begin
    nt = Threads.nthreads()

    # a small patch is capped by the thread count, not the budget
    @test MRSI.patch_chunk_size(1024) == 8 * nt
    # a patch larger than the whole budget still goes through, one at a time
    @test MRSI.patch_chunk_size(2 * 256 * 1024^2) == 1
    # and in between the budget decides
    @test MRSI.patch_chunk_size(64 * 1024^2; budget=256 * 1024^2) == min(4, 8 * nt)
end

@testitem "tmppca: result does not depend on how the loop is chunked" setup = [TMPPCAData] begin
    # 5x5x4 corners with a 3x3x3 window is 27 patches, so the default chunking
    # spans several chunks; a single chunk must give the same answer
    data = ComplexF32.(reshape(golden_data(), 5, 5, 4, 6, 1))
    chunked = first(denoise_tmppca(data, (3, 3, 3); indices=[[4], [5], [1, 2], [3]]))
    one_chunk = first(denoise_tmppca(data, (3, 3, 3); indices=[[4], [5], [1, 2], [3]], chunk=10_000))
    @test chunked == one_chunk
end
