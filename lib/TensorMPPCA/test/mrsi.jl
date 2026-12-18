# The `denoise` option and the provenance of MRSI.jl, which reach this package through
# MRSI's extension. `denoise_tmppca` unqualified is this package's own function.

@testitem "mrsi: the exported denoise_tmppca is this package's" setup = [TMPPCAData] begin
    import MRSI

    data = ComplexF32.(reshape(golden_data(), 5, 5, 4, 6, 1))
    indices = [[4], [5], [1, 2], [3]]
    @test isequal(MRSI.denoise_tmppca(data, (3, 3, 3); indices), denoise_tmppca(data, (3, 3, 3); indices))
end

@testitem "mrsi: reconstruct_deuterium denoise keyword dispatch" setup = [TMPPCAData] begin
    import MRSI

    csi = ComplexF32.(reshape(golden_data(), 5, 5, 4, 6, 1))

    @test MRSI.denoise_reconstruction(csi, false) === csi

    patch = size(csi, 1) ÷ 4
    expected = first(denoise_tmppca(csi, (patch, patch, patch); indices=[[4], [5], [1, 2], [3]]))
    @test MRSI.denoise_reconstruction(csi, true) == expected
    @test MRSI.denoise_reconstruction(csi, (;)) == expected
    @test MRSI.denoise_reconstruction(csi, (; window=(3, 3, 3))) != expected
end

@testitem "mrsi: repetitions are denoised together" setup = [TMPPCAData] begin
    import MRSI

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

@testitem "mrsi: reconstruct_deuterium denoises with the option on" begin
    import MRSI, MRSITwix

    file = joinpath(pkgdir(MRSI), "test", "data", "test.dat")
    plain = MRSI.reconstruct_deuterium(file)[:mrsi]
    denoised = MRSI.reconstruct_deuterium(file; denoise=(; window=(2, 2, 1)))[:mrsi]
    @test denoised == MRSI.denoise_reconstruction(plain, (; window=(2, 2, 1)))
    @test denoised != plain
end

@testitem "mrsi: provenance reports the resolved tensor modes" begin
    import MRSI

    csi = ComplexF32.(randn(ComplexF64, 8, 8, 4, 6, 1))
    resolved = MRSI.denoise_provenance([csi, csi], true)

    @test resolved.window == (2, 2, 2)          # size(csi, 1) ÷ 4
    @test resolved.indices == [[4], [5], [1, 2], [3]]
    # two repetitions of one coil give a mode of 2, which per-repetition denoising loses
    @test resolved.modes == [6, 2, 4, 2]
    @test resolved.n_rep == 2
    @test isnothing(MRSI.denoise_provenance([csi], false))

    @test MRSI.tmppca_mode_sizes(size(csi), (2, 2, 2), [[4], [5], [1, 2], [3]]) == [6, 4, 2]
end

@testitem "mrsi: the provenance of a denoised run names and loads TensorMPPCA" begin
    import MRSI, MRSITwix

    file = joinpath(pkgdir(MRSI), "test", "data", "test.dat")
    path = tempname() * ".json"
    denoised = MRSI.reconstruct_online(file; combine=false, denoise=(; window=(2, 2, 1)), zero_fill=true, provenance=path)
    json = read(path, String)
    rm(path)

    version = string(pkgversion(TensorMPPCA))
    @test MRSI.tmppca_version() == version
    @test occursin("\"TensorMPPCA\": \"$version\"", json)
    # the tensor modes of the denoised FIDs, not of the zero-filled output
    n_fid = MRSITwix.read_scan_info(file)[:mrsi][:n_fid]
    @test occursin("giving tensor modes [$n_fid, ", json)

    replay = unescape_string(match(r"\"Julia\": \"(using .*)\"", json).captures[1])
    @test startswith(replay, "using MRSI, MRSITwix, TensorMPPCA; reconstruct_online(")
    @test Core.eval(Module(), Meta.parse(replay))[:mrsi] == denoised[:mrsi]
end

@testitem "mrsi: with denoising the MRSI values come at the end, denoised and zero-filled" begin
    import MRSI, MRSITwix

    info = MRSITwix.read_scan_info(joinpath(pkgdir(MRSI), "test", "data", "test.dat"))
    calls = []
    reco = MRSI.reconstruct_online(info; denoise=true, zero_fill=true, on_result=(c...) -> push!(calls, c))
    @test ndims(only(reco[:mrsi])) == 4   # combined, one channel
    @test first(last(calls)) === :mrsi && count(c -> first(c) === :mrsi, calls) == 1
    @test last(last(calls)) === only(reco[:mrsi])
    @test size(only(reco[:mrsi]), 4) == info[:mrsi][:vec_size]
end

@testitem "mrsi: the record counts the repetitions denoised, not the place of an absent one" begin
    import MRSI, MRSITwix

    file = joinpath(pkgdir(MRSI), "test", "data", "test.dat")
    parameters, readouts = MRSITwix.read_measurement(file)
    # the MRSI and reference readouts once more as repetition 3, so repetition 2 is absent
    third = [MRSI.Readout(; (f => getfield(r, f) for f in fieldnames(MRSI.Readout) if f ∉ (:repetition, :order))...,
                          repetition=3, order=r.order + 10^6) for r in readouts if r.type in (:mrsi, :reference)]
    path = tempname() * ".json"
    reco = MRSI.reconstruct_online(MRSI.measurement_info(parameters, vcat(readouts, third); filename=file);
                                   denoise=(; window=(2, 2, 1)), provenance=path)
    json = read(path, String)
    rm(path)
    @test length(reco[:mrsi]) == 3 && iszero(reco[:mrsi][2])
    @test occursin("All 2 repetition(s) denoised together", json)
end
