using TestItemRunner

@testsnippet ProvenanceData begin
    using MRSITwix
    using MRSI

    datfile = "$(@__DIR__)/data/test.dat"

    # crude value lookup so the tests do not need a JSON parser
    function field(json, key)
        m = match(Regex("\"$key\": (\"[^\"]*\"|[^,\n]*)"), json)
        isnothing(m) && return nothing
        v = m.captures[1]
        return startswith(v, '"') ? v[2:end-1] : v
    end

    methods_in(json) = [m.captures[1] for m in eachmatch(r"\"Method\": \"([^\"]*)\"", json)]
    dois_in(json) = [m.captures[1] for m in eachmatch(r"\"DOI\": \"([^\"]*)\"", json)]
end

@testitem "provenance: JSON writer" setup = [ProvenanceData] begin
    @test MRSI.to_json(nothing) == "null"
    @test MRSI.to_json(true) == "true"
    @test MRSI.to_json(3) == "3"
    @test MRSI.to_json(NaN) == "null"          # JSON has no NaN
    @test MRSI.to_json(Inf) == "null"
    @test MRSI.to_json(:musical) == "\"musical\""
    @test MRSI.to_json("a\"b\\c\nd\te") == "\"a\\\"b\\\\c\\nd\\te\""
    @test MRSI.to_json("\x01") == "\"\\u0001\""
    @test MRSI.to_json(MRSI.JSONObject()) == "{}"
    @test MRSI.to_json(Int[]) == "[]"

    # objects keep insertion order so two records of the same run diff cleanly
    record = MRSI.obj("b" => 1, "a" => [1, 2], "c" => MRSI.obj("d" => "x"))
    @test MRSI.to_json(record) == "{\n  \"b\": 1,\n  \"a\": [\n    1,\n    2\n  ],\n  \"c\": {\n    \"d\": \"x\"\n  }\n}"
end

@testitem "provenance: environment and citations" setup = [ProvenanceData] begin
    using MRSITwix
    software = MRSI.software_info()
    @test Dict(software)["Name"] == "MRSI.jl"
    @test Dict(software)["Version"] == "0.1.0"

    # every citation carries a resolvable-looking DOI and a non-empty reference
    for (key, (text, doi)) in MRSI.CITATIONS
        @test startswith(doi, "10.")
        @test occursin(".", text) && length(text) > 40
    end

    input = Dict(MRSI.input_info(datfile))
    @test input["Filename"] == "test.dat"
    @test input["SizeBytes"] == filesize(datfile)
    @test isnothing(input["SHA256"])
    @test Dict(MRSI.input_info(datfile; hash=true))["SHA256"] == bytes2hex(open(MRSI.SHA.sha256, datfile))
end

@testitem "provenance: nucleus naming matches detection" setup = [ProvenanceData] begin
    for (name, gamma) in MRSI.NUCLEI
        @test MRSI.nucleus_name(gamma) == name
    end
    @test isnothing(MRSI.nucleus_name(nothing))
    @test isnothing(MRSI.nucleus_name(1.0))
end

@testitem "provenance: RECON_DEFAULTS match the real defaults" setup = [ProvenanceData] begin
    using MRSITwix
    # the record reports these for options the caller never passed, so passing
    # them explicitly has to leave the reconstruction bit-identical
    @test reconstruct(datfile) == reconstruct(datfile; MRSI.RECON_DEFAULTS...)
end

@testitem "provenance: sidecar written by reconstruct_like_ICE" setup = [ProvenanceData] begin
    using MRSITwix
    path = tempname() * ".json"
    reconstruct_like_ICE(datfile; provenance=path)
    json = read(path, String)
    rm(path)

    @test field(json, "Pipeline") == "reconstruct_like_ICE"
    @test field(json, "SchemaVersion") == "1.0"
    @test field(json, "Nucleus") == "1H"
    @test field(json, "Filename") == "test.dat"

    applied = methods_in(json)
    @test "Raw data reading" in applied
    @test "Fourier transform" in applied
    @test "RF coil combination" in applied      # combine defaults to true
    @test "Denoising" ∉ applied                 # not part of this pipeline

    # the papers the run actually depends on, and the format's own reference
    @test "10.1002/mrm.26987" in dois_in(json)  # concentric ring trajectory
    @test "10.1002/nbm.3019" in dois_in(json)   # MUSICAL
    @test "10.1002/mrm.29418" in dois_in(json)  # NIfTI-MRS
end

@testitem "provenance: skipped steps are recorded with a reason" setup = [ProvenanceData] begin
    using MRSITwix
    path = tempname() * ".json"
    reconstruct_like_ICE(datfile; combine=false, provenance=path)
    json = read(path, String)
    rm(path)

    @test "RF coil combination" ∉ methods_in(json)[1:findfirst(==("Raw data reading"), methods_in(json))+8]
    @test occursin("combine=false", json)
    @test "10.1002/nbm.3019" ∉ dois_in(json)    # MUSICAL is not cited when it did not run
end

@testitem "provenance: denoising is reported with its resolved tensor modes" setup = [ProvenanceData] begin
    csi = ComplexF32.(randn(ComplexF64, 8, 8, 4, 6, 1))
    resolved = MRSI.denoise_provenance([csi, csi], true)

    @test resolved.window == (2, 2, 2)          # size(csi, 1) ÷ 4
    @test resolved.indices == [[4], [5], [1, 2], [3]]
    # two repetitions of one coil give a mode of 2, which per-repetition denoising loses
    @test resolved.modes == [6, 2, 4, 2]
    @test isnothing(MRSI.denoise_provenance([csi], false))

    @test MRSI.tmppca_mode_sizes(size(csi), (2, 2, 2), [[4], [5], [1, 2], [3]]) == [6, 4, 2]
end

@testitem "provenance: apodization reports what ran, not what was asked" setup = [ProvenanceData] begin
    using MRSITwix
    path = tempname() * ".json"
    reconstruct_like_ICE(datfile; provenance=path)
    json = read(path, String)
    rm(path)

    # test.dat is 2D, so the z filter cannot run whatever do_hamming_filter_z says
    @test occursin("along z not applicable, single partition", json)
    @test !occursin("along z ice", json)
end

@testitem "provenance: optional prescans are reported as skipped, with the reason" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    online = MRSI.MeasurementInfo(Dict(:ONLINE => info[:ONLINE]))

    path = tempname() * ".json"
    MRSI.reconstruct_like_ICE(online; provenance=path, combine=false)
    json = read(path, String)
    rm(path)

    # neither step may claim a prescan the measurement does not have
    @test occursin("no NOISADJSCAN in the measurement", json)
    @test !occursin("from the NOISADJSCAN", json)
    @test !occursin("from the PATREFSCAN", json)
end

@testitem "provenance: the coil reference is named" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    with_prescan = MRSI.MeasurementInfo(Dict(:ONLINE => info[:ONLINE], :PATREFANDIMASCAN => info[:ONLINE]))
    online_only = MRSI.MeasurementInfo(Dict(:ONLINE => info[:ONLINE]))
    combination(scan_info; kw...) = MRSI.ice_steps(reconstruction_plan(:ice, scan_info; kw...))

    steps, _ = combination(info)
    @test occursin("PATREFSCAN at FID point 5", only(filter(s -> s.method == "RF coil combination", steps)).details)
    steps, _ = combination(with_prescan)
    @test occursin("PATREFANDIMASCAN at FID point 2", only(filter(s -> s.method == "RF coil combination", steps)).details)

    # a single channel without a reference is passed on, which is no combination and cites no method
    steps, skipped = combination(online_only)
    @test isempty(filter(s -> s.method == "RF coil combination", steps))
    @test occursin("single channel passed on unchanged", only(filter(s -> s.method == "RF coil combination", skipped)).reason)
end

@testitem "provenance: FOV shift step names the rotation mode" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    for mode in (:siemens, :matlab_legacy)
        plan = reconstruction_plan(:ice, info; fov_shift_rotation=mode)
        steps, skipped = MRSI.kspace_steps(plan)
        fov_step = only(filter(s -> s.method == "FOV shift", steps))
        @test occursin(string(mode), fov_step.details)
    end
end

@testitem "provenance: the apodization step names the window that ran" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    online = info[:ONLINE]
    three_d = MRSI.MeasurementInfo(Dict(:ONLINE => MRSI.ScanInfo(online.general, merge(online.individual, Dict(:n_part => 5)))))
    apodization(plan) = [s.details for s in first(MRSI.ice_steps(plan)) if s.method == "Apodization"]

    default = apodization(reconstruction_plan(:ice, three_d))
    @test only(default) == "Hamming filter in plane on, along z on, per-partition scalar in k-space."

    hann = apodization(reconstruction_plan(:ice, three_d; kspace_window=:hann))
    @test only(hann) == "Hann (kspace_window=:hann) filter in plane on, along z on (Hamming kernel), per-partition scalar in k-space."

    matlab = apodization(reconstruction_plan(:ice, three_d; kspace_window=:hann, do_hamming_filter_z=:matlab))
    @test any(startswith("Hann (kspace_window=:hann) filter along z (Hamming kernel) applied after the transform"), matlab)
    @test !any(occursin("MRSI_Reconstruction.m"), matlab)
    matlab_hamming = apodization(reconstruction_plan(:ice, three_d; do_hamming_filter_z=:matlab))
    @test any(endswith("matching MRSI_Reconstruction.m."), matlab_hamming)

    # the window follows the filters: none on, none named
    off = apodization(reconstruction_plan(:ice, three_d; kspace_window=:hann, do_hamming_filter=false, do_hamming_filter_z=false))
    @test isempty(off)
end

@testitem "provenance: the sidecar records the window option" setup = [ProvenanceData] begin
    using MRSITwix
    record(; kw...) = mktemp() do path, io
        close(io)
        reconstruct_like_ICE(datfile; provenance=path, kw...)
        read(path, String)
    end

    hann = record(kspace_window=:hann)
    @test field(hann, "kspace_window") == "hann"
    @test occursin("Hann (kspace_window=:hann) filter in plane on", hann)
    @test !occursin("Hamming filter", hann)

    default = record()
    @test occursin("Hamming filter in plane on", default)
    @test !occursin("Hann", default)
    @test field(default, "kspace_window") === nothing
end
