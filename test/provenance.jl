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
    # a checkout names its commit, an installed copy its tree
    @test Dict(software)["GitTreeSha1"] == MRSI.INSTALLED_TREE_HASH
    @test isnothing(Dict(software)["GitTreeSha1"]) || isnothing(Dict(software)["GitCommit"])

    mktempdir() do dir
        uuid = Base.UUID(MRSI.TOML.parsefile(joinpath(MRSI.PKG_ROOT, "Project.toml"))["uuid"])
        tree = "0123456789abcdef0123456789abcdef01234567"
        project = joinpath(mkpath(joinpath(dir, "env")), "Project.toml")
        write(project, "")
        write(joinpath(dir, "env", "Manifest.toml"), """
            manifest_format = "2.0"
            [[deps.MRSI]]
            uuid = "$uuid"
            git-tree-sha1 = "$tree"
            """)
        developed = joinpath(mkpath(joinpath(dir, "dev")), "Project.toml")
        write(developed, "")
        write(joinpath(dir, "dev", "Manifest.toml"), """
            manifest_format = "2.0"
            [[deps.MRSI]]
            uuid = "$uuid"
            path = "MRSI"
            """)
        copy_at(path) = (mkpath(path); cp(joinpath(MRSI.PKG_ROOT, "Project.toml"), joinpath(path, "Project.toml")); path)
        tree_of(root, projects=[project]) = MRSI.installed_tree_hash(root; projects, depots=[joinpath(dir, "depot")])
        installed = copy_at(joinpath(dir, "depot", "packages", "MRSI", Base.version_slug(uuid, Base.SHA1(tree))))
        @test tree_of(installed) == tree
        @test tree_of(installed, [joinpath(dir, "Project.toml"), project]) == tree   # past an environment without a manifest
        # a directory of that name outside the depot; a developed MRSI earlier on the load path
        @test isnothing(tree_of(copy_at(joinpath(dir, "checkout", Base.version_slug(uuid, Base.SHA1(tree))))))
        @test isnothing(tree_of(installed, [developed, project]))
    end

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

@testitem "provenance: sidecar written by reconstruct_online" setup = [ProvenanceData] begin
    using MRSITwix
    path = tempname() * ".json"
    reconstruct_online(datfile; provenance=path)
    json = read(path, String)
    rm(path)

    @test field(json, "Pipeline") == "reconstruct_online"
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
    reconstruct_online(datfile; combine=false, provenance=path)
    json = read(path, String)
    rm(path)

    @test "RF coil combination" ∉ methods_in(json)[1:findfirst(==("Raw data reading"), methods_in(json))+8]
    @test occursin("combine=false", json)
    @test "10.1002/nbm.3019" ∉ dois_in(json)    # MUSICAL is not cited when it did not run
end

@testitem "provenance: apodization reports what ran, not what was asked" setup = [ProvenanceData] begin
    using MRSITwix
    path = tempname() * ".json"
    reconstruct_online(datfile; provenance=path)
    json = read(path, String)
    rm(path)

    # test.dat is 2D, so the z filter cannot run whatever do_hamming_filter_z says
    @test occursin("along z not applicable, single partition", json)
    @test !occursin("along z online", json)
end

@testitem "provenance: optional prescans are reported as skipped, with the reason" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    online = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi]))

    path = tempname() * ".json"
    MRSI.reconstruct_online(online; provenance=path, combine=false)
    json = read(path, String)
    rm(path)

    # neither step may claim a prescan the measurement does not have
    @test occursin("no noise scan in the measurement", json)
    @test !occursin("from the noise scan", json)
    @test !occursin("from the reference scan", json)
end

@testitem "provenance: the coil reference is named" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    with_prescan = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi], :prescan => info[:mrsi]))
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi]))
    combination(scan_info; kw...) = MRSI.online_steps(reconstruction_plan(:online, scan_info; kw...))

    steps, _ = combination(info)
    @test occursin("reference scan at FID point 5", only(filter(s -> s.method == "RF coil combination", steps)).details)
    steps, _ = combination(with_prescan)
    @test occursin("prescan at FID point 2", only(filter(s -> s.method == "RF coil combination", steps)).details)

    # a single channel without a reference is passed on, which is no combination and cites no method
    steps, skipped = combination(online_only)
    @test isempty(filter(s -> s.method == "RF coil combination", steps))
    @test occursin("single channel passed on unchanged", only(filter(s -> s.method == "RF coil combination", skipped)).reason)
end

@testitem "provenance: FOV shift step names the rotation mode" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    for mode in (:siemens, :matlab_legacy)
        plan = reconstruction_plan(:online, info; fov_shift_rotation=mode)
        steps, skipped = MRSI.kspace_steps(plan)
        fov_step = only(filter(s -> s.method == "FOV shift", steps))
        @test occursin(string(mode), fov_step.details)
    end
end

@testitem "provenance: the apodization step names the window that ran" setup = [ProvenanceData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    online = info[:mrsi]
    three_d = MRSI.MeasurementInfo(Dict(:mrsi => MRSI.ScanInfo(online.general, merge(online.individual, Dict(:n_part => 5)))))
    apodization(plan) = [s.details for s in first(MRSI.online_steps(plan)) if s.method == "Apodization"]

    default = apodization(reconstruction_plan(:online, three_d))
    @test only(default) == "Hamming filter in plane on, along z on, per-partition scalar in k-space."

    hann = apodization(reconstruction_plan(:online, three_d; kspace_window=:hann))
    @test only(hann) == "Hann (kspace_window=:hann) filter in plane on, along z on (Hamming kernel), per-partition scalar in k-space."

    matlab = apodization(reconstruction_plan(:online, three_d; kspace_window=:hann, do_hamming_filter_z=:matlab))
    @test any(startswith("Hann (kspace_window=:hann) filter along z (Hamming kernel) applied after the transform"), matlab)
    @test !any(occursin("MRSI_Reconstruction.m"), matlab)
    matlab_hamming = apodization(reconstruction_plan(:online, three_d; do_hamming_filter_z=:matlab))
    @test any(endswith("matching MRSI_Reconstruction.m."), matlab_hamming)

    # the window follows the filters: none on, none named
    off = apodization(reconstruction_plan(:online, three_d; kspace_window=:hann, do_hamming_filter=false, do_hamming_filter_z=false))
    @test isempty(off)
end

@testitem "provenance: the sidecar records the window option" setup = [ProvenanceData] begin
    using MRSITwix
    record(; kw...) = mktemp() do path, io
        close(io)
        reconstruct_online(datfile; provenance=path, kw...)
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

@testitem "provenance: steps are listed in the order they run" setup = [ProvenanceData] begin
    info = read_scan_info(datfile)
    with(plan; kw...) = MRSI.ReconstructionPlan(; (f => get(kw, f, getfield(plan, f)) for f in fieldnames(MRSI.ReconstructionPlan))...)
    label(s) = s.method == "Frequency and phase correction" ? join(split(s.details)[1:2], " ") : s.method
    # every optional step on except the k-space window, which would only repeat "Apodization"
    shared = (; has_freqdrift=true, do_noise_decorrelation=true, do_freq_cor=true, do_hamming_filter=false, zero_fill=true)

    online = with(reconstruction_plan(:online, info); shared...,
        frequency_drift_correction=MRSI.FREQUENCY_DRIFT_DEFAULTS.correction,
        frequency_drift_estimator=MRSI.FREQUENCY_DRIFT_DEFAULTS.estimator,
        frequency_drift_reference=MRSI.FREQUENCY_DRIFT_DEFAULTS.reference,
        lipid_decon=:L2, matlab_z_apodization=true, do_B0_correction=true)
    @test label.(first(MRSI.online_steps(online))) == ["Raw data reading", "Frequency drift",
        "Noise decorrelation and coil compression", "FOV shift", "Conjugation", "Frequency offset",
        "Density compensation", "Fourier transform", "Fourier transform", "Nuisance peak removal",
        "Apodization", "RF coil combination", "B0 correction", "Zero-filling"]

    denoise = (; window=(2, 2, 1), indices=[[4], [5], [1, 2], [3]], modes=[144, 4], opt_shrink=true, n_rep=1)
    steps, skipped = MRSI.online_steps(with(reconstruction_plan(:deuterium, info); shared..., denoise_options=denoise))
    @test label.(steps) == ["Raw data reading", "Noise decorrelation and coil compression", "FOV shift",
        "Conjugation", "Frequency offset", "Density compensation", "Fourier transform", "Fourier transform",
        "Denoising", "Zero-filling"]
    @test only(filter(s -> s.method == "Frequency drift correction", skipped)).reason == "frequency_drift_correction=nothing"
end

@testitem "provenance: a run of another nucleus names no nucleus it was not given" setup = [ProvenanceData] begin
    info = read_scan_info(datfile)
    @test reconstruction_plan(:online, info).nucleus == "1H"

    # a 31P run records 31P and nothing of 2H
    json = mktemp() do path, io
        close(io)
        reconstruct_deuterium(datfile; gyromagnetic_ratio=17.235, provenance=path)
        read(path, String)
    end
    @test field(json, "Nucleus") == "31P"
    # the lines with the input path may name anything
    @test !occursin("2H", join(filter(l -> !occursin(r"\"(Path|Julia)\":", l), split(json, '\n')), '\n'))
    @test MRSI.CITATIONS["dmi"][2] ∉ dois_in(json)
end

@testitem "provenance: citations follow the acquisition" setup = [ProvenanceData] begin
    info = read_scan_info(datfile)
    with(plan; kw...) = MRSI.ReconstructionPlan(; (f => get(kw, f, getfield(plan, f)) for f in fieldnames(MRSI.ReconstructionPlan))...)
    cited(steps, method) = reduce(vcat, [s.citations for s in steps if s.method == method]; init=String[])
    z_cited(plan) = last(filter(s -> s.method == "Fourier transform", first(MRSI.online_steps(plan)))).citations

    online = reconstruction_plan(:online, info)
    @test online.field_strength ≈ info[:larmor_frequency] / 1e6 / MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI
    @test online.proton
    @test isnothing(MRSI.field_strength_tesla(MRSI.MeasurementInfo(Dict(:mrsi => MRSI.ScanInfo(Dict(), Dict())))))
    deuterium_header = Dict{Symbol,Any}(:larmor_frequency => 45_700_000, :gyromagnetic_ratio => MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI_2H)
    @test MRSI.field_strength_tesla(MRSI.MeasurementInfo(Dict(:mrsi => MRSI.ScanInfo(deuterium_header, Dict())))) ≈ 45.7 / 6.536
    @test !MRSI.is_proton(MRSI.ScanInfo(deuterium_header, Dict()))

    # the interleaved calibration scan is the reference scan; a prescan reference is plain MUSICAL
    @test cited(first(MRSI.online_steps(online)), "RF coil combination") == ["musical", "imusical"]
    @test cited(first(MRSI.online_steps(with(online; coil_source=:prescan))), "RF coil combination") == ["musical"]
    @test cited(first(MRSI.online_steps(with(online; coil_source=:supplied))), "RF coil combination") == ["musical"]

    # 3D proton encoding papers only for more than one partition, the 3 T one only near 3 T
    @test isempty(z_cited(online))
    @test isempty(z_cited(with(online; field_strength=2.89)))
    @test z_cited(with(online; grid=(32, 32, 5))) == ["crt3d"]
    @test z_cited(with(online; grid=(32, 32, 5), field_strength=2.89)) == ["crt3d", "crt3t"]
    @test z_cited(with(online; grid=(32, 32, 5), field_strength=1.5)) == ["crt3d"]
    @test z_cited(with(online; grid=(32, 32, 5), field_strength=nothing)) == ["crt3d"]
    @test isempty(z_cited(with(online; grid=(32, 32, 5), field_strength=2.89, proton=false)))

    # 2H data cite the deuterium CRT paper instead, on either route; 31P neither; 1H the 3D proton papers on either route
    deuterium = with(reconstruction_plan(:deuterium, info); grid=(32, 32, 5), field_strength=2.89, proton=false, nucleus="2H")
    steps, _ = MRSI.online_steps(deuterium)
    @test cited(steps, "Raw data reading") == ["crt", "dmi"]
    @test isempty(last(filter(s -> s.method == "Fourier transform", steps)).citations)
    @test cited(first(MRSI.online_steps(with(online; proton=false, nucleus="2H"))), "Raw data reading") == ["crt", "dmi"]
    @test cited(first(MRSI.online_steps(with(deuterium; nucleus="31P"))), "Raw data reading") == ["crt"]
    @test cited(first(MRSI.online_steps(online)), "Raw data reading") == ["crt"]
    proton_steps = first(MRSI.online_steps(with(reconstruction_plan(:online, info); grid=(32, 32, 5), field_strength=2.89)))
    @test cited(proton_steps, "Raw data reading") == ["crt"]
    @test last(filter(s -> s.method == "Fourier transform", proton_steps)).citations == ["crt3d", "crt3t"]

    # every key a step can cite resolves
    for plan in (online, with(online; grid=(32, 32, 5), field_strength=2.89), deuterium),
        steps in (first(MRSI.online_steps(plan)),), s in steps
        @test all(k -> haskey(MRSI.CITATIONS, k), s.citations)
    end
end

@testitem "provenance: the recorded command replays the run" setup = [ProvenanceData] begin
    replay(json) = unescape_string(match(r"\"Julia\": \"(using .*)\"", json).captures[1])
    record(reco; kw...) = mktemp() do path, io
        close(io)
        result = reco(datfile; provenance=path, kw...)
        result, read(path, String)
    end

    # options that the prescan step and the file reader consume are recorded as well;
    # without denoising the replay needs no TensorMPPCA;
    # the filename methods are MRSITwix's, so the replay of a raw file loads it
    online, json = record(reconstruct_online; do_noise_decorrelation=false)
    @test startswith(replay(json), "using MRSI, MRSITwix; reconstruct_online(raw\"")
    @test occursin("do_noise_decorrelation=false", replay(json))
    @test !occursin("from the noise scan", json)
    @test Core.eval(Module(), Meta.parse(replay(json)))[:mrsi] == online[:mrsi]

    # the deprecated reconstruct_deuterium records the reconstruct_online run it is
    deuterium, json = record(reconstruct_deuterium; old_headers=false, n_fid=136)
    @test startswith(replay(json), "using MRSI, MRSITwix; reconstruct_online(raw\"")
    @test occursin("old_headers=false", replay(json))
    @test occursin("n_fid=136", replay(json))
    @test Core.eval(Module(), Meta.parse(replay(json)))[:mrsi] == deuterium[:mrsi]

    # the denoising lives in TensorMPPCA, which the replay loads only when it denoised
    source = (packages=("MRSI", "MRSITwix"), input="raw\"scan.dat\"")
    julia(denoised) = Dict(MRSI.reproduce_block("reconstruct_deuterium", source, (; denoise=denoised); denoised))["Julia"]
    @test startswith(julia(true), "using MRSI, MRSITwix, TensorMPPCA; reconstruct_deuterium(raw\"scan.dat\"; ")
    @test startswith(julia(false), "using MRSI, MRSITwix; ")
    @test isnothing(Dict(MRSI.reproduce_block("reconstruct_online", nothing, (; online=true)))["Julia"])
end
