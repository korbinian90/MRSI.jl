using TestItemRunner

@testitem "core: no raw-file field or sequence names in src" begin
    using MRSI
    names = ["alICEProgramPara", "alFree", "adFree", "WipMem", "wipMem", "MeasYaps", "\"Meas\"", "\"Dicom\"",
             "\"Phoenix\"", "sSpecPara", "sSliceArray", "sKSpace", "sRXSPEC", "sTXSPEC", "sCoilSelectMeas",
             "sProtConsistencyInfo", "ucUncombImages", "tSequenceFileName", "flReadoutOSFactor", "alDwellTime",
             "lAverages", "ice_param", "IceProgramPara", "MDH", "twix", "Twix", "ScanHeaderVD", "csi_fid", "comm1818",
             "release2", "fidesi", "fn_bs_dw", "ACQEND"]
    src = joinpath(pkgdir(MRSI), "src")
    hits = [(relpath(file, src), i, name) for (root, _, files) in walkdir(src) for f in files if endswith(f, ".jl")
            for file in (joinpath(root, f),) for (i, line) in enumerate(eachline(file)) for name in names
            if occursin(name, line)]
    @test isempty(hits)
end

@testitem "core: the former names only appear in the deprecated aliases" begin
    using MRSI
    names = [r"reconstruct_like_ICE", r"ONLINE", r"PATREFSCAN", r"PATREFANDIMASCAN", r"NOISADJSCAN", r"PHASCOR",
             r"\bice\b", r"[Nn]avigator"]
    # paper titles are cited as published
    titles = [first(c) for c in values(MRSI.CITATIONS)]
    unquoted(line) = foldl((l, t) -> replace(l, t => ""), titles; init=line)
    src = joinpath(pkgdir(MRSI), "src")
    hits = [(relpath(file, src), i, name) for (root, _, files) in walkdir(src) for f in files
            if endswith(f, ".jl") && f != "deprecated.jl" for file in (joinpath(root, f),)
            for (i, line) in enumerate(eachline(file)) for text in (unquoted(line),) for name in names
            if occursin(name, text)]
    @test isempty(hits)
end
