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
