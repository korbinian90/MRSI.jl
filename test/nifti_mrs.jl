using TestItemRunner

@testsnippet NiftiMrsData begin
    using MRSI, MRSITwix, NIfTI, JSON, LinearAlgebra

    # an oblique slab; `oblique_ref_ras` is the RAS affine of the scanner image of the same scan
    function slab_info(; nucleus=42.57747892, larmor=297_223_354, weighted=false, n_part=31, extra=Dict{Symbol,Any}())
        general = Dict{Symbol,Any}(
            :position => [6.92329893829, -1.99288837282, 3.05888252954],
            :slice_normal => [0.479084, 0.039831, 0.876865],
            :in_plane_rotation => 0.057056325592,
            :fov_readout => 220.0, :fov_phase => 220.0, :fov_slice => 140.0,
            :larmor_frequency => larmor, :nominal_b0 => 6.98, :gyromagnetic_ratio => nucleus,
            :filename => "/data/measurement 7.dat", :protocol_n_circles => weighted ? 20 : 25,
            :density_selection => weighted ? 0 : 1, :echo_time => 1.3, :repetition_time => 600.0, :flip_angle => 42.0)
        merge!(general, extra)
        individual = Dict{Symbol,Any}(:n_frequency => 50, :n_part => n_part, :dwelltime => 2.0e5)
        return MRSI.MeasurementInfo(Dict(:mrsi => MRSI.ScanInfo(general, individual)))
    end
    oblique_ref_ras = [-4.389357 -0.250712 -0.179882 118.372795
                       0.304084 -3.850194 -2.163605 112.410461
                       -0.033246 -2.114979 3.960036 -3.710128
                       0.0 0.0 0.0 1.0]

    mrs_json(volume) = JSON.parse(String(copy(volume.extensions[1].edata)))
    ras(info, n) = MRSI.build_patient_affine(info; matrix_size=n,
        voxel_size=(info[:fov_readout] / n[1], info[:fov_phase] / n[2], info[:fov_slice] / n[3]), axis_convention=:ras)
end

@testitem "NIfTI-MRS: volume, geometry and dimension tags" setup = [NiftiMrsData] begin
    info = slab_info()
    dir = mktempdir()
    dwell = 2.0e5 / 1e9

    # the full grid of the reference affine
    csi = rand(ComplexF32, 50, 50, 31, 4)
    path = MRSI.save_nifti_mrs(joinpath(dir, "full.nii"), csi, info)
    volume = niread(path)
    @test volume.raw == csi
    @test volume.header isa NIfTI.NIfTI1Header
    @test volume.header.intent_name[1:9] == Tuple(codeunits("mrs_v0_11"))
    @test volume.header.xyzt_units == 10
    @test volume.header.pixdim[5] == Float32(dwell)
    @test time_step(volume.header) ≈ 1000 * Float32(dwell) # ms
    @test volume.extensions[1].ecode == 44
    @test (8 + length(volume.extensions[1].edata)) % 16 == 0
    @test getaffine(volume) ≈ oblique_ref_ras atol = 1e-3
    @test NIfTI.get_qform(volume) ≈ NIfTI.get_sform(volume) atol = 1e-3
    @test NIfTI.get_qform(volume) ≈ oblique_ref_ras atol = 1e-3
    @test collect(voxel_size(volume.header)) ≈ [norm(oblique_ref_ras[1:3, j]) for j in 1:3] atol = 1e-4
    header = mrs_json(volume)
    @test !any(startswith("dim_"), keys(header))

    # the RAS affine is the LPS patient-frame affine with the first two axes negated
    n = (6, 5, 4)
    lps = MRSI.build_patient_affine(info; matrix_size=n,
        voxel_size=(220.0 / 6, 220.0 / 5, 140.0 / 4), axis_convention=:lps)
    expected = Diagonal([-1.0, -1.0, 1.0, 1.0]) * lps
    @test expected ≈ ras(info, n)

    # coils, repetitions and both, on a small grid
    small = rand(ComplexF32, n..., 7)
    coils = rand(ComplexF32, n..., 7, 3)
    cases = [(small, small, []), (coils, coils, ["DIM_COIL"]),
             ([small, 2small], cat(small, 2small; dims=5), ["DIM_MEAS"]),
             ([coils, 2coils], cat(coils, 2coils; dims=6), ["DIM_COIL", "DIM_MEAS"]),
             ([small], small, []),
             (reshape(small, n..., 7, 1), small, [])]
    for (i, (input, data, tags)) in enumerate(cases)
        back = niread(MRSI.save_nifti_mrs(joinpath(dir, "case$i.nii.gz"), input, info))
        @test back.raw == data
        @test back.header.dim[1] == 4 + length(tags)
        tagged = mrs_json(back)
        @test [tagged["dim_$(4 + j)"] for j in eachindex(tags)] == tags
        @test sort(filter(startswith("dim_"), collect(keys(tagged)))) == ["dim_$(4 + j)" for j in eachindex(tags)]
        @test getaffine(back) ≈ expected atol = 1e-3
        @test NIfTI.get_qform(back) ≈ getaffine(back) atol = 1e-3
        @test back.header.pixdim[5] == Float32(dwell)
    end
    @test_throws ArgumentError MRSI.save_nifti_mrs(joinpath(dir, "bad.nii"), rand(ComplexF32, 2, 2, 2), info)
    @test_throws ArgumentError MRSI.save_nifti_mrs(joinpath(dir, "bad.nii"), [small, coils], info)
end

@testitem "NIfTI-MRS: header extension" setup = [NiftiMrsData] begin
    dir = mktempdir()
    csi = rand(ComplexF32, 4, 4, 3, 16)
    for (nucleus, larmor, name, shift) in ((42.57747892, 297_223_354, "1H", 4.7), (6.536, 45_625_552, "2H", 4.8),
                                           (17.235, 120_000_000, "31P", 0.0), (11.2625, 78_000_000, "23NA", nothing))
        info = slab_info(; nucleus, larmor)
        path = MRSI.save_nifti_mrs(joinpath(dir, "$name.nii"), csi, info)
        volume = niread(path)
        extension = volume.extensions[1].edata
        @test !any(iszero, extension)
        @test all(==(UInt8(' ')), extension[findlast(==(UInt8('}')), extension)+1:end])
        header = mrs_json(volume)
        @test header["SpectrometerFrequency"] == [larmor / 1e6]
        @test header["SpectrometerFrequency"][1] isa Float64
        @test header["ResonantNucleus"] == [name]
        @test all(x -> x isa String, header["ResonantNucleus"])
        if isnothing(shift)
            @test !haskey(header, "SpecFreqChemShift")
        else
            @test header["SpecFreqChemShift"] == shift
        end
        @test header["SpectralWidth"] == 1 / (2.0e5 / 1e9)
        @test header["EchoTime"] ≈ 1.3e-3
        @test header["RepetitionTime"] ≈ 0.6
        @test header["ExcitationFlipAngle"] == 42.0
        @test header["kSpace"] == [false, false, false]
        @test startswith(header["ConversionMethod"], "MRSI.jl ")
        @test occursin(r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d{3}$", header["ConversionTime"])
        @test header["OriginalFile"] == ["measurement 7.dat"]
        @test !haskey(header, "MRSI.jl") && !haskey(header, "ProcessingApplied")
    end

    # values the protocol does not state are not written
    info = slab_info(; extra=Dict{Symbol,Any}(:echo_time => nothing, :repetition_time => nothing, :flip_angle => nothing))
    header = mrs_json(niread(MRSI.save_nifti_mrs(joinpath(dir, "unstated.nii"), csi, info)))
    @test all(!haskey(header, k) for k in ("EchoTime", "RepetitionTime", "ExcitationFlipAngle"))
end

@testitem "NIfTI-MRS: the provenance record" setup = [NiftiMrsData] begin
    dir = mktempdir()
    info = MRSITwix.read_scan_info("$(@__DIR__)/data/test.dat")
    reco = reconstruct_online(info; provenance=joinpath(dir, "record.json"))
    csi = reco[:mrsi]
    record = reco[:provenance]
    path = MRSI.save_nifti_mrs(joinpath(dir, "reco.nii.gz"), csi, info; provenance=record)
    volume = niread(path)
    header = mrs_json(volume)
    @test volume.raw == cat(csi...; dims=ndims(first(csi)) + 1) || volume.raw == only(csi)
    @test header["ProcessingApplied"] == JSON.parse(MRSI.to_json(record))["ProcessingApplied"]
    @test header["EchoTime"] ≈ info[:echo_time] / 1e3
    user = header["MRSI.jl"]
    @test user["Description"] isa String && !isempty(user["Description"])
    @test sort(collect(keys(user))) == sort(["Description", "SchemaVersion", "Pipeline", "NotApplied", "Citations", "Software"])
    @test header["OriginalFile"] == ["test.dat"]
    # the standard keys of the record stay out of the user object
    @test !haskey(user, "ProcessingApplied")

    # the call of the record holds the input and folder paths and stays in the provenance sidecar
    folder = mktempdir(; prefix="scratch_folder_")
    reco = reconstruct_online(info; mmap=folder, provenance=joinpath(dir, "mapped.json"))
    @test occursin(basename(folder), MRSI.to_json(reco[:provenance]))
    text = String(copy(niread(MRSI.save_nifti_mrs(joinpath(dir, "mapped.nii"), reco[:mrsi], info; provenance=reco[:provenance])).extensions[1].edata))
    directories = (dirname(abspath(info[:filename])), folder)
    @test !any(occursin(d, text) for d in directories)
    @test !any(occursin(replace(d, '/' => '\\'), text) || occursin(replace(d, '/' => "\\\\"), text) for d in directories)
    @test !occursin(basename(folder), text) && !occursin("Reproduce", text)

    # the conjugation shapes the orientation in space, FIDs without it are refused
    skipped = MRSI.obj("NotApplied" => [MRSI.obj("Method" => "Conjugation", "Reason" => "conj_in_beginning=false")])
    fids = rand(ComplexF32, 3, 3, 2, 8)
    @test niread(MRSI.save_nifti_mrs(joinpath(dir, "a.nii"), fids, slab_info())).raw == fids
    @test_throws r"needs the default conj_in_beginning=true" MRSI.save_nifti_mrs(joinpath(dir, "b.nii"), fids, slab_info(); provenance=skipped)
    @test !isfile(joinpath(dir, "b.nii"))
    other = MRSI.obj("NotApplied" => [MRSI.obj("Method" => "FOV shift", "Reason" => "do_fov_shift=false")])
    @test niread(MRSI.save_nifti_mrs(joinpath(dir, "c.nii"), fids, slab_info(); provenance=other)).raw == fids
end

@testitem "NIfTI-MRS: the spectrum of a stored FID peaks at its ppm" setup = [NiftiMrsData] begin
    dir = mktempdir()
    for (nucleus, larmor, p) in ((42.57747892, 297_223_354, 2.0), (6.536, 45_625_552, 4.0), (17.235, 120_000_000, 3.0))
        info = slab_info(; nucleus, larmor)
        n, mhz = 128, larmor / 1e6
        header = mrs_json(niread(MRSI.save_nifti_mrs(joinpath(dir, "probe.nii"), zeros(ComplexF32, 2, 2, 2, n), info)))
        c = get(header, "SpecFreqChemShift", 0.0)
        dwell = 2.0e5 / 1e9
        t = (0:n-1) .* dwell
        fid = ComplexF32.(exp.(-im * 2π * (p - c) * mhz .* t))
        csi = repeat(reshape(fid, 1, 1, 1, n), 2, 2, 2, 1)
        volume = niread(MRSI.save_nifti_mrs(joinpath(dir, "probe.nii"), csi, info))
        stored = volume.raw[1, 1, 1, :]
        spectrum = MRSI.fftshift(MRSI.fft(conj(stored)))
        f = MRSI.fftshift(MRSI.fftfreq(n, 1 / volume.header.pixdim[5]))
        ppm = c .+ f ./ mhz
        @test abs(ppm[argmax(abs.(spectrum))] - p) <= step(f) / mhz
    end
end

@testitem "NIfTI-MRS: the BIDS sidecar" setup = [NiftiMrsData] begin
    dir = mktempdir()
    csi = rand(ComplexF32, 4, 4, 3, 16)
    for weighted in (false, true)
        info = slab_info(; weighted)
        path = MRSI.save_nifti_mrs(joinpath(dir, "sub-01_mrs$weighted.nii.gz"), csi, info; bids=true)
        sidecar = JSON.parsefile(joinpath(dir, "sub-01_mrs$weighted.json"))
        header = mrs_json(niread(path))
        for key in ("ResonantNucleus", "SpectrometerFrequency", "SpectralWidth", "EchoTime", "RepetitionTime")
            @test sidecar[key] == header[key]
        end
        @test sidecar["FlipAngle"] == header["ExcitationFlipAngle"]
        @test sidecar["ChemicalShiftOffset"] == header["SpecFreqChemShift"]
        @test sidecar["ResonantNucleus"] == ["1H"]
        @test sidecar["NumberOfSpectralPoints"] == 16
        # the acquisition, not the 4 x 4 x 3 output grid
        @test sidecar["MatrixSize"] == [50, 50, 31]
        @test sidecar["AcquisitionVoxelSize"] ≈ [220 / 50, 220 / 50, 140 / 31]
        @test sidecar["MRAcquisitionType"] == "3D"
        @test sidecar["EncodingTechnique"] == (weighted ? "Density-weighted concentric ring trajectory" : "Concentric ring trajectory")
        @test sidecar["ScanningSequence"] == "MRSI"
        @test sidecar["MagneticFieldStrength"] == 6.98
    end

    # a 2D slab, a sidecar only on request, the stem without .nii
    info = slab_info(; n_part=1)
    path = MRSI.save_nifti_mrs(joinpath(dir, "plain.nii"), rand(ComplexF32, 4, 4, 1, 16), info)
    @test !isfile(joinpath(dir, "plain.json"))
    MRSI.save_nifti_mrs(joinpath(dir, "twod.nii"), rand(ComplexF32, 4, 4, 3, 16), info; bids=true)
    twod = JSON.parsefile(joinpath(dir, "twod.json"))
    @test twod["MRAcquisitionType"] == "2D" && twod["MatrixSize"] == [50, 50, 1]

    # EchoTime is required by BIDS
    unstated = slab_info(; extra=Dict{Symbol,Any}(:echo_time => nothing))
    @test_throws ArgumentError MRSI.save_nifti_mrs(joinpath(dir, "no_te.nii"), csi, unstated; bids=true)
    @test !isfile(joinpath(dir, "no_te.json"))
end
