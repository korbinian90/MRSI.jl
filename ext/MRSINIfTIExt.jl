# MIT licensed like the rest of MRSI.jl. Writes reconstructed FIDs as NIfTI-MRS once NIfTI is loaded.
module MRSINIfTIExt

import MRSI, NIfTI
using Dates, LinearAlgebra

# ppm of the spectrometer frequency; the table of the nuclei MRSI.jl reconstructs, others leave the key out
const SPEC_FREQ_CHEM_SHIFT = Dict("1H" => 4.7, "2H" => 4.8, "31P" => 0.0)
const NIFTI_MRS_ECODE = Int32(44)
const MM_AND_SECONDS = 10

known(info, key) = haskey(info, key) && !isnothing(info[key])

# the volumes of `csi` as one array and the tags of its dimensions from the fifth on; a single coil is dropped
function stack_volumes(csi)
    volumes = csi isa AbstractVector{<:AbstractArray} ? csi : [csi]
    tags = String[]
    arrays = map(volumes) do volume
        ndims(volume) in (4, 5) || throw(ArgumentError("a volume is (x, y, z, FID) or (x, y, z, FID, coil), got $(ndims(volume)) dimensions"))
        array = Array{ComplexF32}(volume)
        return ndims(array) == 5 && size(array, 5) == 1 ? dropdims(array; dims=5) : array
    end
    allequal(size.(arrays)) || throw(ArgumentError("the volumes differ in size"))
    ndims(first(arrays)) == 5 && push!(tags, "DIM_COIL")
    length(arrays) > 1 && push!(tags, "DIM_MEAS")
    return length(arrays) == 1 ? only(arrays) : stack(arrays), tags
end

# the conjugation of the k-space data shapes the spatial orientation too: the record says whether it was skipped
conjugation_skipped(record) = any(("Method" => "Conjugation") in step for step in get(Dict(record), "NotApplied", []))

# NIfTI-MRS spells a nucleus as mass number and upper-case symbol: "1H", "23NA"
nifti_mrs_nucleus(name) = uppercase(name)

# voxel to RAS world, from the patient-frame (LPS) affine the way the Python stage derives its outputs' affine
function ras_affine(scan_info, n, voxel)
    lps = MRSI.build_patient_affine(scan_info; matrix_size=n, voxel_size=voxel, axis_convention=:lps)
    return Diagonal([-1.0, -1.0, 1.0, 1.0]) * lps
end

function header_object(scan_info, dwell, nucleus, tags, provenance)
    larmor = Float64(scan_info[:larmor_frequency]) / 1e6
    header = MRSI.obj("SpectrometerFrequency" => [larmor], "ResonantNucleus" => [nucleus])
    shift = get(SPEC_FREQ_CHEM_SHIFT, nucleus, nothing)
    isnothing(shift) || push!(header, "SpecFreqChemShift" => shift)
    push!(header, "SpectralWidth" => 1 / dwell)
    known(scan_info, :echo_time) && push!(header, "EchoTime" => scan_info[:echo_time] / 1e3)
    known(scan_info, :repetition_time) && push!(header, "RepetitionTime" => scan_info[:repetition_time] / 1e3)
    known(scan_info, :flip_angle) && push!(header, "ExcitationFlipAngle" => Float64(scan_info[:flip_angle]))
    push!(header, "kSpace" => [false, false, false],
        "ConversionMethod" => "MRSI.jl $(something(MRSI.package_version(), "unknown"))",
        "ConversionTime" => MRSI.iso8601(Dates.now(Dates.UTC)))
    isnothing(scan_info[:filename]) || push!(header, "OriginalFile" => [basename(scan_info[:filename])])
    for (i, tag) in enumerate(tags)
        push!(header, "dim_$(i + 4)" => tag)
    end
    if !isnothing(provenance)
        record = Dict(provenance)
        haskey(record, "ProcessingApplied") && push!(header, "ProcessingApplied" => record["ProcessingApplied"])
        # the call (`Reproduce`) stays in the provenance sidecar: it holds the input and folder paths
        user = MRSI.obj("Description" => "MRSI.jl reconstruction record: the steps not applied, " *
                                         "the papers to cite and the software versions.")
        for key in ("SchemaVersion", "Pipeline", "NotApplied", "Citations", "Software")
            haskey(record, key) && push!(user, key => record[key])
        end
        push!(header, "MRSI.jl" => user)
    end
    return header
end

# the extension is a multiple of 16 bytes with its 8 byte head; spaces keep the JSON free of NUL bytes
function extension_data(header)
    json = Vector{UInt8}(codeunits(MRSI.to_json(header)))
    return append!(json, fill(UInt8(' '), mod(-(8 + length(json)), 16)))
end

# matrix size and voxel size of the acquisition, before any resizing of the output grid
function acquisition_grid(scan_info, scan)
    matrix = (Int(scan[:n_frequency]), Int(scan[:n_frequency]), Int(max(scan[:n_part], 1)))
    return matrix, (scan_info[:fov_readout] / matrix[1], scan_info[:fov_phase] / matrix[2], scan_info[:fov_slice] / matrix[3])
end

function bids_sidecar(header, scan_info, scan, n_fid)
    known(scan_info, :echo_time) || throw(ArgumentError("bids=true needs the echo time of the protocol, scan_info has none"))
    header = Dict(header)
    sidecar = MRSI.obj("ResonantNucleus" => header["ResonantNucleus"], "SpectrometerFrequency" => header["SpectrometerFrequency"],
        "SpectralWidth" => header["SpectralWidth"], "EchoTime" => header["EchoTime"])
    haskey(header, "RepetitionTime") && push!(sidecar, "RepetitionTime" => header["RepetitionTime"])
    haskey(header, "ExcitationFlipAngle") && push!(sidecar, "FlipAngle" => header["ExcitationFlipAngle"])
    matrix, voxel = acquisition_grid(scan_info, scan)
    push!(sidecar, "NumberOfSpectralPoints" => n_fid, "AcquisitionVoxelSize" => collect(voxel),
        "MatrixSize" => collect(matrix), "MRAcquisitionType" => matrix[3] > 1 ? "3D" : "2D",
        "EncodingTechnique" => MRSI.is_density_weighted(scan) ? "Density-weighted concentric ring trajectory" : "Concentric ring trajectory",
        "ScanningSequence" => "MRSI")
    known(scan_info, :nominal_b0) && scan_info[:nominal_b0] > 0 && push!(sidecar, "MagneticFieldStrength" => scan_info[:nominal_b0])
    haskey(header, "SpecFreqChemShift") && push!(sidecar, "ChemicalShiftOffset" => header["SpecFreqChemShift"])
    return sidecar
end

function MRSI.save_nifti_mrs(path::AbstractString, csi, scan_info; provenance=nothing, bids=false)
    scan = scan_info[:mrsi]
    !isnothing(provenance) && conjugation_skipped(provenance) &&
        throw(ArgumentError("save_nifti_mrs needs the default conj_in_beginning=true, the record lists the conjugation as not applied"))
    data, tags = stack_volumes(csi)
    nucleus = MRSI.nucleus_name(scan_info[:gyromagnetic_ratio])
    isnothing(nucleus) && error("the nucleus of the measurement is not one MRSI.jl knows")
    nucleus = nifti_mrs_nucleus(nucleus)
    dwell = scan[:dwelltime] / 1e9 # ns to s

    n = size(data)[1:3]
    voxel = (scan_info[:fov_readout] / n[1], scan_info[:fov_phase] / n[2], scan_info[:fov_slice] / n[3])
    affine = ras_affine(scan_info, n, voxel)
    zooms = Tuple(norm(affine[1:3, j]) for j in 1:3)

    header = header_object(scan_info, dwell, nucleus, tags, provenance)
    sidecar = bids ? bids_sidecar(header, scan_info, scan, size(data, 4)) : nothing
    ext = NIfTI.NIfTIExtension(NIFTI_MRS_ECODE, extension_data(header))
    volume = NIfTI.NIVolume(data, [ext]; nifti2=true, intent_name="mrs_v0_11", xyzt_units=MM_AND_SECONDS,
        voxel_size=zooms, time_step=dwell, orientation=Float32.(affine[1:3, :]))
    # the header keeps double precision where the constructor takes single precision
    volume.header.pixdim = (volume.header.pixdim[1], zooms..., dwell, volume.header.pixdim[6:8]...)
    NIfTI.niwrite(path, volume)

    if bids
        stem = replace(path, r"\.nii(\.gz)?$" => "")
        write(stem * ".json", MRSI.to_json(sidecar), "\n")
    end
    return path
end

end
