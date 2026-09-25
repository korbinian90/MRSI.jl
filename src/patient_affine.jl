## Build a 4×4 voxel→patient affine for NIfTI sform/qform, sourced from the
## same protocol fields (sSliceArray position + normal, dInPlaneRot, FOV)
## that the scanner's DICOM geometry uses. Without this, every NIfTI written downstream gets
## an identity-rotation affine and won't overlay on a structural T1/MPRAGE.
##
## Convention: returns a matrix in **Siemens raw axis order (Cor, Sag, Tra)**
## that maps integer voxel index (0-indexed) → patient-frame mm. Most viewers
## treat sform_code=1 (scanner anatomical) as RAS, so a caller that wants
## strict NIfTI-RAS overlay against an MNI-space T1 may need to apply the
## (Cor,Sag,Tra) → (R,A,S) sign flip. For MRSI ↔ structural overlay where
## both files originate from the same DAT, this convention is self-consistent.

"""
    slice_basis_rotation(slice_normal)

Rotation mapping patient-frame (Cor, Sag, Tra) so that `slice_normal` lands on
`[0, 0, 1]`, matching the scanner's choice of the remaining (row, column) basis: the
zero-in-plane-rotation row direction is perpendicular to the true Sag
(left-right) axis. `Rotations.rotation_between` instead returns the
minimal-angle rotation, which leaves an unwanted twist around `slice_normal`
for oblique slices (validated against a real reference affine to sub-mm on an
oblique 3 T case; see test/patient_affine.jl).
"""
function slice_basis_rotation(slice_normal)
    normal = slice_normal ./ norm(slice_normal)
    row = cross([0.0, 1.0, 0.0], normal)
    if norm(row) < 1e-6
        # normal ~ Sag axis (pure sagittal slice): the Sag cross degenerates.
        # Untested fallback — no reference affine for this case yet.
        row = cross([0.0, 0.0, 1.0], normal)
    end
    row = row ./ norm(row)
    col = cross(normal, row)
    return transpose(hcat(row, col, normal))
end

"""
    build_patient_affine(scan_info; matrix_size=nothing, voxel_size=nothing,
                         axis_convention=:siemens, scan_type=:ONLINE)

Compute the 4×4 voxel→patient-frame affine matrix for a reconstructed CSI
volume, mirroring the geometry ICE attaches to its DICOM output.

If `matrix_size` and `voxel_size` are not supplied they are derived from
`scan_info[scan_type]` (default `:ONLINE`). Pass them explicitly when the
output grid differs from the recon-time grid (e.g. zerofilled output).

# Arguments
- `scan_info::MeasurementInfo` — must expose `:position`, `:slice_normal`,
  `:in_plane_rotation`.
- `matrix_size::NTuple{3,Int}` — `(Nx, Ny, Nz)` of the output grid.
- `voxel_size::NTuple{3,<:Real}` — `(vx, vy, vz)` in mm.
- `axis_convention::Symbol` — `:siemens` (default; raw Cor/Sag/Tra),
  `:lps` (DICOM convention), or `:ras` (NIfTI canonical).
- `scan_type::Symbol` — which scan_info block to source defaults from.

# Returns
4×4 `Matrix{Float64}` suitable for assignment to `NIVolume`'s sform/qform or
`nibabel.Nifti1Image`'s affine.
"""
function build_patient_affine(scan_info;
                              matrix_size::Union{Nothing,NTuple{3,Int}} = nothing,
                              voxel_size::Union{Nothing,NTuple{3,<:Real}} = nothing,
                              axis_convention::Symbol = :siemens,
                              scan_type::Symbol = :ONLINE)
    if matrix_size === nothing || voxel_size === nothing
        info = scan_info[scan_type]
        matrix_size === nothing && (matrix_size = (Int(info[:n_frequency]),
                                                    Int(info[:n_frequency]),
                                                    Int(max(info[:n_part], 1))))
        voxel_size === nothing && (voxel_size = (Float64(scan_info[:fov_readout]) / matrix_size[1],
                                                  Float64(scan_info[:fov_phase])   / matrix_size[2],
                                                  Float64(scan_info[:fov_slice])   / matrix_size[3]))
    end
    # Same rotation as fov_shift.jl:4-6, but applied in the inverse direction
    # since we map voxel→patient (fov_shift maps patient→voxel).
    R1 = slice_basis_rotation(scan_info[:slice_normal])
    R2 = RotZ(-scan_info[:in_plane_rotation])
    R  = R2 * R1
    R_voxel_to_patient = transpose(Matrix(R))   # 3×3 orthogonal → inverse via transpose

    # fov_shift.jl:13-14 pairs array axis 1 (x_coordinates) with the rotated
    # frame's *second* component and array axis 2 with its first, not the
    # naive 1:1 order. Match that here so the affine describes the same grid
    # the reconstruction actually produced.
    R_voxel_to_patient = R_voxel_to_patient[:, [2, 1, 3]]

    vx, vy, vz = voxel_size
    Nx, Ny, Nz = matrix_size

    # `:position` is the SLICE-CENTER patient-frame coord (Cor, Sag, Tra).
    # ImagePositionPatient in DICOM is the CENTER of voxel (0,0,0) of the
    # first slice. Offset is therefore half the in-plane FOV (along each
    # in-plane voxel axis) and zero in the slice direction (first slice).
    pos_center = Vector{Float64}(scan_info[:position])
    pos_voxel000 = pos_center .- R_voxel_to_patient * [vx * (Nx - 1) / 2,
                                                       vy * (Ny - 1) / 2,
                                                       vz * (Nz - 1) / 2]

    aff = Matrix{Float64}(undef, 4, 4)
    aff[1:3, 1] = R_voxel_to_patient[:, 1] .* vx
    aff[1:3, 2] = R_voxel_to_patient[:, 2] .* vy
    aff[1:3, 3] = R_voxel_to_patient[:, 3] .* vz
    aff[1:3, 4] = pos_voxel000
    aff[4, :]   = [0.0, 0.0, 0.0, 1.0]

    if axis_convention === :siemens
        return aff
    elseif axis_convention === :lps
        # Siemens (Cor, Sag, Tra) → DICOM LPS (L=Sag, P=Cor, S=Tra)
        # NB: Siemens dSag positive = patient LEFT in standard supine head-first.
        P = [0.0 1.0 0.0 0.0;
             1.0 0.0 0.0 0.0;
             0.0 0.0 1.0 0.0;
             0.0 0.0 0.0 1.0]
        return P * aff
    elseif axis_convention === :ras
        # LPS → RAS flips x and y signs
        P = [0.0 -1.0 0.0 0.0;
             -1.0 0.0 0.0 0.0;
             0.0 0.0  1.0 0.0;
             0.0 0.0  0.0 1.0]
        return P * aff
    else
        error("Unknown axis_convention: $axis_convention. Use :siemens, :lps, or :ras.")
    end
end

