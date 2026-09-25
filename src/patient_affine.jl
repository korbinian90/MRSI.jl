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
    siemens_orientation_class(sag, cor, tra)

Classify a slice normal (Siemens PCS Sag/Cor/Tra components) as `:sagittal`,
`:coronal` or `:transverse`. Reimplements the tie-breaking of the scanner's
The scanner's rule, following spec2nii's Python transcription
(`spec2nii/GSL/gslfunctions.py::class_ori`, BSD-3-Clause,
https://github.com/wexeee/spec2nii) — not copied, but the same branch
structure so it can be checked against spec2nii's own output.

Equality is exact (`==`), matching the scanner, not spec2nii's `np.isclose`: mixing
an approximate equality into a branch set whose other terms are exact `<`/`>`
lets a near-tie fall into the wrong branch (e.g. a one-ulp difference between
`abs_cor` and `abs_tra` can make `abs_cor > abs_tra` true while `isapprox`
still calls them equal, double-counting the pair into two branches at once).
Exact equality keeps the branch set exhaustive and disjoint for any three
reals, so this needs no extra tolerance.
"""
function siemens_orientation_class(sag, cor, tra)
    abs_sag, abs_cor, abs_tra = abs(sag), abs(cor), abs(tra)
    eq_sag_cor = abs_sag == abs_cor
    eq_sag_tra = abs_sag == abs_tra
    eq_cor_tra = abs_cor == abs_tra

    if (eq_sag_cor && eq_sag_tra) ||
       (eq_sag_cor && (abs_sag < abs_tra)) ||
       (eq_sag_tra && (abs_sag > abs_cor)) ||
       (eq_cor_tra && (abs_cor > abs_sag)) ||
       ((abs_sag > abs_cor) && (abs_sag < abs_tra)) ||
       ((abs_sag < abs_cor) && (abs_cor < abs_tra)) ||
       ((abs_sag < abs_tra) && (abs_tra > abs_cor)) ||
       ((abs_cor < abs_tra) && (abs_tra > abs_sag))
        return :transverse
    elseif (eq_sag_cor && (abs_sag > abs_tra)) ||
           (eq_sag_tra && (abs_sag < abs_cor)) ||
           ((abs_sag < abs_cor) && (abs_cor > abs_tra)) ||
           ((abs_sag > abs_tra) && (abs_sag < abs_cor)) ||
           ((abs_sag < abs_tra) && (abs_tra < abs_cor))
        return :coronal
    elseif (eq_cor_tra && (abs_cor < abs_sag)) ||
           ((abs_sag > abs_cor) && (abs_sag > abs_tra)) ||
           ((abs_cor > abs_tra) && (abs_cor < abs_sag)) ||
           ((abs_cor < abs_tra) && (abs_tra < abs_sag))
        return :sagittal
    else
        error("siemens_orientation_class: no case matched for (sag=$sag, cor=$cor, tra=$tra)")
    end
end

"""
    slice_basis_rotation(slice_normal)

Rotation mapping patient-frame (Cor, Sag, Tra) so that `slice_normal` lands on
`[0, 0, 1]`, matching the scanner's choice of the remaining (row, column) basis.
`Rotations.rotation_between` instead returns the minimal-angle rotation,
which leaves an unwanted twist around `slice_normal` for oblique slices.

Reimplements the scanner's slice-orientation rule (the Siemens function that actually
computes phase/read from the slice normal, via `siemens_orientation_class`),
again following spec2nii's `calc_prs` as the checkable reference, not a
verbatim copy. This has one formula per dominant axis (transverse/coronal/
sagittal); an earlier version of this function only implemented the
transverse formula (it happens to be all that Part1's MATLAB reco,
`compute_dircos.m`, implements too — validated to be exactly the scanner's
transverse branch), which aborted or was wrong for coronal- and
sagittal-dominant normals. Every branch's denominator is guaranteed nonzero
for a unit normal (whichever pair of components a branch divides by, that
branch is never chosen when both are ~0), so unlike the transverse-only
formula this has no degenerate case to guard.

Cross-checked in Julia against spec2nii's `class_ori`/`calc_prs` directly
(not just a port) for transverse-, coronal- and sagittal-dominant normals,
exactly and near sagittal (both signs), each at zero and non-zero in-plane
rotation; see test/patient_affine.jl.
"""
function slice_basis_rotation(slice_normal)
    normal = slice_normal ./ norm(slice_normal)
    cor, sag, tra = normal[1], normal[2], normal[3]
    orientation = siemens_orientation_class(sag, cor, tra)
    row_sct = if orientation === :transverse
        denom = sqrt(cor^2 + tra^2)
        [0.0, tra / denom, -cor / denom]
    elseif orientation === :coronal
        denom = sqrt(sag^2 + cor^2)
        [cor / denom, -sag / denom, 0.0]
    else # :sagittal
        denom = sqrt(sag^2 + cor^2)
        [-cor / denom, sag / denom, 0.0]
    end
    row = [row_sct[2], row_sct[1], row_sct[3]]  # relabel (Sag,Cor,Tra) -> (Cor,Sag,Tra)
    col = cross(normal, row)
    return transpose(hcat(row, col, normal))
end

"""
    slice_aligned_rotation(slice_normal, in_plane_rotation)

Full patient (Cor, Sag, Tra) → slice-aligned rotation: `slice_basis_rotation`
followed by the protocol's in-plane rotation. Shared by fov_shift.jl
(patient → voxel) and `build_patient_affine` (voxel → patient, via the
transpose), so the two cannot silently diverge on the same geometry again.
"""
slice_aligned_rotation(slice_normal, in_plane_rotation) =
    RotZ(-in_plane_rotation) * slice_basis_rotation(slice_normal)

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
    # Same rotation as fov_shift.jl, but applied in the inverse direction since
    # we map voxel→patient (fov_shift maps patient→voxel).
    R = slice_aligned_rotation(scan_info[:slice_normal], scan_info[:in_plane_rotation])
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

