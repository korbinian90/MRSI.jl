# NIfTI-MRS output is written by the extension MRSINIfTIExt once NIfTI is loaded next to MRSI.

"""
    save_nifti_mrs(path, csi, scan_info; provenance=nothing, bids=false)

Write reconstructed FIDs as NIfTI-MRS, with a BIDS sidecar when `bids=true`; needs `using NIfTI`. `csi` is
`(x, y, z, FID)` or `(x, y, z, FID, coil)`, or a vector of such volumes (repetitions); `provenance` is a provenance record.
FIDs are expected as the default reconstruction returns them (`conj_in_beginning=true`), see `docs/src/guide.md`.
"""
save_nifti_mrs(args...; kw...) = error("save_nifti_mrs needs the package NIfTI: add it and run `using NIfTI`")
