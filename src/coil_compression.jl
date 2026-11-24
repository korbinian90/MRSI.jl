function calculate_coil_compression_matrix(info)
    kdata = read_circles_flat(info) # [kxt,cha]
    F = svd(kdata)
    return F.V[:, 1:info[:n_compressed_coils]]
end

"""
    channel_mixing_matrix(file; n_compressed_coils=:from_dat, do_noise_decorrelation=:auto, old_headers=:auto)

The channel mixing (coil compression, then noise decorrelation) a reconstruction of
`file` applies. Coil weights only fit data in the channels they were derived in, so a
scan combined with another scan's weights has to be reconstructed with the mixing the
weights were derived with: pass it to both as `channel_mixing_matrix`.
"""
function channel_mixing_matrix(file::AbstractString; n_compressed_coils=:from_dat, do_noise_decorrelation=:auto, old_headers=:auto)
    scan_info = read_scan_info(file; old_headers)
    return coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils, do_noise_decorrelation, old_headers)
end
