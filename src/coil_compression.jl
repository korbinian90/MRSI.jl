function calculate_coil_compression_matrix(info)
    kdata = read_circles_flat(info) # [kxt,cha]
    F = svd(kdata)
    return F.V[:, 1:info[:n_compressed_coils]]
end

"""
    channel_mixing_matrix(scan_info::MeasurementInfo; n_compressed_coils=:from_dat, do_noise_decorrelation=:auto)

The channel mixing (coil compression, then noise decorrelation) a reconstruction of
the measurement applies. Coil weights only fit data in the channels they were derived in, so a
scan combined with another scan's weights has to be reconstructed with the mixing the
weights were derived with: pass it to both as `channel_mixing_matrix`.
"""
channel_mixing_matrix(scan_info::MeasurementInfo; n_compressed_coils=:from_dat, do_noise_decorrelation=:auto) =
    coil_compression_and_noise_decorrelation(scan_info, n_compressed_coils, do_noise_decorrelation)
