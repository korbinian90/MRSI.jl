function calculate_coil_compression_matrix(info)
    kdata = read_noise(info) # [kxt,cha]
    F = svd(kdata)
    return F.V[:, 1:info[:n_compressed_coils]]
end
