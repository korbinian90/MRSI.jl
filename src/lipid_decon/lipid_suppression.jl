function lipid_suppression!(csi::AbstractArray{T,4}, brain_mask, info; type=:L2, L2_beta=0.1f0, L1_n_loops=5, save=nothing, channel=nothing, args...) where T
    lipid_mask = lipid_mask_from_mrsi_pipeline(csi, brain_mask, info; fat_range_ppm=[1.8, 0.5], save)    
    if !isnothing(save)
        save[1](lipid_mask, "lipid_mask_$channel.nii", save[2])
    end
    lipid_basis = generate_lipid_basis(csi, lipid_mask)
    @show size(lipid_basis)
    scale = 1.1047e+09/norm(csi)
    for slice in axes(csi, 3)
        csi_slice = csi[:,:,slice,:] .* scale
        csi[:, :, slice, :] = lipid_suppression_slice(csi_slice, brain_mask[:, :, slice], lipid_basis, type, L2_beta, L1_n_loops, args...) / scale
    end
    return csi
end

function lipid_suppression!(csi::AbstractArray{T,5}, brain_mask, info; args...) where T
    for channel in axes(csi, 5)
        @show "decontaminating channel $channel"
        csi[:,:,:,:,channel] = lipid_suppression!(selectdim(csi, 5, channel), brain_mask, info; channel, args...)
    end
    return csi
end

function lipid_suppression_slice(csi, brain_mask, lipid_basis, type, L2_beta, L1_n_loops, args...)
    fft_dim = 3 # spectrum
    csi = fftshift(fft(csi, fft_dim), fft_dim)

    if type == :L2
        csi_reg = lipid_decontamination_L2(csi, lipid_basis, brain_mask, L2_beta)
    elseif type == :L1
        csi_reg = lipid_decontamination_L1(csi, lipid_basis, brain_mask, L1_n_loops; args...)
    end    

    csi_reg = ifft(ifftshift(csi_reg, fft_dim), fft_dim)
    return csi_reg
end

function generate_lipid_basis(csi, lipid_mask)
    count = 0
    lipid_basis = zeros(eltype(csi), sum(lipid_mask), last(size(csi)))

    for J in CartesianIndices(lipid_mask)
        if lipid_mask[J]
            count += 1
            lipid_basis[count, :] = csi[J, :]
        end
    end

    return lipid_basis
end
