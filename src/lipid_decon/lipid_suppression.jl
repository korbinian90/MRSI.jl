const L1_OPTIONS = (:maximum_iterations, :maximum_line_iterations, :gradient_tolerance,
                    :alpha, :beta, :t0, :p_norm, :xfm_weight, :L1_smooth)

function lipid_suppression!(csi::AbstractArray{T,4}, brain_mask, info; type=:L2, L2_beta=0.2f0, L1_n_loops=5, channel=nothing, args...) where T
    lipid_mask = lipid_mask_from_mrsi_pipeline(csi, brain_mask, info; fat_range_ppm=[1.65, 0.35])
    if sum(lipid_mask) == 0
        @info "Lipid suppression: no lipid found, leaving the data unchanged" channel
        return csi
    end
    lipid_basis = generate_lipid_basis(csi, lipid_mask)
    for slice in axes(csi, 3)
        csi[:, :, slice, :] = lipid_suppression_slice(csi[:, :, slice, :], brain_mask[:, :, slice], lipid_basis, type, L2_beta, L1_n_loops, args...)
    end
    return csi
end

function lipid_suppression!(csi::AbstractArray{T,5}, brain_mask, info; args...) where T
    scale = 1.1047e+09 / norm(csi)
    for channel in axes(csi, 5)
        @info "Lipid suppression" channel n_channels = size(csi, 5)
        csi_temp = csi[:, :, :, :, channel] .* scale
        csi_temp = lipid_suppression!(csi_temp, brain_mask, info; channel, args...)
        csi[:, :, :, :, channel] = csi_temp ./ scale
    end
    return csi
end

function lipid_suppression_slice(csi, brain_mask, lipid_basis, type, L2_beta, L1_n_loops, args...)
    fft_dim = 3 # spectrum
    csi = fftshift(fft(csi, fft_dim), fft_dim)

    if type == :L2
        csi_reg = lipid_decontamination_L2(csi, lipid_basis, brain_mask, L2_beta)
    elseif type == :L1
        # The reconstruction's own keyword arguments arrive here as pairs; the L1
        # solver takes only its own options.
        l1_args = filter(p -> first(p) in L1_OPTIONS, args)
        csi_reg = lipid_decontamination_L1(csi, lipid_basis, brain_mask, L1_n_loops; l1_args...)
    end

    csi_reg = ifft(ifftshift(csi_reg, fft_dim), fft_dim)
    return csi_reg
end

function generate_lipid_basis(csi, lipid_mask)
    fft_dim = 4
    spec = fftshift(fft(csi, fft_dim), fft_dim)
    count = 0
    lipid_basis = zeros(eltype(spec), sum(lipid_mask), last(size(spec)))

    for J in CartesianIndices(lipid_mask)
        if lipid_mask[J]
            count += 1
            lipid_basis[count, :] = spec[J, :]
        end
    end

    return lipid_basis
end
