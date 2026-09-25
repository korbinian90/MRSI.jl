"""
    fov_shift!(kdata, info, gradient_delay_us; fov_shift_rotation=:siemens)

`fov_shift_rotation=:siemens` (default) uses `slice_aligned_rotation`, the
Siemens-correct rotation also used by `build_patient_affine`.
`:ice_legacy` instead reproduces the current scanner ICE build's rotation
(`Rotations.rotation_between` to the minimal-angle rotation, same as this
function had before the orientation fix): ICE's own FOV shift has the same
twist bug the scanner's geometry does not (the scanner's ICE FOV shift, not
yet fixed there), so `:ice_legacy` is for bit-parity checks against an
unpatched ICE build, not for new output.
"""
function fov_shift!(kdata::AbstractArray{T}, info::Circle, gradient_delay_us;
                    fov_shift_rotation::Symbol=:siemens) where T
    kspace_coordinates = T.(construct_circle_coordinates(info, gradient_delay_us))

    R = if fov_shift_rotation === :siemens
        slice_aligned_rotation(info[:slice_normal], info[:in_plane_rotation])
    elseif fov_shift_rotation === :ice_legacy
        RotZ(-info[:in_plane_rotation]) * rotation_between(info[:slice_normal], [0.0, 0.0, 1.0])
    else
        error("Unknown fov_shift_rotation: $fov_shift_rotation. Use :siemens or :ice_legacy.")
    end

    rotated_position = R * info[:position] # (coronal, sagital, transversal)

    x_coordinates = real.(kspace_coordinates)
    y_coordinates = imag.(kspace_coordinates)

    # Both axes of this grid are info[:n_frequency] (fourier_transform.jl always
    # produces a square n_frequency x n_frequency slice). info[:n_phase_encoding]
    # is a *general*, protocol-wide field (scaninfo.jl), not scan-type-specific:
    # it happens to equal n_frequency for ONLINE, but not for a PATREFANDIMASCAN
    # whose own grid size differs (e.g. a 128 x 128 prescan next to a 64 x 64
    # ONLINE), where using it here would shift the prescan with the wrong scale.
    fov_shift1 = calc_shift.(-x_coordinates, rotated_position[2], info[:n_frequency], info[:fov_readout])
    fov_shift2 = calc_shift.(y_coordinates, rotated_position[1], info[:n_frequency], info[:fov_phase])
    kdata .*= (fov_shift1 .* fov_shift2)
end

calc_shift(coord, position, len, fov) = exp(2pi * im * coord * position * len / fov)
