"""
    fov_shift!(kdata, info, gradient_delay_us; fov_shift_rotation=:siemens)

`fov_shift_rotation=:siemens` (default) uses `slice_aligned_rotation`, the
Siemens-correct rotation also used by `build_patient_affine`, and scales
axis 1 by `info[:n_frequency]` (the scan's own grid size).
`:ice_legacy` instead reproduces the current scanner ICE build bit for bit:
the minimal-angle rotation (`Rotations.rotation_between`, same as this
function had before the orientation fix — ICE's own FOV shift has the same
twist bug the scanner's geometry does not, the scanner's ICE FOV shift, not
yet fixed there) *and* the pre-fix `info[:n_phase_encoding]` scale (a
protocol-wide field, not scan-type-specific, that an unpatched ICE build
never corrected either). `:ice_legacy` is for bit-parity checks against an
unpatched ICE build, not for new output.
"""
function fov_shift!(kdata::AbstractArray{T}, info::Circle, gradient_delay_us;
                    fov_shift_rotation::Symbol=:siemens) where T
    kspace_coordinates = T.(construct_circle_coordinates(info, gradient_delay_us))

    R, axis1_len = if fov_shift_rotation === :siemens
        # Both axes of this grid are info[:n_frequency] (fourier_transform.jl
        # always produces a square n_frequency x n_frequency slice).
        (slice_aligned_rotation(info[:slice_normal], info[:in_plane_rotation]), info[:n_frequency])
    elseif fov_shift_rotation === :ice_legacy
        (RotZ(-info[:in_plane_rotation]) * rotation_between(info[:slice_normal], [0.0, 0.0, 1.0]), info[:n_phase_encoding])
    else
        error("Unknown fov_shift_rotation: $fov_shift_rotation. Use :siemens or :ice_legacy.")
    end

    rotated_position = R * info[:position] # (coronal, sagital, transversal)

    x_coordinates = real.(kspace_coordinates)
    y_coordinates = imag.(kspace_coordinates)

    fov_shift1 = calc_shift.(-x_coordinates, rotated_position[2], axis1_len, info[:fov_readout])
    fov_shift2 = calc_shift.(y_coordinates, rotated_position[1], info[:n_frequency], info[:fov_phase])
    kdata .*= (fov_shift1 .* fov_shift2)
end

calc_shift(coord, position, len, fov) = exp(2pi * im * coord * position * len / fov)
