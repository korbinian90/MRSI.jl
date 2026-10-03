"""
    fov_shift!(kdata, info, gradient_delay_us; fov_shift_rotation=:siemens)

Phase ramp that shifts the image to `info[:position]`. `fov_shift_rotation` is
`:siemens` (`slice_aligned_rotation`, the geometry of `build_patient_affine`) or
`:matlab_legacy` (`matlab_fov_shift_rotation`, for parity with Part1's MATLAB).
"""
function fov_shift!(kdata::AbstractArray{T}, info::Circle, gradient_delay_us;
                    fov_shift_rotation::Symbol=:siemens) where T
    kspace_coordinates = T.(construct_circle_coordinates(info, gradient_delay_us))

    R = if fov_shift_rotation === :siemens
        slice_aligned_rotation(info[:slice_normal], info[:in_plane_rotation])
    elseif fov_shift_rotation === :matlab_legacy
        matlab_fov_shift_rotation(info[:slice_normal], info[:in_plane_rotation])
    else
        error("Unknown fov_shift_rotation: $fov_shift_rotation. Use :siemens or :matlab_legacy.")
    end

    rotated_position = R * info[:position] # (coronal, sagital, transversal)

    x_coordinates = real.(kspace_coordinates)
    y_coordinates = imag.(kspace_coordinates)

    # The reconstructed grid is square, n_frequency x n_frequency.
    fov_shift1 = calc_shift.(-x_coordinates, rotated_position[2], info[:n_frequency], info[:fov_readout])
    fov_shift2 = calc_shift.(y_coordinates, rotated_position[1], info[:n_frequency], info[:fov_phase])
    kdata .*= (fov_shift1 .* fov_shift2)
end

calc_shift(coord, position, len, fov) = exp(2pi * im * coord * position * len / fov)

"""
    matlab_fov_shift_rotation(slice_normal, in_plane_rotation)

FOV-shift rotation of Part1's `op_ReconstructNonCartMRData.m`: the minimal-angle
rotation taking the (Cor, Sag, Tra) `slice_normal` onto z, then `RotZ(-in_plane_rotation)`.
"""
matlab_fov_shift_rotation(slice_normal, in_plane_rotation) =
    RotZ(-in_plane_rotation) * vrrotvec_matrix(slice_normal, [0.0, 0.0, 1.0])

# MATLAB's vrrotvec2mat(vrrotvec(a, b)). Exactly antiparallel vectors get a half
# turn about a x e_k, e_k the axis of a's smallest component.
function vrrotvec_matrix(a, b)
    a, b = normalize(float.(a)), normalize(float.(b))
    axis = cross(a, b)
    iszero(axis) || return RotMatrix(AngleAxis(atan(norm(axis), dot(a, b)), axis...))
    dot(a, b) > 0 && return one(RotMatrix{3,Float64})
    e = zeros(3)
    e[argmin(abs.(a))] = 1
    return RotMatrix(AngleAxis(pi, cross(a, e)...))
end
