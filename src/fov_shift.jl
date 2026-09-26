"""
    fov_shift!(kdata, info, gradient_delay_us; fov_shift_rotation=:siemens)

`fov_shift_rotation` picks the rotation that takes the prescribed position
into the slice frame:
- `:siemens` (default): `slice_aligned_rotation`, Siemens' slice basis plus
  the in-plane rotation, the same geometry `build_patient_affine` describes.
- `:matlab_legacy`: `matlab_fov_shift_rotation`, the rotation of Part1's
  `op_ReconstructNonCartMRData.m`, for parity with `MRSI_Reconstruction.m`.

Both scale by the scan's own `info[:n_frequency]`, as MATLAB does.

Current scanner ICE builds also rotate the
normal onto z by the minimal angle and then in-plane; they are to be changed
to `:siemens`.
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

    # Both axes of this grid are info[:n_frequency] (fourier_transform.jl
    # always produces a square n_frequency x n_frequency slice).
    fov_shift1 = calc_shift.(-x_coordinates, rotated_position[2], info[:n_frequency], info[:fov_readout])
    fov_shift2 = calc_shift.(y_coordinates, rotated_position[1], info[:n_frequency], info[:fov_phase])
    kdata .*= (fov_shift1 .* fov_shift2)
end

calc_shift(coord, position, len, fov) = exp(2pi * im * coord * position * len / fov)

"""
    matlab_fov_shift_rotation(slice_normal, in_plane_rotation)

The FOV-shift rotation of Part1's `op_ReconstructNonCartMRData.m`: the
minimal-angle rotation taking the (Cor, Sag, Tra) `slice_normal` onto z, then
the one taking `[cos θ, sin θ, 0]` onto x, each as
`vrrotvec2mat(vrrotvec(a, b))`. For an oblique normal the first leaves a twist
around the normal that `slice_aligned_rotation` does not have.
"""
matlab_fov_shift_rotation(slice_normal, in_plane_rotation) =
    vrrotvec_matrix([cos(in_plane_rotation), sin(in_plane_rotation), 0.0], [1.0, 0.0, 0.0]) *
    vrrotvec_matrix(slice_normal, [0.0, 0.0, 1.0])

# MATLAB's vrrotvec2mat(vrrotvec(a, b)): the rotation about a x b taking a onto b.
# Collinear vectors (|a x b| <= 1e-12) give the identity, or antiparallel half a
# turn about a x e_k, e_k the axis of a's smallest component.
function vrrotvec_matrix(a, b)
    a, b = normalize(float.(a)), normalize(float.(b))
    axis = cross(a, b)
    s, c = norm(axis), clamp(dot(a, b), -1, 1)
    s > 1e-12 && return RotMatrix(AngleAxis(atan(s, c), axis...))
    c > 0 && return one(RotMatrix{3,Float64})
    e = zeros(3)
    e[argmin(abs.(a))] = 1
    return RotMatrix(AngleAxis(pi, cross(a, e)...))
end
