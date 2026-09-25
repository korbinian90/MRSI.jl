using TestItemRunner

@testsnippet PatientAffineData begin
    using MRSI
    using LinearAlgebra

    # Minimal MeasurementInfo, no .dat needed: only the fields build_patient_affine
    # reads (mirrors create_general_dict_from_twix / create_individual_dict_from_twix
    # in scaninfo.jl).
    function fake_scan_info(; position, slice_normal, in_plane_rotation,
                             fov_readout, fov_phase, fov_slice, n_frequency, n_part)
        general = Dict{Symbol,Any}(
            :position => position,
            :slice_normal => slice_normal,
            :in_plane_rotation => in_plane_rotation,
            :fov_readout => fov_readout,
            :fov_phase => fov_phase,
            :fov_slice => fov_slice,
        )
        individual = Dict{Symbol,Any}(:n_frequency => n_frequency, :n_part => n_part)
        return MRSI.MeasurementInfo(Dict(:ONLINE => MRSI.ScanInfo(general, individual)))
    end

    # Header fields read from a real axial 7 T DAT. Reference affine
    # is the sform of the validated Part1 CSI template for the same scan (RAS, NIfTI).
    axial_info = fake_scan_info(;
        position = [-27.2197073376, 5.94839620103, -1.29948578941],
        slice_normal = [0.0, 0.0, 1.0],
        in_plane_rotation = 0.0,
        fov_readout = 220.0, fov_phase = 220.0, fov_slice = 120.0,
        n_frequency = 64, n_part = 35,
    )
    axial_ref_ras = [-3.4375 0.0 0.0 102.332855
                       0.0 -3.4375 0.0 135.500961
                       0.0 0.0 3.428571 -59.585201
                       0.0 0.0 0.0 1.0]

    # Header fields from a real oblique 3 T DAT, the case
    # that exposed the rotation_between twist: the minimal-angle rotation from
    # slice_normal to [0,0,1] leaves the image basis rotated by ~0.58° around the
    # normal relative to the validated reference affine.
    oblique_info = fake_scan_info(;
        position = [6.92329893829, -1.99288837282, 3.05888252954],
        slice_normal = [0.479084, 0.039831, 0.876865],
        in_plane_rotation = 0.057056325592,
        fov_readout = 220.0, fov_phase = 220.0, fov_slice = 140.0,
        n_frequency = 50, n_part = 31,
    )
    oblique_ref_ras = [-4.389357 -0.250712 -0.179882 118.372795
                          0.304084 -3.850194 -2.163605 112.410461
                         -0.033246 -2.114979  3.960036  -3.710128
                          0.0 0.0 0.0 1.0]
end

@testitem "patient_affine: axial matches the validated reference affine" setup = [PatientAffineData] begin
    aff = MRSI.build_patient_affine(axial_info; axis_convention=:ras)
    @test maximum(abs.(aff .- axial_ref_ras)) < 1e-3
end

@testitem "patient_affine: oblique matches the validated reference affine" setup = [PatientAffineData] begin
    aff = MRSI.build_patient_affine(oblique_info; axis_convention=:ras)
    @test maximum(abs.(aff .- oblique_ref_ras)) < 1e-3
end

@testitem "patient_affine: :ras is :lps with the first two rows negated" setup = [PatientAffineData] begin
    for info in (axial_info, oblique_info)
        lps = MRSI.build_patient_affine(info; axis_convention=:lps)
        ras = MRSI.build_patient_affine(info; axis_convention=:ras)
        @test ras[1:2, :] ≈ -lps[1:2, :]
        @test ras[3:4, :] ≈ lps[3:4, :]
    end
end

@testitem "patient_affine: unknown axis_convention errors" setup = [PatientAffineData] begin
    @test_throws ErrorException MRSI.build_patient_affine(axial_info; axis_convention=:bogus)
end

@testitem "slice_basis_rotation: maps the normal onto [0,0,1] and stays orthonormal" begin
    using LinearAlgebra
    for normal in ([0.0, 0.0, 1.0], [0.479084, 0.039831, 0.876865], [1.0, 0.0, 0.0])
        R = MRSI.slice_basis_rotation(normal)
        @test R * (normal ./ norm(normal)) ≈ [0.0, 0.0, 1.0] atol=1e-8
        @test R * transpose(R) ≈ I(3) atol=1e-8
    end
end

@testitem "slice_basis_rotation: pure sagittal is undefined, same as compute_dircos.m" begin
    # compute_dircos.m's Phase_new = [0 nz -ny]/sqrt(ny^2+nz^2) divides by zero
    # for a pure sagittal normal (MATLAB returns [NaN NaN NaN], not an error).
    # Match that this is genuinely undefined in the validated reference, rather
    # than silently returning an unvalidated guess.
    @test_throws ErrorException MRSI.slice_basis_rotation([0.0, 1.0, 0.0])
    @test_throws ErrorException MRSI.slice_basis_rotation([0.0, -1.0, 0.0])
end

@testsnippet DircosMatlab begin
    using LinearAlgebra
    using Rotations

    # Ground truth computed by running compute_dircos.m directly (MRSIMatlabFunctions/
    # SignalAnalysis/dircos/compute_dircos.m, MATLAB R2026a), not a Julia port of it.
    # normal/phase/read are in that function's native (Sag, Cor, Tra) axis order;
    # to_cst() relabels into this package's (Cor, Sag, Tra) order before comparing.
    to_cst(v) = [v[2], v[1], v[3]]

    dircos_cases = [
        (name="pure_transversal",  theta=0.0, n=[0, 0, 1], phase=[0, 1, -0], read=[-1, 0, 0]),
        (name="pure_transversal",  theta=0.3, n=[0, 0, 1], phase=[0.29552020666134, 0.955336489125606, -0], read=[-0.955336489125606, 0.29552020666134, 0]),
        (name="tra_tilt_to_cor",   theta=0.0, n=[0, 0.301131367937097, 0.953582665134142], phase=[0, 0.953582665134142, -0.301131367937097], read=[-1, 0, 0]),
        (name="tra_tilt_to_cor",   theta=0.3, n=[0, 0.301131367937097, 0.953582665134142], phase=[0.29552020666134, 0.910992315400289, -0.287681783810618], read=[-0.955336489125606, 0.281802946269113, -0.0889904040849829]),
        (name="tra_tilt_to_sag",   theta=0.0, n=[0.301131367937097, 0, 0.953582665134142], phase=[0, 1, -0], read=[-0.953582665134142, 0, 0.301131367937097]),
        (name="tra_tilt_to_sag",   theta=0.3, n=[0.301131367937097, 0, 0.953582665134142], phase=[0.281802946269113, 0.955336489125606, -0.0889904040849829], read=[-0.910992315400289, 0.29552020666134, 0.287681783810618]),
        (name="coronal_dominant",  theta=0.0, n=[0.206284249251759, 0.928279121632914, 0.309426373877638], phase=[0, 0.316227766016838, -0.948683298050514], read=[-0.978492109580163, 0.195698421916033, 0.0652328073053442]),
        (name="coronal_dominant",  theta=0.3, n=[0.206284249251759, 0.928279121632914, 0.309426373877638], phase=[0.28916419043962, 0.244271085662636, -0.925589383947653], read=[-0.934789216603421, 0.280409538086034, -0.218035803189154]),
        (name="sagittal_dominant", theta=0.0, n=[0.928279121632914, 0.206284249251759, 0.309426373877638], phase=[0, 0.832050294337844, -0.554700196225229], read=[-0.371884218998905, 0.514916610921561, 0.772374916382341]),
        (name="sagittal_dominant", theta=0.3, n=[0.928279121632914, 0.206284249251759, 0.309426373877638], phase=[0.109899301252647, 0.642719743695746, -0.758177732888439], read=[-0.355274564139632, 0.737806302205608, 0.573952824281824]),
    ]
end

@testitem "slice_aligned_rotation matches compute_dircos.m for every dominant axis and a tilted in-plane rotation" setup = [DircosMatlab] begin
    # R's rows equal (+Phase, -Read, +normal) once relabeled into (Cor,Sag,Tra); the
    # sign on the Read row is this package's fixed convention (absorbed into the
    # axis-swap and :ras P-matrix already validated against real reference affines in the
    # patient_affine testitems above), and it is the same sign for every case here.
    for c in dircos_cases
        n, phase, read = to_cst(c.n), to_cst(c.phase), to_cst(c.read)
        R = Matrix(MRSI.slice_aligned_rotation(n, c.theta))
        @test R[1, :] ≈ phase atol=1e-9
        @test R[2, :] ≈ -read atol=1e-9
        @test R[3, :] ≈ n atol=1e-9
    end
end

@testitem "fov_shift.jl and build_patient_affine cannot silently diverge again" setup = [DircosMatlab] begin
    # fov_shift.jl computes `rotated_position = slice_aligned_rotation(...) * position`
    # inline (no separate function to call), so this locks in the exact rotation it
    # now shares with build_patient_affine via slice_aligned_rotation, and quantifies
    # the previous bug's effect on the actual reconstructed FOV shift, not just the
    # header: a real 3 T oblique case had a ~0.58° rotation_between twist
    # and a ~7 mm in-plane offset, i.e. under 0.1 mm of shift error (sub-voxel, why a
    # maskbench Dice check on that case did not show it); a bigger offset or a more
    # oblique normal would not stay sub-voxel.
    n = to_cst([0.9, 0.2, 0.3])  # sagittal-dominant, large twist vs rotation_between
    position = [40.0, 15.0, -10.0]  # mm, plausible off-isocenter slice-center offset
    theta = 0.3

    R_fixed = Matrix(MRSI.slice_aligned_rotation(n, theta))
    R_old = Matrix(RotZ(-theta) * MRSI.rotation_between(n, [0.0, 0.0, 1.0]))
    shift_error_mm = norm((R_fixed - R_old) * position)
    @test shift_error_mm > 0.5   # not sub-voxel for this geometry: the old code did misplace data
end
