using TestItemRunner

@testsnippet PatientAffineData begin
    using MRSI
    using LinearAlgebra

    # minimal MeasurementInfo with only the fields build_patient_affine reads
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

    # axial scan; reference is the RAS sform of Part1's CSI NIfTI for the same scan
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

    # oblique scan; reference is the scanner DICOM affine of the same scan (RAS)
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

@testitem "patient_affine: axial matches the reference affine" setup = [PatientAffineData] begin
    aff = MRSI.build_patient_affine(axial_info; axis_convention=:ras)
    @test maximum(abs.(aff .- axial_ref_ras)) < 1e-3
end

@testitem "patient_affine: oblique matches the reference affine" setup = [PatientAffineData] begin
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
    # (Cor,Sag,Tra), including exactly coronal and exactly sagittal normals
    for normal in ([0.0, 0.0, 1.0], [0.479084, 0.039831, 0.876865], [1.0, 0.0, 0.0],
                   [0.0, 1.0, 0.0], [0.0, -1.0, 0.0])
        R = MRSI.slice_basis_rotation(normal)
        @test R * (normal ./ norm(normal)) ≈ [0.0, 0.0, 1.0] atol=1e-8
        @test R * transpose(R) ≈ I(3) atol=1e-8
    end
end

@testsnippet DircosMatlab begin
    using LinearAlgebra
    using Rotations

    # values from MATLAB compute_dircos.m, which has only the transverse formula
    to_cst(v) = [v[2], v[1], v[3]]  # (Sag,Cor,Tra) -> (Cor,Sag,Tra)

    dircos_cases = [
        (name="pure_transversal",  theta=0.0, n=[0, 0, 1], phase=[0, 1, -0], read=[-1, 0, 0]),
        (name="pure_transversal",  theta=0.3, n=[0, 0, 1], phase=[0.29552020666134, 0.955336489125606, -0], read=[-0.955336489125606, 0.29552020666134, 0]),
        (name="tra_tilt_to_cor",   theta=0.0, n=[0, 0.301131367937097, 0.953582665134142], phase=[0, 0.953582665134142, -0.301131367937097], read=[-1, 0, 0]),
        (name="tra_tilt_to_cor",   theta=0.3, n=[0, 0.301131367937097, 0.953582665134142], phase=[0.29552020666134, 0.910992315400289, -0.287681783810618], read=[-0.955336489125606, 0.281802946269113, -0.0889904040849829]),
        (name="tra_tilt_to_sag",   theta=0.0, n=[0.301131367937097, 0, 0.953582665134142], phase=[0, 1, -0], read=[-0.953582665134142, 0, 0.301131367937097]),
        (name="tra_tilt_to_sag",   theta=0.3, n=[0.301131367937097, 0, 0.953582665134142], phase=[0.281802946269113, 0.955336489125606, -0.0889904040849829], read=[-0.910992315400289, 0.29552020666134, 0.287681783810618]),
    ]
end

@testitem "slice_aligned_rotation matches compute_dircos.m" setup = [DircosMatlab] begin
    # rows of R are (phase, -read, normal)
    for c in dircos_cases
        n, phase, read = to_cst(c.n), to_cst(c.phase), to_cst(c.read)
        R = Matrix(MRSI.slice_aligned_rotation(n, c.theta))
        @test R[1, :] ≈ phase atol=1e-9
        @test R[2, :] ≈ -read atol=1e-9
        @test R[3, :] ≈ n atol=1e-9
    end
end

@testitem "slice_aligned_rotation differs from the minimal-angle rotation" setup = [DircosMatlab] begin
    # an oblique off-centre slab lands over 0.5 mm apart under the two rotations
    n = to_cst([0.9, 0.2, 0.3])  # sagittal-dominant
    position = [40.0, 15.0, -10.0]  # mm
    theta = 0.3

    R_siemens = Matrix(MRSI.slice_aligned_rotation(n, theta))
    R_minimal = Matrix(RotZ(-theta) * MRSI.rotation_between(n, [0.0, 0.0, 1.0]))
    shift_error_mm = norm((R_siemens - R_minimal) * position)
    @test shift_error_mm > 0.5
end

@testsnippet Spec2niiCases begin
    using LinearAlgebra
    using Rotations

    to_cst(v) = [v[2], v[1], v[3]]  # (Sag,Cor,Tra) -> (Cor,Sag,Tra)

    # values from spec2nii calc_prs; gp/gr are its phase/read in (Sag,Cor,Tra) order
    slice_cases = [
        (name="pure_transversal", theta=0.0, n=[0.0, 0.0, 1.0], gp=[0.0, 1.0, -0.0], gr=[-1.0, 0.0, 0.0]),
        (name="pure_transversal", theta=0.3, n=[0.0, 0.0, 1.0], gp=[0.29552020666133955, 0.955336489125606, -0.0], gr=[-0.955336489125606, 0.29552020666133955, 0.0]),
        (name="tra_tilt_to_cor", theta=0.0, n=[0.0, 0.301131367937097, 0.953582665134142], gp=[0.0, 0.9535826651341418, -0.30113136793709694], gr=[-1.0000000000000002, 0.0, 0.0]),
        (name="tra_tilt_to_cor", theta=0.3, n=[0.0, 0.301131367937097, 0.953582665134142], gp=[0.2955202066613396, 0.9109923154002895, -0.28768178381061726], gr=[-0.9553364891256063, 0.2818029462691127, -0.0889904040849828]),
        (name="tra_tilt_to_sag", theta=0.0, n=[0.301131367937097, 0.0, 0.953582665134142], gp=[0.0, 1.0, -0.0], gr=[-0.953582665134142, 0.0, 0.301131367937097]),
        (name="tra_tilt_to_sag", theta=0.3, n=[0.301131367937097, 0.0, 0.953582665134142], gp=[0.2818029462691126, 0.955336489125606, -0.08899040408498278], gr=[-0.9109923154002897, 0.29552020666133977, 0.2876817838106173]),
        (name="coronal_dominant", theta=0.0, n=[0.10411584125907071, 0.9891004919611717, 0.10411584125907071], gp=[0.994505452921406, -0.10468478451804275, 0.0], gr=[0.010899344407120561, 0.10354377186764532, -0.9945651771497511]),
        (name="coronal_dominant", theta=0.3, n=[0.10411584125907071, 0.9891004919611717, 0.10411584125907071], gp=[0.9468663712985412, -0.1306084713671587, 0.2939141066894662], gr=[0.30430899839283226, 0.06798267433178919, -0.9501444045448296]),
        (name="sagittal_dominant", theta=0.0, n=[0.9891004919611717, 0.10411584125907071, 0.10411584125907071], gp=[-0.10468478451804275, 0.994505452921406, 0.0], gr=[-0.10354377186764532, -0.010899344407120561, 0.9945651771497511]),
        (name="sagittal_dominant", theta=0.3, n=[0.9891004919611717, 0.10411584125907071, 0.10411584125907071], gp=[-0.0694099176455164, 0.9533083243218721, -0.2939141066894662], gr=[-0.12985561264192877, 0.28348391555349356, 0.9501444045448296]),
        (name="exactly_sagittal_pos", theta=0.0, n=[1.0, 0.0, 0.0], gp=[-0.0, 1.0, 0.0], gr=[0.0, -0.0, 1.0]),
        (name="exactly_sagittal_pos", theta=0.3, n=[1.0, 0.0, 0.0], gp=[-0.0, 0.955336489125606, -0.29552020666133955], gr=[-0.0, 0.29552020666133955, 0.955336489125606]),
        (name="exactly_sagittal_neg", theta=0.0, n=[-1.0, 0.0, 0.0], gp=[-0.0, -1.0, 0.0], gr=[0.0, 0.0, 1.0]),
        (name="exactly_sagittal_neg", theta=0.3, n=[-1.0, 0.0, 0.0], gp=[-0.0, -0.955336489125606, -0.29552020666133955], gr=[0.0, -0.29552020666133955, 0.955336489125606]),
        (name="near_sagittal_pos", theta=0.0, n=[0.9999999999999951, 0.0, 9.99999999999995e-08], gp=[0.0, 1.0, 0.0], gr=[-9.99999999999995e-08, 0.0, 0.9999999999999951]),
        (name="near_sagittal_pos", theta=0.3, n=[0.9999999999999951, 0.0, 9.99999999999995e-08], gp=[2.955202066613381e-08, 0.955336489125606, -0.2955202066613381], gr=[-9.553364891256012e-08, 0.2955202066613396, 0.9553364891256013]),
        (name="near_sagittal_neg", theta=0.0, n=[-0.9999999999999951, 0.0, 9.99999999999995e-08], gp=[-0.0, -1.0, 0.0], gr=[9.99999999999995e-08, 0.0, 0.9999999999999951]),
        (name="near_sagittal_neg", theta=0.3, n=[-0.9999999999999951, 0.0, 9.99999999999995e-08], gp=[-2.955202066613381e-08, -0.955336489125606, -0.2955202066613381], gr=[9.553364891256012e-08, -0.2955202066613396, 0.9553364891256013]),
    ]
end

@testitem "slice_aligned_rotation matches spec2nii calc_prs" setup = [Spec2niiCases] begin
    for c in slice_cases
        n, phase, read = to_cst(c.n), to_cst(c.gp), to_cst(c.gr)
        R = Matrix(MRSI.slice_aligned_rotation(n, c.theta))
        @test R[1, :] ≈ phase atol=1e-9
        @test R[2, :] ≈ -read atol=1e-9
        @test R[3, :] ≈ n atol=1e-9
    end
end

@testitem "siemens_orientation_class matches spec2nii's class_ori" setup = [Spec2niiCases] begin
    expected = Dict(
        "pure_transversal" => :transverse, "tra_tilt_to_cor" => :transverse, "tra_tilt_to_sag" => :transverse,
        "coronal_dominant" => :coronal, "sagittal_dominant" => :sagittal,
        "exactly_sagittal_pos" => :sagittal, "exactly_sagittal_neg" => :sagittal,
        "near_sagittal_pos" => :sagittal, "near_sagittal_neg" => :sagittal,
    )
    for c in slice_cases
        sag, cor, tra = c.n[1], c.n[2], c.n[3]
        @test MRSI.siemens_orientation_class(sag, cor, tra) == expected[c.name]
    end
end

@testitem "siemens_orientation_class: a one-ulp near-tie uses exact ==" begin
    # cor exceeds tra by one ulp, so coronal under exact comparison (spec2nii's isclose says transverse)
    sag, cor, tra = 0.0, 0.7071067811865476, 0.7071067811865475
    @test MRSI.siemens_orientation_class(sag, cor, tra) == :coronal

    n = [cor, sag, tra]  # (Cor,Sag,Tra)
    R = Matrix(MRSI.slice_aligned_rotation(n, 0.0))
    @test R[1, :] ≈ [0.0, 1.0, 0.0] atol=1e-9                        # +gp, relabelled
    @test R[2, :] ≈ [-0.7071067811865475, 0.0, 0.7071067811865476] atol=1e-9  # -gr, relabelled
end

@testitem "siemens_orientation_class: a 1e-8 near-tie is coronal" begin
    # expected rows from the coronal formula written out by hand
    using LinearAlgebra
    n = [0.70710679, 0.0, 0.70710678] ./ norm([0.70710679, 0.0, 0.70710678])  # (Cor,Sag,Tra)
    cor, sag, tra = n[1], n[2], n[3]
    @test MRSI.siemens_orientation_class(sag, cor, tra) == :coronal

    denom = sqrt(sag^2 + cor^2)
    gp = [cor / denom, -sag / denom, 0.0]        # (Sag,Cor,Tra)
    gr = cross([sag, cor, tra], gp)
    expected_row1 = [gp[2], gp[1], gp[3]]        # relabel (Sag,Cor,Tra) -> (Cor,Sag,Tra)
    expected_row2 = -[gr[2], gr[1], gr[3]]

    R = Matrix(MRSI.slice_aligned_rotation(n, 0.0))
    @test R[1, :] ≈ expected_row1 atol=1e-9
    @test R[2, :] ≈ expected_row2 atol=1e-9
    @test R[3, :] ≈ n atol=1e-9
end

@testsnippet FovShiftEndToEnd begin
    using MRSITwix
    using LinearAlgebra
    using Rotations

    # image of a point object: test.dat's circles with flat kdata, at the given geometry
    function point_image(circles, on, n_frequency, position, slice_normal, in_plane_rotation, fov_shift_rotation)
        on[:n_frequency] = n_frequency
        on[:position] = position
        on[:slice_normal] = slice_normal
        on[:in_plane_rotation] = in_plane_rotation
        gradient_delay_us = MRSI.NO_GRADIENT_DELAY_US
        image = zeros(ComplexF32, n_frequency, n_frequency)
        for circle in circles
            kdata = ones(ComplexF32, circle[:n_points_on_circle])
            MRSI.fov_shift!(kdata, circle, gradient_delay_us; fov_shift_rotation)
            image .+= MRSI.fourier_transform(kdata, circle, gradient_delay_us)
        end
        return image
    end

    peak_index(image) = (p = argmax(abs.(image)); [p[1] - 1.0, p[2] - 1.0])  # 0-indexed

    # circles sorted at test.dat's own grid; point_image sets the output grid size
    info0 = MRSITwix.read_scan_info("$(@__DIR__)/data/test.dat")
    on0 = info0[:ONLINE]
    circles0 = MRSI.sort_into_circles(on0, 1)

    slice_normal = [0.9891004919611718, 0.10411584125907072, 0.10411584125907072]  # coronal-dominant (Cor,Sag,Tra)
    in_plane_rotation = 0.3
    position_a = [30.0, -20.0, 5.0]
    offset = [40.0, -30.0, 15.0]  # mm
    position_b = position_a .+ offset
end

@testitem "fov_shift! places an off-centre object where build_patient_affine predicts" setup = [FovShiftEndToEnd] begin
    for n_frequency in (16, 32), axis_convention in (:siemens, :lps, :ras)
        info0[:slice_normal] = slice_normal
        info0[:in_plane_rotation] = in_plane_rotation
        aff = MRSI.build_patient_affine(info0; matrix_size=(n_frequency, n_frequency, 1),
            voxel_size=(220.0 / n_frequency, 220.0 / n_frequency, 1.0), axis_convention)
        to_conv(v) = axis_convention === :siemens ? v :
                     axis_convention === :lps ? [v[2], v[1], v[3]] : [-v[2], -v[1], v[3]]
        expected_delta = (inv(aff[1:3, 1:3]) * to_conv(offset))[1:2]

        image_a = point_image(circles0, on0, n_frequency, position_a, slice_normal, in_plane_rotation, :siemens)
        image_b = point_image(circles0, on0, n_frequency, position_b, slice_normal, in_plane_rotation, :siemens)
        observed_delta = peak_index(image_b) .- peak_index(image_a)

        # tolerance for the argmax rounding
        @test maximum(abs.(observed_delta .- expected_delta)) < 1.0
    end
end

@testitem "fov_shift_rotation=:matlab_legacy misplaces the off-centre object" setup = [FovShiftEndToEnd] begin
    # same geometry as above, so the placement test is not vacuous
    n_frequency = 32
    info0[:slice_normal] = slice_normal
    info0[:in_plane_rotation] = in_plane_rotation
    aff = MRSI.build_patient_affine(info0; matrix_size=(n_frequency, n_frequency, 1),
        voxel_size=(220.0 / n_frequency, 220.0 / n_frequency, 1.0))
    expected_delta = (inv(aff[1:3, 1:3]) * offset)[1:2]

    image_a = point_image(circles0, on0, n_frequency, position_a, slice_normal, in_plane_rotation, :matlab_legacy)
    image_b = point_image(circles0, on0, n_frequency, position_b, slice_normal, in_plane_rotation, :matlab_legacy)
    observed_delta = peak_index(image_b) .- peak_index(image_a)

    @test maximum(abs.(observed_delta .- expected_delta)) > 1.0
end

@testitem "fov_shift_rotation=:matlab_legacy matches Part1's MATLAB FOV shift" setup = [FovShiftEndToEnd] begin
    # PRS = Rot*LPH', values from MATLAB op_ReconstructNonCartMRData.m
    theta = 0.3
    cases = [  # (normal (Cor,Sag,Tra), position (Cor,Sag,Tra) mm, MATLAB PRS)
        ([0.0, 0.0, 1.0], [12.5, -20.0, 8.0],
         [6.0313019808432831, -22.800732365778863, 8.0]),
        ([0.1996608645507858, 0.14974564841308932, 0.968355193071311], [30.0, -20.0, 5.0],
         [21.217155761771448, -28.520494524787477, 7.8366889336183441]),
        ([0.9891004919611718, 0.10411584125907072, 0.10411584125907072], [-18.0, 25.0, -12.0],
         [15.333093441245168, 24.233938586151925, -16.450302918933172]),
        ([0.12016232878986055, 0.9813256851171945, -0.1502029109873257], [-15.0, 40.0, -25.0],
         [-10.228734925089716, 25.445355830511076, 41.205665247523008]),
        ([-0.2996257016633534, 0.09987523388778446, 0.9488147219339523], [22.0, 14.0, -30.0],
         [16.768668891029527, 12.882309119929642, -33.657953820183366]),
        # antiparallel: vrrotvec's half-turn fallback
        ([0.0, 0.0, -1.0], [10.0, -6.0, 4.0],
         [-11.326486131224097, -2.7768168681402408, -3.9999999999999987]),
    ]
    for (n, p, prs) in cases
        @test MRSI.matlab_fov_shift_rotation(n, theta) * p ≈ prs atol = 1e-12
    end

    # MATLAB's phase ramps scale by n_frequency, not n_phase_encoding
    n, p, prs = cases[3]
    on0[:position] = p
    on0[:slice_normal] = n
    on0[:in_plane_rotation] = theta
    on0[:n_frequency] = 128
    on0[:n_phase_encoding] = 64
    circle = circles0[1]
    z = MRSI.construct_circle_coordinates(circle, MRSI.NO_GRADIENT_DELAY_US)
    x, y = real.(z), imag.(z)
    expected = @. exp(1im * x / 0.5 * 128 * pi * -prs[2] / circle[:fov_readout]) *
                  exp(1im * y / 0.5 * 128 * pi * prs[1] / circle[:fov_phase])
    kdata = ones(ComplexF64, circle[:n_points_on_circle])
    MRSI.fov_shift!(kdata, circle, MRSI.NO_GRADIENT_DELAY_US; fov_shift_rotation=:matlab_legacy)
    @test kdata ≈ expected atol = 1e-12
end

@testitem "matlab_fov_shift_rotation: in-plane rotation near pi stays RotZ(-theta)" begin
    using Rotations
    # [cos(pi), sin(pi), 0] is not exactly antiparallel to x, so no half-turn fallback
    n = [0.1996608645507858, 0.14974564841308932, 0.968355193071311]
    p = [30.0, -20.0, 5.0]
    R1 = MRSI.rotation_between(n, [0.0, 0.0, 1.0])
    for theta in (pi, pi - 1e-13, -pi)
        @test MRSI.matlab_fov_shift_rotation(n, theta) * p ≈ RotZ(-theta) * R1 * p atol = 1e-12
    end
end

@testitem "fov_shift! rejects an unknown fov_shift_rotation" setup = [FovShiftEndToEnd] begin
    circle = circles0[1]
    on0[:n_frequency] = 16
    on0[:position] = position_a
    on0[:slice_normal] = slice_normal
    on0[:in_plane_rotation] = in_plane_rotation
    kdata = ones(ComplexF32, circle[:n_points_on_circle])
    @test_throws ErrorException MRSI.fov_shift!(kdata, circle, MRSI.NO_GRADIENT_DELAY_US; fov_shift_rotation=:bogus)
end

@testitem "fov_shift! scales by n_frequency, not n_phase_encoding" setup = [FovShiftEndToEnd] begin
    # only a mismatch between the two shows which one fov_shift! uses
    circle = circles0[1]
    on0[:n_frequency] = 128  # a prescan-sized grid
    on0[:position] = position_a
    on0[:slice_normal] = slice_normal
    on0[:in_plane_rotation] = in_plane_rotation
    gradient_delay_us = MRSI.NO_GRADIENT_DELAY_US

    kspace_coordinates = ComplexF32.(MRSI.construct_circle_coordinates(circle, gradient_delay_us))
    x_coordinates = real.(kspace_coordinates)
    y_coordinates = imag.(kspace_coordinates)
    R = MRSI.slice_aligned_rotation(circle[:slice_normal], circle[:in_plane_rotation])
    rotated_position = R * circle[:position]
    # the shift with `len` as the size of array axis 1
    shift_with(len) = ones(ComplexF32, circle[:n_points_on_circle]) .*
        MRSI.calc_shift.(-x_coordinates, rotated_position[2], len, circle[:fov_readout]) .*
        MRSI.calc_shift.(y_coordinates, rotated_position[1], circle[:n_frequency], circle[:fov_phase])

    on0[:n_phase_encoding] = 64  # differs from n_frequency
    kdata = ones(ComplexF32, circle[:n_points_on_circle])
    MRSI.fov_shift!(kdata, circle, gradient_delay_us)
    @test kdata != shift_with(64)
    @test kdata ≈ shift_with(circle[:n_frequency])

    on0[:n_phase_encoding] = 128  # equals n_frequency
    kdata2 = ones(ComplexF32, circle[:n_points_on_circle])
    MRSI.fov_shift!(kdata2, circle, gradient_delay_us)
    @test kdata2 ≈ shift_with(128)
end
