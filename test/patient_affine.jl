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
    # Pure sagittal: the Sag-axis cross degenerates, exercising the fallback branch.
    # Not validated against a reference affine (no such DAT on hand), only checked
    # for staying a valid rotation.
    R = MRSI.slice_basis_rotation([0.0, 1.0, 0.0])
    @test R * [0.0, 1.0, 0.0] ≈ [0.0, 0.0, 1.0] atol=1e-8
    @test R * transpose(R) ≈ I(3) atol=1e-8
end
