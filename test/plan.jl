using TestItemRunner

@testsnippet PlanData begin
    using MRSI
    datfile = "$(@__DIR__)/data/test.dat"
end

@testitem "plan: the z apodization predicate is what the recon branches on" setup = [PlanData] begin
    # a table test, no reconstruction needed: this is the rule that put a filter
    # into the provenance record on 2D data, where it cannot run
    for mode in (true, :ice)
        @test MRSI.applies_z_apodization(mode, 13) == true
        @test MRSI.applies_z_apodization(mode, 1) == false      # no slab, no filter
    end
    @test MRSI.applies_z_apodization(false, 13) == false
    @test MRSI.applies_z_apodization(:matlab, 13) == false      # a different stage

    @test MRSI.applies_matlab_z_apodization(:matlab, 13) == true
    @test MRSI.applies_matlab_z_apodization(:matlab, 1) == false
    for mode in (true, false, :ice)
        @test MRSI.applies_matlab_z_apodization(mode, 13) == false
    end
end

@testitem "plan: resolves the measurement, not just the options" setup = [PlanData] begin
    info = read_scan_info(datfile)
    plan = reconstruction_plan(:ice, info)

    @test plan.pipeline == "reconstruct_like_ICE"
    @test reconstruction_plan(:deuterium, info).pipeline == "reconstruct_deuterium"
    @test_throws ArgumentError reconstruction_plan(:spectroscopy, info)
    @test plan.grid == (info[:ONLINE][:n_frequency], info[:ONLINE][:n_frequency], info[:ONLINE][:n_part])
    @test plan.n_fid == info[:ONLINE][:n_fid]
    @test plan.has_patrefscan == haskey(info, :PATREFSCAN)
    @test plan.has_noisadjscan == haskey(info, :NOISADJSCAN)
    @test plan.has_phascor == haskey(info, :PHASCOR)
    @test plan.old_headers_applied == info[:ONLINE][:old_headers_applied]

    # test.dat is 2D, so no z filter can run whatever the mode asks for
    @test plan.z_apodization == false
    @test reconstruction_plan(:ice, info; do_hamming_filter_z=:matlab).matlab_z_apodization == false

    # test.dat carries no navigator, so no drift correction can be fitted
    @test plan.has_phascor == false
    @test isnothing(plan.frequency_drift_correction)
end

@testitem "plan: the 2H route is 2H whatever the caller asks" setup = [PlanData] begin
    info = read_scan_info(datfile)
    plan = reconstruction_plan(:deuterium, info; combine=true, lipid_decon=:L2)

    @test plan.combine == false
    @test isnothing(plan.lipid_decon)
    @test isnothing(plan.frequency_drift_correction)
    @test plan.ice == true                      # the 2H default, unlike the 1H path
end

@testitem "plan: the 2H route noise-decorrelates as ICE does" setup = [PlanData] begin
    info = read_scan_info(datfile)
    @test haskey(info, :NOISADJSCAN)
    @test reconstruction_plan(:deuterium, info).do_noise_decorrelation == true
    @test reconstruction_plan(:deuterium, info; do_noise_decorrelation=false).do_noise_decorrelation == false
    @test reconstruction_plan(:deuterium, info).n_compressed_coils == info[:n_compressed_coils]

    online_only = MRSI.MeasurementInfo(Dict(:ONLINE => info[:ONLINE]))
    @test reconstruction_plan(:deuterium, online_only).do_noise_decorrelation == false
end

@testitem "plan: density weighting overrides the apodization options" setup = [PlanData] begin
    info = read_scan_info(datfile)

    # the bundled dat is equidistant, so the options are honoured
    plain = reconstruction_plan(:deuterium, info; do_hamming_filter=true, do_hamming_filter_z=:ice)
    @test plain.density_weighted == false
    @test plain.do_dens_comp == true
    @test plain.do_hamming_filter == true

    # the same measurement with a density-weighted protocol is density weighted, and
    # there the sampling is the apodization, so the compensation and z options must not be honoured
    scan = info[:ONLINE]
    heads = deepcopy(scan[:headers])
    for h in heads
        h.ice_param[10:12] .= Int16[0, 5, 2500]  # kz = 5.25 partitions
    end
    dw_general = copy(scan.general)
    dw_general[:density_selection] = 0         # Hamming
    dw_general[:wipMemBlock_alFree_1] = 12     # more circles than n_frequency / 2
    dw_scan = MRSI.ScanInfo(dw_general, merge(scan.individual, Dict(:headers => heads)))
    dw_info = MRSI.MeasurementInfo(Dict(:ONLINE => dw_scan))
    @test MRSI.is_density_weighted(dw_scan)

    dw = reconstruction_plan(:deuterium, dw_info; do_hamming_filter=true, do_hamming_filter_z=:ice)
    @test dw.density_weighted
    @test dw.do_dens_comp == false
    @test dw.effective_area == false
    @test dw.z_apodization == false
    @test dw.matlab_z_apodization == false
    # reconstruct_density_weighted applies an in-plane window asked for, so the plan reports it
    @test dw.do_hamming_filter == true
    @test reconstruction_plan(:deuterium, dw_info; do_hamming_filter_z=:ice).do_hamming_filter == false
    # the window is part of the per-circle step that do_dens_comp=false skips
    @test reconstruction_plan(:deuterium, dw_info; do_hamming_filter=true, do_dens_comp=false).do_hamming_filter == false

    # a chosen k-space window does not switch the filters back on
    dw_hann = reconstruction_plan(:deuterium, dw_info; do_hamming_filter_z=:ice, kspace_window=:hann)
    @test dw_hann.kspace_window == :hann
    @test dw_hann.do_hamming_filter == false && dw_hann.z_apodization == false
    @test isempty(filter(s -> s.method == "Apodization", first(MRSI.deuterium_steps(dw_hann))))
end

@testitem "plan: refuses combinations that would fail deeper in" setup = [PlanData] begin
    info = read_scan_info(datfile)

    @test_throws ArgumentError reconstruction_plan(:ice, info; combine_method=:nonsense)
    @test_throws ArgumentError reconstruction_plan(:ice, info; do_hamming_filter_z=:sideways)
    @test_throws ArgumentError reconstruction_plan(:ice, info; lipid_decon=:L3)
    @test_throws ArgumentError reconstruction_plan(:ice, info; fov_shift_rotation=:bogus)
    @test_throws ArgumentError reconstruction_plan(:ice, info; coil_reference=:bogus)
    @test_throws ArgumentError reconstruction_plan(:ice, info; coil_reference=:prescan) # test.dat has no prescan
    # which is only needed when it is the source of the weights
    @test reconstruction_plan(:ice, info; coil_reference=:prescan, combine=false).coil_reference == :prescan
    @test reconstruction_plan(:ice, info; coil_reference=:prescan, coil_weights=ones(ComplexF32, 1, 1, 1, 1, 1)).external_weights

    # and accepts the valid ones
    for m in (:musical, :phase_only)
        @test reconstruction_plan(:ice, info; combine_method=m).combine_method == m
    end
    for z in (true, false, :ice, :matlab)
        @test reconstruction_plan(:ice, info; do_hamming_filter_z=z).do_hamming_filter_z == z
    end
    for r in (:siemens, :matlab_legacy)
        @test reconstruction_plan(:ice, info; fov_shift_rotation=r).fov_shift_rotation == r
    end

    # the prescan as coil reference, where the measurement has one
    with_prescan = MRSI.MeasurementInfo(Dict(:ONLINE => info[:ONLINE], :PATREFANDIMASCAN => info[:ONLINE]))
    @test reconstruction_plan(:ice, info).coil_source === :refscan
    @test reconstruction_plan(:ice, with_prescan).coil_source === :prescan # on the MRSI grid, no PATREFSCAN
    plan = reconstruction_plan(:ice, with_prescan; coil_reference=:prescan)
    @test plan.coil_reference == :prescan && plan.has_prescan && !plan.has_patrefscan
    @test isnothing(reconstruction_plan(:ice, info; combine=false).coil_source)
    @test reconstruction_plan(:ice, info; coil_reference=:refscan).coil_source === :refscan

    # several channels without a coil reference are refused when the plan is made
    online_only = MRSI.MeasurementInfo(Dict(:ONLINE => info[:ONLINE]))
    @test reconstruction_plan(:ice, online_only).coil_source === :single_channel
    two_channels = MRSI.ScanInfo(merge(info[:ONLINE].general, Dict(:n_channels => 2, :n_compressed_coils => 2)), info[:ONLINE].individual)
    @test_throws r"2 channels have no coil reference" reconstruction_plan(:ice, MRSI.MeasurementInfo(Dict(:ONLINE => two_channels)))
    @test isnothing(reconstruction_plan(:ice, MRSI.MeasurementInfo(Dict(:ONLINE => two_channels)); combine=false).coil_source)
end

@testitem "plan: RECON_DEFAULTS still match the real defaults" setup = [PlanData] begin
    # the plan reports these for options the caller never passed, so passing them
    # explicitly has to leave the reconstruction bit-identical
    @test reconstruct(datfile) == reconstruct(datfile; MRSI.RECON_DEFAULTS...)
end
