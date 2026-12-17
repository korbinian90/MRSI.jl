using TestItemRunner

@testsnippet PlanData begin
    using MRSITwix
    using MRSI
    datfile = "$(@__DIR__)/data/test.dat"
end

@testitem "plan: the z apodization predicate is what the recon branches on" setup = [PlanData] begin
    # a table test, no reconstruction needed: this is the rule that put a filter
    # into the provenance record on 2D data, where it cannot run
    for mode in (true, :online)
        @test MRSI.applies_z_apodization(mode, 13) == true
        @test MRSI.applies_z_apodization(mode, 1) == false      # no slab, no filter
    end
    @test MRSI.applies_z_apodization(false, 13) == false
    @test MRSI.applies_z_apodization(:matlab, 13) == false      # a different stage

    @test MRSI.applies_matlab_z_apodization(:matlab, 13) == true
    @test MRSI.applies_matlab_z_apodization(:matlab, 1) == false
    for mode in (true, false, :online)
        @test MRSI.applies_matlab_z_apodization(mode, 13) == false
    end
end

@testitem "plan: resolves the measurement, not just the options" setup = [PlanData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    plan = reconstruction_plan(:online, info)

    @test plan.pipeline == "reconstruct_online"
    # deprecated: the former defaults of reconstruct_deuterium on the online pipeline
    @test reconstruction_plan(:deuterium, info).pipeline == "reconstruct_online"
    @test_throws ArgumentError reconstruction_plan(:spectroscopy, info)
    @test plan.grid == (info[:mrsi][:n_frequency], info[:mrsi][:n_frequency], info[:mrsi][:n_part])
    @test plan.n_fid == info[:mrsi][:n_fid]
    @test plan.has_reference == haskey(info, :reference)
    @test plan.has_noise == haskey(info, :noise)
    @test plan.has_freqdrift == haskey(info, :freqdrift)
    @test plan.old_headers_applied == info[:mrsi][:old_headers_applied]

    # test.dat is 2D, so no z filter can run whatever the mode asks for
    @test plan.z_apodization == false
    @test reconstruction_plan(:online, info; do_hamming_filter_z=:matlab).matlab_z_apodization == false

    # test.dat carries no drift readout, so no drift correction can be fitted
    @test plan.has_freqdrift == false
    @test isnothing(plan.frequency_drift_correction)
end

@testitem "plan: the deprecated 2H pipeline is the online one with the former 2H defaults" setup = [PlanData] begin
    using MRSITwix
    info = read_scan_info(datfile)
    plan = reconstruction_plan(:deuterium, info)

    @test plan.combine == false && plan.do_freq_cor && plan.online
    @test isnothing(plan.frequency_drift_correction)
    # the caller's options win, as for every nucleus
    @test reconstruction_plan(:deuterium, info; combine=true, lipid_decon=:L2).lipid_decon === :L2
end

@testitem "plan: the 2H route noise-decorrelates as the online reconstruction does" setup = [PlanData] begin
    info = read_scan_info(datfile)
    @test haskey(info, :noise)
    @test reconstruction_plan(:deuterium, info).do_noise_decorrelation == true
    @test reconstruction_plan(:deuterium, info; do_noise_decorrelation=false).do_noise_decorrelation == false
    @test reconstruction_plan(:deuterium, info).n_compressed_coils == info[:n_compressed_coils]

    online_only = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi]))
    @test reconstruction_plan(:deuterium, online_only).do_noise_decorrelation == false
end

@testitem "plan: density weighting overrides the apodization options" setup = [PlanData, ReadoutCopy] begin
    using MRSITwix
    info = read_scan_info(datfile)

    # the bundled dat is equidistant, so the options are honoured
    plain = reconstruction_plan(:deuterium, info; do_hamming_filter=true, do_hamming_filter_z=:online)
    @test plain.density_weighted == false
    @test plain.do_dens_comp == true
    @test plain.do_hamming_filter == true

    # the same measurement with a density-weighted protocol is density weighted, and
    # there the sampling is the apodization, so the compensation and z options must not be honoured
    scan = info[:mrsi]
    heads = [changed(h; kz=(0, 5, 2500)) for h in scan[:headers]]  # kz = 5.25 partitions
    dw_general = copy(scan.general)
    dw_general[:density_selection] = 0         # Hamming
    dw_general[:protocol_n_circles] = 12       # more circles than n_frequency / 2
    dw_scan = MRSI.ScanInfo(dw_general, merge(scan.individual, Dict(:headers => heads)))
    dw_info = MRSI.MeasurementInfo(Dict(:mrsi => dw_scan))
    @test MRSI.is_density_weighted(dw_scan)

    dw = reconstruction_plan(:deuterium, dw_info; do_hamming_filter=true, do_hamming_filter_z=:online)
    @test dw.density_weighted
    @test dw.do_dens_comp == false
    @test dw.effective_area == false
    @test dw.z_apodization == false
    @test dw.matlab_z_apodization == false
    # reconstruct_density_weighted applies an in-plane window asked for, so the plan reports it
    @test dw.do_hamming_filter == true
    @test reconstruction_plan(:deuterium, dw_info; do_hamming_filter_z=:online).do_hamming_filter == false
    # the window is part of the per-circle step that do_dens_comp=false skips
    @test reconstruction_plan(:deuterium, dw_info; do_hamming_filter=true, do_dens_comp=false).do_hamming_filter == false

    # a chosen k-space window does not switch the filters back on
    dw_hann = reconstruction_plan(:deuterium, dw_info; do_hamming_filter_z=:online, kspace_window=:hann)
    @test dw_hann.kspace_window == :hann
    @test dw_hann.do_hamming_filter == false && dw_hann.z_apodization == false
    @test isempty(filter(s -> s.method == "Apodization", first(MRSI.online_steps(dw_hann))))
end

@testitem "plan: refuses combinations that would fail deeper in" setup = [PlanData] begin
    using MRSITwix
    info = read_scan_info(datfile)

    @test_throws ArgumentError reconstruction_plan(:online, info; combine_method=:nonsense)
    @test_throws ArgumentError reconstruction_plan(:online, info; do_hamming_filter_z=:sideways)
    @test_throws ArgumentError reconstruction_plan(:online, info; lipid_decon=:L3)
    @test_throws ArgumentError reconstruction_plan(:online, info; fov_shift_rotation=:bogus)
    @test_throws ArgumentError reconstruction_plan(:online, info; coil_reference=:bogus)
    @test_throws ArgumentError reconstruction_plan(:online, info; coil_reference=:prescan) # test.dat has no prescan
    # which is only needed when it is the source of the weights
    @test reconstruction_plan(:online, info; coil_reference=:prescan, combine=false).coil_reference == :prescan
    @test reconstruction_plan(:online, info; coil_reference=:prescan, coil_weights=ones(ComplexF32, 1, 1, 1, 1, 1)).external_weights

    # and accepts the valid ones
    for m in (:musical, :phase_only)
        @test reconstruction_plan(:online, info; combine_method=m).combine_method == m
    end
    for z in (true, false, :online, :matlab)
        @test reconstruction_plan(:online, info; do_hamming_filter_z=z).do_hamming_filter_z == z
    end
    for r in (:siemens, :matlab_legacy)
        @test reconstruction_plan(:online, info; fov_shift_rotation=r).fov_shift_rotation == r
    end

    # the prescan as coil reference, where the measurement has one
    with_prescan = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi], :prescan => info[:mrsi]))
    @test reconstruction_plan(:online, info).coil_source === :refscan
    @test reconstruction_plan(:online, with_prescan).coil_source === :prescan # on the MRSI grid, no reference scan
    plan = reconstruction_plan(:online, with_prescan; coil_reference=:prescan)
    @test plan.coil_reference == :prescan && plan.has_prescan && !plan.has_reference
    @test isnothing(reconstruction_plan(:online, info; combine=false).coil_source)
    @test reconstruction_plan(:online, info; coil_reference=:refscan).coil_source === :refscan

    # several channels without a coil reference are refused when the plan is made
    online_only = MRSI.MeasurementInfo(Dict(:mrsi => info[:mrsi]))
    @test reconstruction_plan(:online, online_only).coil_source === :single_channel
    two_channels = MRSI.ScanInfo(merge(info[:mrsi].general, Dict(:n_channels => 2, :n_compressed_coils => 2)), info[:mrsi].individual)
    @test_throws r"2 channels have no coil reference" reconstruction_plan(:online, MRSI.MeasurementInfo(Dict(:mrsi => two_channels)))
    @test isnothing(reconstruction_plan(:online, MRSI.MeasurementInfo(Dict(:mrsi => two_channels)); combine=false).coil_source)
end

@testitem "plan: RECON_DEFAULTS still match the real defaults" setup = [PlanData] begin
    using MRSITwix
    # the plan reports these for options the caller never passed, so passing them
    # explicitly has to leave the reconstruction bit-identical
    @test reconstruct(datfile) == reconstruct(datfile; MRSI.RECON_DEFAULTS...)
end
