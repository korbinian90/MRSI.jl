@testitem "calculate_frequency leaves a spectrum that covers the lipids alone" begin
    info = Dict(:n_fid => 840, :n_points_on_circle => 64, :n_TI => 2, :dwelltime => 360000.0,
                :larmor_frequency => 297.2e6, :gyromagnetic_ratio => MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI)
    plain = MRSI.calculate_frequency(info, 2; unalias_lipids=false)
    @test MRSI.calculate_frequency(info, 2) == plain
    @test isnothing(MRSI.chemical_shift_axis(info, 1680))
end

@testitem "calculate_frequency rolls lipids aliased above water at their true frequency" begin
    info = Dict(:n_fid => 840, :n_points_on_circle => 64, :n_TI => 2, :dwelltime => 360000.0,
                :larmor_frequency => 445.8e6, :gyromagnetic_ratio => MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI)
    vecsize = 1680
    plain = MRSI.calculate_frequency(info, 2; unalias_lipids=false)
    @test_logs (:info, r"Lipids alias above water") MRSI.calculate_frequency(info, 2)
    freq = MRSI.calculate_frequency(info, 2)
    ppm = MRSI.chemical_shift_axis(info, vecsize)
    # 2778 Hz at 445.8 MHz spans 6.23 ppm around 4.65, so the lower edge is 1.53 ppm
    @test minimum(ppm) ≈ 4.65 - 1389 / 445.8 atol = 0.01
    # 1.3 ppm folds to 7.53 ppm; the boundary is halfway to water
    boundary = ((maximum(ppm) - (minimum(ppm) - 1.3)) + 4.65) / 2
    first_bin = argmin(abs.(ppm .- boundary))
    bandwidth = info[:n_TI] / info[:n_points_on_circle]
    @test freq[1:first_bin-1] == plain[1:first_bin-1]
    @test freq[first_bin:end] ≈ plain[first_bin:end] .- bandwidth
    @test 6.0 < boundary < 6.2
end

@testitem "a non-proton or short spectrum is not unrolled" begin
    proton = Dict(:n_fid => 840, :n_points_on_circle => 64, :n_TI => 2, :dwelltime => 360000.0,
                  :larmor_frequency => 445.8e6, :gyromagnetic_ratio => MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI)
    deuterium = merge(proton, Dict(:gyromagnetic_ratio => 6.536))
    @test isnothing(MRSI.chemical_shift_axis(deuterium, 1680))
    musical = merge(proton, Dict(:n_fid => 32))
    @test isnothing(MRSI.chemical_shift_axis(musical, 64))
end

@testitem "the Larmor frequency override reaches the reconstruction" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    native = reconstruct(file)
    scan_info = MRSITwix.read_scan_info(file)
    header_larmor = scan_info[:larmor_frequency]
    @test_logs (:warn, r"Larmor frequency overridden") match_mode = :any reconstruct(file; larmor_frequency=header_larmor)
    @test reconstruct(file; larmor_frequency=header_larmor) == native
end

@testitem "provenance records the override and whether lipids aliased" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    header_larmor = MRSITwix.read_scan_info(file)[:larmor_frequency]

    path = tempname() * ".json"
    reconstruct_like_ICE(file; provenance=path)
    native = read(path, String)
    rm(path)
    @test !occursin("rolled at their true frequency", native)
    @test occursin("Lipid un-aliasing", native)
    @test !occursin("larmor_frequency=", native)

    hacked = header_larmor * 10.5 / 7
    path = tempname() * ".json"
    reconstruct_like_ICE(file; larmor_frequency=hacked, provenance=path)
    overridden = read(path, String)
    rm(path)
    @test occursin("rolled at their true frequency", overridden)
    @test !occursin("Lipid un-aliasing", overridden)
    @test occursin("larmor_frequency=$(repr(hacked))", overridden)
end

@testitem "lipids_alias mirrors the correction's condition" begin
    info(dwelltime, larmor) = Dict(:n_fid => 840, :dwelltime => dwelltime, :larmor_frequency => larmor,
                                   :gyromagnetic_ratio => MRSI.GYRO_MAGNETIC_RATIO_OVER_TWO_PI)
    @test !MRSI.lipids_alias(info(360000.0, 297.2e6), 2)   # 7 T at 2778 Hz reaches below 0 ppm
    @test MRSI.lipids_alias(info(360000.0, 445.8e6), 2)    # 10.5 T at 2778 Hz folds the lipids
    @test !MRSI.lipids_alias(info(500000.0, 445.8e6), 2)   # lower edge above 1.95 ppm: unsupported
    @test !MRSI.lipids_alias(info(360000.0, 445.8e6), 0.05) # too short a spectrum
end
