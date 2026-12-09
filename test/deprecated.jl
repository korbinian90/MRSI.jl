using TestItemRunner

@testitem "deprecated names still work" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    current = MRSI.reconstruct_online(MRSITwix.read_scan_info(file))

    # reconstruct_like_ICE returns the former keys
    old = @test_deprecated MRSI.reconstruct_like_ICE(MRSITwix.read_scan_info(file))
    @test sort(collect(keys(old))) == [:ONLINE, :PATREFSCAN, :PATREFSCAN_UNCOMBINED]
    @test old[:ONLINE] == current[:mrsi]
    @test old[:PATREFSCAN] == current[:reference]
    @test old[:PATREFSCAN_UNCOMBINED] == current[:reference_uncombined]
    @test (@test_deprecated MRSI.reconstruct_like_ICE(file))[:ONLINE] == current[:mrsi]

    # the former scan symbols index a measurement and build one
    info = MRSITwix.read_scan_info(file)
    @test (@test_deprecated info[:ONLINE]) === info[:mrsi]
    @test (@test_deprecated haskey(info, :PATREFSCAN))
    @test !(@test_deprecated haskey(info, :PHASCOR))
    renamed = @test_deprecated MRSI.MeasurementInfo(Dict(:ONLINE => info[:mrsi], :PATREFSCAN => info[:reference]))
    @test sort(collect(keys(renamed.scanInfos))) == [:mrsi, :reference]
    uncombined = @test_deprecated MRSI.reconstruct_uncombined(info; scans=[:ONLINE])
    @test collect(keys(uncombined)) == [:ONLINE]

    # the former keyword and option values
    @test (@test_deprecated MRSI.reconstruct(info; ice=true)) == MRSI.reconstruct(info; online=true)
    @test (@test_deprecated MRSI.reconstruct(info; do_hamming_filter_z=:ice)) == MRSI.reconstruct(info; do_hamming_filter_z=:online)
    @test (@test_deprecated MRSI.reconstruction_gain(info[:mrsi]; ice=true)) == MRSI.reconstruction_gain(info[:mrsi]; online=true)
    circle = first(MRSI.sort_into_circles(info[:mrsi]))
    @test MRSI.reconstruct(circle; online=true) != MRSI.reconstruct(circle)
    @test (@test_deprecated MRSI.reconstruct(circle; ice=true)) == MRSI.reconstruct(circle; online=true)
    @test (@test_deprecated MRSI.reconstruct(circle; do_hamming_filter_z=:ice)) == MRSI.reconstruct(circle; do_hamming_filter_z=:online)
    @test (@test_deprecated MRSI.reconstruct_like_ICE(info; ice=false))[:ONLINE] == MRSI.reconstruct_online(info; online=false)[:mrsi]
    # a former name or value next to other keywords: the rest arrives as keyword pairs
    @test (@test_deprecated MRSI.reconstruct_like_ICE(file; ice=true, do_hamming_filter=true, zero_fill=false))[:ONLINE] ==
          MRSI.reconstruct_online(file; online=true, do_hamming_filter=true, zero_fill=false)[:mrsi]
    @test (@test_deprecated MRSI.reconstruct_online(file; do_hamming_filter_z=:ice, do_hamming_filter=true))[:mrsi] ==
          MRSI.reconstruct_online(file; do_hamming_filter_z=:online, do_hamming_filter=true)[:mrsi]
    online, rest = @test_deprecated MRSI.renamed_options(true, pairs((; ice=false, do_hamming_filter_z=:ice, zero_fill=true)))
    @test !online && Dict(rest) == Dict(:do_hamming_filter_z => :online, :zero_fill => true)
    plan = @test_deprecated MRSI.reconstruction_plan(:ice, info; ice=false)
    @test plan.pipeline == "reconstruct_online" && !plan.online
end
