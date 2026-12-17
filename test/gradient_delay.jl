using TestItemRunner

@testitem "gradient delay: the protocol switch decides, for 1H and 2H alike" begin
    using MRSITwix
    file = "$(@__DIR__)/data/test.dat"
    info = read_scan_info(file)
    @test info[:protocol_do_grad_delay_correction]
    on = MRSI.reconstruct_deuterium(info)[:mrsi][1]
    @test on == MRSI.reconstruct_deuterium(info; gradient_delay_us=MRSI.GRADIENT_DELAY_US)[:mrsi][1]
    @test on == MRSI.reconstruct_deuterium(info; gradient_delay_us=:protocol)[:mrsi][1]
    @test reconstruction_plan(:online, info).gradient_delay == MRSI.GRADIENT_DELAY_US
    @test reconstruction_plan(:deuterium, info).gradient_delay == MRSI.GRADIENT_DELAY_US
    @test_throws ArgumentError MRSI.reconstruct_deuterium(info; gradient_delay=[0, 0, 0])

    info[:protocol_do_grad_delay_correction] = false
    off = MRSI.reconstruct_deuterium(info)[:mrsi][1]
    @test off == MRSI.reconstruct_deuterium(info; gradient_delay_us=[0, 0, 0])[:mrsi][1]
    @test off != on
    @test all(iszero, reconstruction_plan(:online, info).gradient_delay)
    @test all(iszero, reconstruction_plan(:deuterium, info).gradient_delay)
    # an explicit keyword still wins
    @test MRSI.reconstruct_deuterium(info; gradient_delay_us=MRSI.GRADIENT_DELAY_US)[:mrsi][1] == on
end
