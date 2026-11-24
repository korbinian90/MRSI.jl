using TestItemRunner

@testsnippet IncompleteRepetitionData begin
    using MRSI, Logging
    # Grid 8 (4 circles), 3 partition slots: the spherical layout holds 2, 4 and 2 circles.
    # 4 FID points on 2 points per circle with 4-sample ADCs: a circle needs 2 ADCs.
    layout = [2, 4, 2]
    function circle_headers(rep, slot, circle; adcs=2, aves=1, samples=4, TI=1, n_TI=0)
        [MRSI.Readout(; n_samples=samples, circle, repetition=rep, TI, n_TI, average=ave, adc,
                      partition=slot - 2, points_per_revolution=2) # slot 2 is partition 0
         for ave in 1:aves for adc in 1:adcs]
    end
    repetition(rep; skip=(), short=()) = vcat([circle_headers(rep, s, c; adcs=(s, c) in short ? 1 : 2)
                                               for s in 1:3 for c in 1:layout[s] if (s, c) ∉ skip]...)
    function scan_info(headers; gamma=6.536, ended=true, circles=4, averages=1)
        general = Dict{Symbol,Any}(:gyromagnetic_ratio => gamma, :ended_regularly => ended, :oversampling_factor => 1.0, :n_averages => averages,
                                   :protocol_n_circles => circles, :n_frequency => 8, :n_part => 3)
        MRSI.ScanInfo(general, Dict{Symbol,Any}(:headers => headers, :n_fid => 4))
    end
    reps(info) = unique(h[:REP] for h in info[:headers])
    partial = repetition(3; skip=[(2, 3), (2, 4), (3, 1)]) # 5 of the 8 circles
end

@testitem "incomplete repetition: complete repetitions are untouched" setup = [IncompleteRepetitionData] begin
    info = scan_info(vcat(repetition.(1:3)...))
    @test (@test_logs MRSI.apply_incomplete_repetition!(info)) == String[]
    @test length(info[:headers]) == 48 && reps(info) == [1, 2, 3]

    # a circle that no earlier repetition completed does not count against the last one
    info = scan_info(vcat(repetition.(1:3; skip=[(2, 4)])...))
    @test (@test_logs MRSI.apply_incomplete_repetition!(info)) == String[]
    @test reps(info) == [1, 2, 3]
end

@testitem "incomplete repetition: zero-filled after a regular end, dropped after a stop" setup = [IncompleteRepetitionData] begin
    for gamma in (6.536, 42.57747892) # the same for 2H and 1H
        info = scan_info(vcat(repetition(1), repetition(2), partial); gamma)
        text = "mrsi repetition 3 ends with 5 of the 8 circles of the protocol's spherical layout, the missing circles reconstruct as zeros"
        done = @test_logs (:warn, text) MRSI.apply_incomplete_repetition!(info)
        @test reps(info) == [1, 2, 3] && length(info[:headers]) == 42
        @test done == ["repetition 3 zero-filled: 5 of the 8 circles of the protocol's spherical layout were complete"]

        info = scan_info(vcat(repetition(1), repetition(2), partial); gamma, ended=false)
        text = "mrsi repetition 3 is incomplete and dropped: 5 of the 8 circles of the protocol's spherical layout were complete, " *
               "the measurement did not end regularly (stopped, failed or cut)"
        done = @test_logs (:warn, text) MRSI.apply_incomplete_repetition!(info)
        @test reps(info) == [1, 2] && length(info[:headers]) == 32
        @test done == ["repetition 3 dropped: 5 of the 8 circles of the protocol's spherical layout were complete"]
    end

    # strict raises instead of zero-filling; a stop still drops
    info = scan_info(vcat(repetition(1), repetition(2), partial))
    @test_throws r"repetition 3 ends with 5 of the 8 circles" MRSI.apply_incomplete_repetition!(info; strict=true)
    info = scan_info(vcat(repetition(1), repetition(2), partial); ended=false)
    @test_logs (:warn, r"dropped") MRSI.apply_incomplete_repetition!(info; strict=true)
    @test reps(info) == [1, 2]
    # also where the stop cut a circle short; an incomplete circle of an earlier repetition still raises
    cut = repetition(3; skip=[(2, 4), (3, 1), (3, 2)], short=[(2, 3)])
    info = scan_info(vcat(repetition(1), repetition(2), cut); ended=false)
    @test_logs (:warn, r"repetition 3 leaves out 1 incomplete circles") (:warn, r"dropped") MRSI.apply_incomplete_repetition!(info; strict=true)
    @test reps(info) == [1, 2]
    info = scan_info(vcat(repetition(1), repetition(2; short=[(2, 2)]), cut); ended=false)
    @test_throws r"repetition 2 leaves out 1 incomplete circles" MRSI.apply_incomplete_repetition!(info; strict=true)

    # nothing to zero-fill: a last repetition without a complete circle goes, raises when strict
    only_short = repetition(3; short=[(s, c) for s in 1:3 for c in 1:layout[s]])
    info = scan_info(vcat(repetition(1), repetition(2), only_short))
    @test_logs (:warn, r"repetition 3 leaves out 8 incomplete circles") (:warn, r"repetition 3 ends with 0 of the 8 circles.*nothing of it is reconstructed") MRSI.apply_incomplete_repetition!(info)
    @test reps(info) == [1, 2]
    info = scan_info(vcat(repetition(1), repetition(2), only_short))
    @test_throws r"repetition 3 leaves out 8 incomplete circles" MRSI.apply_incomplete_repetition!(info; strict=true)

    # a complete circle outside the nominal layout is something to reconstruct
    outside = circle_headers(3, 1, 3)
    info = scan_info(vcat(repetition(1), repetition(2), outside))
    @test_logs (:warn, r"repetition 3 ends with 0 of the 8 circles.*missing circles reconstruct as zeros") MRSI.apply_incomplete_repetition!(info)
    @test reps(info) == [1, 2, 3]

    # the only repetition cannot be dropped
    info = scan_info(partial; ended=false)
    with_logger(NullLogger()) do
        @test_throws r"no repetition holds the 8 circles" MRSI.apply_incomplete_repetition!(info)
    end
end

@testitem "incomplete repetition: circles whose ADCs are missing stay out of the volume" setup = [IncompleteRepetitionData] begin
    headers = vcat(repetition(1), repetition(2; short=[(2, 2)]), repetition(3))
    info = scan_info(copy(headers))
    done = @test_logs (:warn, r"repetition 2 leaves out 1 incomplete circles, as SEG/circle \(ADCs present/needed\): 0/2 \(1/2 ADCs\)") MRSI.apply_incomplete_repetition!(info)
    @test done == ["repetition 2: 1 incomplete circles left out"]
    @test reps(info) == [1, 2, 3] && length(info[:headers]) == 46
    @test !any(h -> h[:REP] == 2 && h[:SEG] == 0 && h[:circle] == 2, info[:headers])

    info = scan_info(copy(headers))
    @test_throws r"repetition 2 leaves out 1 incomplete circles" MRSI.apply_incomplete_repetition!(info; strict=true)
end

@testitem "incomplete circles of a scan are counted, and nothing is left out" setup = [IncompleteRepetitionData] begin
    @test isnothing(MRSI.incomplete_circles_problem(scan_info(repetition(1))))
    short = scan_info(repetition(1; short=[(2, 2), (3, 1)]))
    @test MRSI.incomplete_circles_problem(short) == "2 of its 8 circles lack ADCs (the first has 1 of the 2 it needs)"
    @test length(short[:headers]) == 14
    # the averages the scan itself holds count, not the protocol's
    @test isnothing(MRSI.incomplete_circles_problem(scan_info(repetition(1); averages=2)))
end

@testitem "incomplete repetition: a circle needs every TI its headers declare" setup = [IncompleteRepetitionData] begin
    # 2 TIs, each 1 ADC of 4 samples carrying half of the 4 FID points
    function interleaved(rep; skip_ti2=())
        vcat([begin
                  hs = [circle_headers(rep, s, c; adcs=1, TI=1, n_TI=2); circle_headers(rep, s, c; adcs=1, TI=2, n_TI=2)]
                  (s, c) in skip_ti2 ? hs[1:1] : hs
              end for s in 1:3 for c in 1:layout[s]]...)
    end
    info = scan_info(vcat(interleaved(1), interleaved(2; skip_ti2=[(2, 1)]), interleaved(3)))
    @test_logs (:warn, r"repetition 2 leaves out 1 incomplete circles, as SEG/circle \(ADCs present/needed\): 0/1 \(0/1 ADCs\)") MRSI.apply_incomplete_repetition!(info)
    @test reps(info) == [1, 2, 3] && length(info[:headers]) == 16 * 3 - 2
end

@testitem "incomplete repetition: the protocol's averages count, whatever the headers show" setup = [IncompleteRepetitionData] begin
    # 2 averages; the stop came after average 1 had covered every circle of repetition 2
    full(rep) = vcat([circle_headers(rep, s, c; aves=2) for s in 1:3 for c in 1:layout[s]]...)
    first_average(rep) = vcat([circle_headers(rep, s, c) for s in 1:3 for c in 1:layout[s]]...)
    info = scan_info(vcat(full(1), first_average(2)); averages=2, ended=false)
    @test_logs (:warn, r"repetition 2 leaves out 8 incomplete circles") (:warn, r"repetition 2 is incomplete and dropped: 0 of the 8 circles") MRSI.apply_incomplete_repetition!(info)
    @test reps(info) == [1]
    # the headers of the earlier repetition show the second average as well
    info = scan_info(vcat(full(1), first_average(2)); ended=false)
    @test_logs (:warn, r"repetition 2 leaves out 8 incomplete circles") (:warn, r"dropped") MRSI.apply_incomplete_repetition!(info)
    # nothing shows it in a file of one repetition and no protocol count: the repetition holds its layout
    info = scan_info(first_average(1); ended=false)
    @test_logs (:warn, r"did not end regularly.*held all 8 circles") MRSI.apply_incomplete_repetition!(info)
    # the protocol's count finds the second average missing from the whole measurement
    info = scan_info(first_average(1); averages=2, ended=false)
    with_logger(NullLogger()) do
        @test_throws r"no circle has all its ADCs" MRSI.apply_incomplete_repetition!(info)
    end
end

@testitem "incomplete repetition: without declared TIs, the other repetitions tell" setup = [IncompleteRepetitionData] begin
    # 2 TIs of 1 ADC each, headers leave n_TI unset; with 8-sample ADCs the single TI left
    # in a circle would satisfy a TI count inferred from that circle alone
    function interleaved(rep; skip_ti2=())
        vcat([begin
                  hs = [circle_headers(rep, s, c; adcs=1, samples=8, TI=1); circle_headers(rep, s, c; adcs=1, samples=8, TI=2)]
                  (s, c) in skip_ti2 ? hs[1:1] : hs
              end for s in 1:3 for c in 1:layout[s]]...)
    end
    info = scan_info(vcat(interleaved(1), interleaved(2; skip_ti2=[(2, 1)])))
    @test_logs (:warn, r"repetition 2 leaves out 1 incomplete circles") (:warn, r"repetition 2 ends with 7 of the 8 circles") MRSI.apply_incomplete_repetition!(info)
    @test reps(info) == [1, 2]
end

@testitem "incomplete repetition: a stop after the full layout keeps the repetition with a warning" setup = [IncompleteRepetitionData] begin
    info = scan_info(vcat(repetition(1), repetition(2)); ended=false)
    @test_logs (:warn, r"did not end regularly \(stopped, failed or cut\), after repetition 2 held all 8 circles") MRSI.apply_incomplete_repetition!(info)
    @test reps(info) == [1, 2]
end

@testitem "incomplete repetition: the protocol's layout" setup = [IncompleteRepetitionData] begin
    @test MRSI.protocol_layout(scan_info(MRSI.Readout[])) == (3, [2, 4, 2])
    @test MRSI.protocol_layout(scan_info(MRSI.Readout[]; circles=nothing)) == (3, [2, 4, 2])
    # density weighted: one partition slot per circle
    @test MRSI.protocol_layout(scan_info(MRSI.Readout[]; circles=5)) == (5, [2, 5, 5, 5, 2])
    # the layouts of the 2H DMI protocols
    @test sum(MRSI.calculate_n_circles_per_part(43, 43)) == 1437
    @test sum(MRSI.calculate_n_circles_per_part(17, 9)[1:17]) == 121
end

@testitem "incomplete repetition: a file that ends without ACQEND, or inside a scan" begin
    using MRSITwix
    using MRSI, Logging
    file = "$(@__DIR__)/data/test.dat"
    headers, ended = MRSITwix.read_scan_headers_with_end(file)
    online = headers[:mrsi]
    @test ended
    @test length(MRSITwix.read_scan_headers(file)[:mrsi]) == length(online)
    @test read_scan_info(file)[:ended_regularly]

    # where each scan starts, up to and including the ACQEND scan
    starts = open(file) do io
        next = MRSITwix.read_scan_positions!(io)[1]
        starts = Int[]
        while true
            seek(io, next)
            head, after = read(io, MRSITwix.ScanHeaderVD)
            push!(starts, next)
            head.mask[1] && return starts
            next = after
        end
    end
    acqend = last(starts)
    set_counter!(bytes, start, value) = bytes[start+9:start+12] .= reinterpret(UInt8, [UInt32(value)])
    cut = joinpath(mktempdir(), "cut.dat")

    # all scans but no ACQEND: the repetition is complete and kept, the measurement did not end regularly
    write(cut, read(file, acqend))
    @test !MRSITwix.read_scan_headers_with_end(cut)[2]
    info = @test_logs (:warn, r"did not end regularly.*after repetition 1 held all 8 circles") match_mode = :any read_scan_info(cut)
    @test !info[:ended_regularly] && length(info[:mrsi][:headers]) == length(online)

    # an ACQEND whose scan counter does not follow on from the last scan (a cut file that kept
    # the original one) is no regular end either
    bytes = read(file)
    set_counter!(bytes, acqend, 80506)
    write(cut, bytes)
    @test !MRSITwix.read_scan_headers_with_end(cut)[2]

    # scans with counter 0 (synchronisation data) do not count: shift the counters after the 5th scan
    bytes = read(file)
    for start in starts[6:end]
        set_counter!(bytes, start, reinterpret(UInt32, bytes[start+9:start+12])[1] - 1)
    end
    set_counter!(bytes, starts[5], 0)
    write(cut, bytes)
    @test MRSITwix.read_scan_headers_with_end(cut)[2]

    # a file cut inside the ACQEND scan, or inside the header of an imaging scan, ends there
    write(cut, read(file, acqend + 176))
    @test !MRSITwix.read_scan_headers_with_end(cut)[2]
    write(cut, read(file, online[10].data_position[1] - 192 + 160))
    cut_headers, cut_ended = MRSITwix.read_scan_headers_with_end(cut)
    @test !cut_ended && length(cut_headers[:mrsi]) == 9

    # cut inside the data of the 10th imaging scan: that scan was never acquired completely
    write(cut, read(file, online[10].data_position[1] + 100))
    cut_headers, cut_ended = MRSITwix.read_scan_headers_with_end(cut)
    @test !cut_ended && length(cut_headers[:mrsi]) == 9

    # the last imaging scan missing, regular ACQEND: the outermost circle is incomplete but keeps its radius
    @test online[end][:circle] == 8
    original = read(file)
    last_start = online[end].data_position[1] - 192
    counter(start) = Int(reinterpret(UInt32, original[start+9:start+12])[1])
    bytes = vcat(original[1:last_start], original[acqend+1:acqend+192])
    set_counter!(bytes, last_start, maximum(counter(start) for start in starts if start < last_start) + 1)
    write(cut, bytes)
    info = @test_logs (:warn, r"leaves out 1 incomplete circles") (:warn, r"repetition 1 ends with 7 of the 8 circles") read_scan_info(cut)
    @test info[:ended_regularly] && length(info[:mrsi][:radii]) == 8
    @test length(info[:mrsi][:headers]) == length(online) - 12
end
