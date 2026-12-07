using TestItemRunner

@testsnippet MRDStream begin
    using MRSITwix
    using MRSI
    file = "$(@__DIR__)/data/test.dat"
    # the measurement information without its source: the file name and the sample handles
    function contents(info)
        general = Dict(k => v for (k, v) in info[:mrsi].general if k !== :filename)
        without_data(h) = MRSI.Readout(; (f => getfield(h, f) for f in fieldnames(MRSI.Readout) if f !== :data)...)
        scans = Dict(type => Dict(k => k === :headers ? without_data.(v) : v for (k, v) in scan.individual)
                     for (type, scan) in info.scanInfos)
        return general, scans
    end
    samples(info, type) = MRSI.open_source(io -> [copy(MRSI.read_samples(io, h)) for h in info[type][:headers]], info[:filename])
end

@testitem "MRD stream: the acquisition header layout of the MRD format" begin
    using MRSI
    @test MRSI.ACQUISITION_HEADER_BYTES == 340
    io = IOBuffer()
    MRSI.write_acquisition_header(io, (; number_of_samples=0x0102, active_channels=0x0304, set=0x0506, segment=0x0708,
                                        user_int=Int32.(1:8), user_float=Float32.(1:8)))
    bytes = take!(io)
    @test length(bytes) == 340
    u16(offset) = reinterpret(UInt16, bytes[offset+1:offset+2])[1]
    @test (u16(34), u16(38), u16(256), u16(258)) == (0x0102, 0x0304, 0x0506, 0x0708)
    @test reinterpret(Int32, bytes[277:308]) == 1:8
    @test reinterpret(Float32, bytes[309:340]) == 1:8
    h = MRSI.read_acquisition_header(IOBuffer(bytes))
    @test (h.number_of_samples, h.active_channels, h.set, h.segment, h.user_int[8]) == (0x0102, 0x0304, 0x0506, 0x0708, 8)
    # an integer the field type would round
    @test_throws r"user_float cannot hold 16777217" MRSI.write_acquisition_header(IOBuffer(), (; user_float=(16_777_217, 0, 0, 0, 0, 0, 0, 0)))
end

@testitem "MRD stream: a raw file reconstructs identically from its MRD stream" setup = [MRDStream] begin
    using MRSITwix
    raw = MRSITwix.read_scan_info(file)
    mrd = MRSITwix.convert_to_mrd(file, joinpath(mktempdir(), "test.mrd"))
    stream = MRSI.read_mrd(mrd)
    @test contents(stream) == contents(raw)
    @test all(h -> h.data isa MRSI.StreamData, stream[:mrsi][:headers])
    for type in keys(raw.scanInfos)
        @test samples(stream, type) == samples(raw, type)
    end
    @test reconstruct_online(stream) == reconstruct_online(raw)
    @test reconstruct(stream) == reconstruct(raw)
    # from an IO the samples are read into memory
    memory = open(MRSI.read_mrd, mrd)
    @test isnothing(memory[:filename]) && contents(memory) == contents(MRSITwix.read_scan_info(file))
    @test memory[:mrsi][:headers][1].data == samples(raw, :mrsi)[1]
end

@testitem "MRD stream: the provenance replays a stream file, a stream in memory has none" setup = [MRDStream] begin
    mrd = MRSITwix.convert_to_mrd(file, joinpath(mktempdir(), "test.mrd"))
    function record(info)
        path = tempname()
        return reconstruct_online(info; provenance=path), read(path, String)
    end
    result, json = record(MRSI.read_mrd(mrd))
    @test occursin("\"Filename\": \"test.mrd\"", json)
    julia = unescape_string(match(r"\"Julia\": \"(using .*)\"", json).captures[1])
    @test startswith(julia, "using MRSI; reconstruct_online(read_mrd(raw\"")
    @test Core.eval(Module(), Meta.parse(julia))[:mrsi] == result[:mrsi]
    _, json = record(open(MRSI.read_mrd, mrd))
    @test occursin("\"Input\": null", json) && occursin("\"Julia\": null", json)
end

@testitem "MRD stream: the header parameters, optional and required" setup = [MRDStream] begin
    using MRSITwix
    parameters, _ = MRSITwix.read_measurement(file)
    parameters[:protocol_n_circles] = nothing
    parameters[:sequence_file_name] = "a <name> & 'quotes'"
    parameters[:corrections] = Dict(:mrsi => ["one: with a colon", "two"], :prescan => ["three"])
    xml = MRSI.header_xml(parameters)
    @test !occursin("mrsi_circles", xml)
    read_back = MRSI.header_parameters(xml)
    for p in MRSI.SCHEMA_PARAMETERS
        p.key === :schema_version && continue
        @test read_back[p.key] == parameters[p.key]
        @test typeof(read_back[p.key]) == typeof(parameters[p.key])
    end
    @test_throws r"required parameter mrsi_grid" MRSI.header_parameters(replace(xml, "mrsi_grid" => "other"))
    @test_throws r"schema version 2" MRSI.header_parameters(replace(xml, r"(mrsi_schema_version</name><value>)1" => s"\g<1>2"))
    # other spellings of the same header: an empty value element, character references, a namespace prefix
    empty_name = replace(xml, r"(mrsi_sequence_name</name>)<value>.*?</value>"s => s"\1<value/>")
    @test MRSI.header_parameters(empty_name)[:sequence_file_name] == ""
    grid = parameters[:n_frequency]
    references = replace(xml, "mrsi_grid</name><value>$grid<" => "mrsi_grid</name><value>$(join("&#$(Int(c));" for c in string(grid)))<",
                         "a &lt;name&gt;" => "&#x61; &lt;name&gt;")
    @test references != xml && MRSI.header_parameters(references) == read_back
    prefixed = replace(xml, r"<(/?)(userParameter\w+|name|value)>" => s"<\1mrd:\2>")
    @test prefixed != xml && MRSI.header_parameters(prefixed) == read_back
    parameters[:n_part] = nothing
    @test_throws r"n_part \(mrsi_partitions\) is required" MRSI.header_xml(parameters)
    # parameters the schema does not know are ignored
    other = replace(xml, "</userParameters>" => "<userParameterDouble><name>mrsi_position_1</name><value>1.5</value></userParameterDouble></userParameters>")
    @test MRSI.header_parameters(other) == read_back
end

@testitem "MRD stream: an oblique slab reconstructs within the float32 rounding of its geometry" setup = [MRDStream] begin
    using MRSITwix
    parameters, readouts = MRSITwix.read_measurement(file)
    parameters[:position], parameters[:slice_normal], parameters[:in_plane_rotation] = [100.1, -3.3, 7.7], [0.3, -0.2, 0.9] / sqrt(0.94), 0.3
    raw = MRSI.measurement_info(parameters, readouts; filename=file)
    mrd = joinpath(mktempdir(), "oblique.mrd")
    open(source -> open(io -> MRSI.write_mrd(io, parameters, readouts, source), mrd, "w"), file)
    stream = MRSI.read_mrd(mrd)
    @test stream[:position] != raw[:position]
    @test stream[:position] ≈ raw[:position] rtol = 1e-7
    a, b = reconstruct_online(stream), reconstruct_online(raw)
    # outputs are arrays or vectors of arrays (one per repetition)
    close(x, y) = x isa AbstractArray{<:Number} ? size(x) == size(y) && (isempty(y) || maximum(abs, x - y) <= 1e-5 * maximum(abs, y)) :
                  x isa AbstractVector ? length(x) == length(y) && all(close.(x, y)) : x == y
    @test keys(a) == keys(b)
    @test all(k -> close(a[k], b[k]), keys(b))
    # a stream without readouts has no geometry; any readout carries it
    parameters_read, _ = MRSI.read_stream(seekstart(MRSI.write_mrd(IOBuffer(), parameters, readouts[1:0])))
    @test !haskey(parameters_read, :position)
    reference_only = filter(r -> r.type !== :mrsi, readouts)
    parameters_read, _ = open(source -> MRSI.read_stream(seekstart(MRSI.write_mrd(IOBuffer(), parameters, reference_only, source))), file)
    @test parameters_read[:position] ≈ parameters[:position] rtol = 1e-7
end

@testitem "MRD stream: the slab geometry, through the acquisition header and back" begin
    using MRSI, LinearAlgebra
    position = [4.0, -10.5, 17.25]
    normals = ([0, 0, 1.0], [1.0, 0, 0], [0, 1.0, 0], [0.055334, 0, 0.998468], normalize([0.3, -0.2, 0.9]),
               normalize([0.7, 0.6, -0.2]), normalize([-0.1, 0.9, 0.4]))
    for normal in normals, rotation in (0.0, 0.3, -1.2, pi / 2, 3.0)
        geometry = MRSI.acquisition_geometry(position, normal, rotation)
        back = MRSI.slab_geometry(map(v -> Float32.(v), geometry)) # stored as float32
        @test back.position == position
        @test back.slice_normal ≈ normal atol = 1e-6
        @test back.in_plane_rotation ≈ rotation atol = 1e-6
        # the volume runs along -read, phase and slice, centred on the position
        affine = MRSI.build_patient_affine(Dict(:position => position, :slice_normal => normal, :in_plane_rotation => rotation);
                                           matrix_size=(4, 4, 3), voxel_size=(1.0, 1.0, 1.0), axis_convention=:lps)
        @test affine[1:3, 1:3] ≈ hcat(-collect(geometry.read_dir), collect(geometry.phase_dir), collect(geometry.slice_dir))
        @test affine[1:3, 1:3] * [1.5, 1.5, 1.0] + affine[1:3, 4] ≈ collect(geometry.position)
    end
    # a scanner's acquisition header of a tilted slab, and the slab of its protocol
    scanner = (position=(1.7942574f0, -8.523744f0, 6.318725f0), read_dir=(-1.0f0, -7.290768f-11, -2.6331688f-9),
               phase_dir=(7.290779f-11, 0.9984679f0, -0.055333994f0), slice_dir=(-2.6331688f-9, 0.055333994f0, 0.9984679f0))
    slab = MRSI.slab_geometry(scanner)
    @test slab.position ≈ [-8.52374339264, 1.79425745455, 6.31872524317] atol = 1e-5
    @test slab.slice_normal ≈ [0.055334, 0.0, 0.998468] atol = 1e-6
    @test slab.in_plane_rotation ≈ 0 atol = 1e-6
    @test_throws r"no slab geometry" MRSI.slab_geometry((; scanner..., slice_dir=(0f0, 0f0, 0f0)))
    @test_throws r"no slab orientation" MRSI.slab_geometry((; scanner..., read_dir=.-scanner.read_dir))
end

@testitem "MRD stream: other messages are skipped, the end of the measurement is the flag" setup = [MRDStream] begin
    using MRSITwix
    parameters, readouts = MRSITwix.read_measurement(file)
    readouts = readouts[1:3]
    source = open(file)
    io = IOBuffer()
    MRSI.write_text(io, MRSI.MRD_CONFIG_TEXT, "config")
    write(io, MRSI.MRD_CONFIG_FILE, zeros(UInt8, 1024))
    MRSI.write_mrd(io, parameters, readouts[1:1], source)
    stream = take!(io)[1:(end - 2)] # without the close message
    image = zeros(UInt8, 198)
    image[3], image[17], image[19], image[21], image[35] = 7, 2, 3, 1, 2 # complex float, 2 x 3 x 1, 2 channels
    waveform = zeros(UInt8, 40)
    waveform[29], waveform[31] = 5, 2 # 5 samples, 2 channels
    append!(stream, reinterpret(UInt8, [MRSI.MRD_IMAGE]), image, reinterpret(UInt8, [UInt64(3)]), b"abc", zeros(UInt8, 2 * 3 * 2 * 8),
            reinterpret(UInt8, [MRSI.MRD_WAVEFORM]), waveform, zeros(UInt8, 4 * 5 * 2))
    io = IOBuffer()
    MRSI.write_text(io, MRSI.MRD_TEXT, "a log line")
    MRSI.write_acquisition(io, readouts[2], copy(MRSI.read_samples(source, readouts[2])))
    append!(stream, take!(io))
    parameters_read, readouts_read = MRSI.read_stream(IOBuffer(stream))
    @test length(readouts_read) == 2 && !parameters_read[:ended_regularly]
    @test [r.order for r in readouts_read] == [1, 2]
    @test readouts_read[2].data == MRSI.read_samples(source, readouts[2])
    # flagged last: ended regularly
    io = IOBuffer()
    MRSI.write_mrd(io, parameters, readouts, source)
    @test MRSI.read_stream(seekstart(io))[1][:ended_regularly]
    parameters[:ended_regularly] = false
    io = MRSI.write_mrd(IOBuffer(), parameters, readouts, source)
    @test !MRSI.read_stream(seekstart(io))[1][:ended_regularly]
    # a stream cut inside a message
    @test_throws EOFError MRSI.read_stream(IOBuffer(take!(seekstart(io))[1:(end - 100)]))
    cut = joinpath(mktempdir(), "cut.mrd")
    write(cut, take!(MRSI.write_mrd(IOBuffer(), parameters, readouts, source))[1:(end - 100)])
    @test_throws r"ends inside a message" open(io -> MRSI.read_stream(io; lazy=true), cut)
    # cut inside a text message, inside the header
    text_message(id) = (buffer = IOBuffer(); MRSI.write_text(buffer, id, MRSI.header_xml(parameters)); take!(buffer))
    for id in (MRSI.MRD_TEXT, MRSI.MRD_HEADER)
        @test_throws r"ends inside a message" MRSI.read_stream(IOBuffer(text_message(id)[1:(end - 50)]))
    end
    close(source)
end

@testitem "MRD stream: the scan type by the flags" begin
    using MRSI
    @test MRSI.scan_type(UInt64(0)) === :mrsi
    @test MRSI.scan_type(UInt64(1) << 24) === :mrsi # last in measurement
    for (type, bit) in MRSI.SCAN_FLAGS
        @test MRSI.scan_type(MRSI.type_flags(type)) === type
        @test MRSI.scan_type(UInt64(1) << (bit - 1)) === type
    end
    @test isnothing(MRSI.scan_type(UInt64(1) << 22)) # navigation data
    @test isnothing(MRSI.acquisition_readout((; flags=UInt64(1) << 27), 1, nothing)) # real-time feedback

    # the start point is signed 16 bit, whether the stream carries it signed or unsigned
    header = (; flags=UInt64(0), kspace_encode_step_1=0x0000, segment=0x0000, set=0x0000, repetition=0x0000, idx_user=zeros(UInt16, 8),
              number_of_samples=0x0000, active_channels=0x0000, user_float=zeros(Float32, 8))
    for user_int in (Int32[53, 3518, 0, -5909, 0, 100, 0, 0], Int32[53, 3518, 0, 59627, 0, 100, 0, 0])
        @test MRSI.acquisition_readout((; header..., user_int), 1, nothing).kstart == (53, 3518, 0, -5909)
    end
end

@testitem "MRD stream: the schema document lists the parameters of the code" begin
    using MRSI
    doc = read(joinpath(pkgdir(MRSI), "docs", "acquisition_schema.md"), String)
    listed = [m[1] for m in eachmatch(r"^\| `(mrsi_\w+)` \|"m, doc)]
    @test listed == [p.name for p in MRSI.SCHEMA_PARAMETERS]
end
