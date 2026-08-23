# Provenance sidecars for reconstructed data.
#
# The record follows the NIfTI-MRS convention for `ProcessingApplied` (Clarke et
# al., Magn Reson Med 2022, doi:10.1002/mrm.29418): an ordered array of steps,
# each `{Time, Program, Version, Method, Details}`, with `Method` taken from the
# keyword list of Near et al. (NMR Biomed 2021, doi:10.1002/nbm.4257) wherever
# one fits. The surrounding blocks carry what is needed to repeat the run: the
# software version and git commit, the input file, the acquisition, and every
# resolved option. `NotApplied` records the corrections deliberately skipped,
# which the standard has no place for but which decide whether two pipelines are
# comparable.
#
# Steps are built from the options the entry point resolved, not observed from
# inside the recon, so a step list is only as truthful as its builder. Keep the
# builders here in step with the signatures in reconstruct.jl; `RECON_DEFAULTS`
# is covered by a test that reconstructs with and without it.

using Dates, SHA, TOML

const PKG_ROOT = normpath(joinpath(@__DIR__, ".."))
const PROVENANCE_SCHEMA_VERSION = "1.0"

# Mirrors the keyword defaults of `reconstruct(c::Circle)`, so the record can
# report the effective value of an option the caller never passed.
const RECON_DEFAULTS = (; ice=false, do_fov_shift=true, do_freq_cor=true, do_dens_comp=true,
    do_hamming_filter=true, do_hamming_filter_z=true, effective_area=true,
    conj_in_beginning=true, frequency_offset_correction_fill_factor=2)

## Minimal JSON writer
##############################
# A `Vector{Pair{String,Any}}` is an object and keeps insertion order, so two
# records of the same run diff cleanly. Everything written is built in this file,
# so the writer only has to cover what the builders produce.

const JSONObject = Vector{Pair{String,Any}}

obj(pairs::Pair...) = JSONObject([string(k) => v for (k, v) in pairs])

function json_escape(s::AbstractString)
    io = IOBuffer()
    write(io, '"')
    for c in s
        if c == '"'
            write(io, "\\\"")
        elseif c == '\\'
            write(io, "\\\\")
        elseif c == '\n'
            write(io, "\\n")
        elseif c == '\r'
            write(io, "\\r")
        elseif c == '\t'
            write(io, "\\t")
        elseif c == '\b'
            write(io, "\\b")
        elseif c == '\f'
            write(io, "\\f")
        elseif c < '\x20'
            write(io, "\\u", lpad(string(UInt32(c); base=16), 4, '0'))
        else
            write(io, c)
        end
    end
    write(io, '"')
    return String(take!(io))
end

to_json(::Nothing, indent=0) = "null"
to_json(::Missing, indent=0) = "null"
to_json(x::Bool, indent=0) = x ? "true" : "false"
to_json(x::Integer, indent=0) = string(x)
to_json(x::AbstractFloat, indent=0) = isfinite(x) ? string(x) : "null"   # JSON has no NaN/Inf
to_json(x::AbstractString, indent=0) = json_escape(x)
to_json(x, indent=0) = json_escape(string(x))   # symbols, tuples, anything else by its printed form

function to_json(v::AbstractVector{<:Pair}, indent=0)
    isempty(v) && return "{}"
    pad, inner = "  "^indent, "  "^(indent + 1)
    body = join(("$inner$(json_escape(string(k))): $(to_json(val, indent + 1))" for (k, val) in v), ",\n")
    return "{\n$body\n$pad}"
end

function to_json(v::AbstractVector, indent=0)
    isempty(v) && return "[]"
    pad, inner = "  "^indent, "  "^(indent + 1)
    body = join(("$inner$(to_json(x, indent + 1))" for x in v), ",\n")
    return "[\n$body\n$pad]"
end

to_json(d::AbstractDict, indent=0) =
    to_json(JSONObject([string(k) => d[k] for k in sort(collect(keys(d)); by=string)]), indent)

## Environment
##############################

iso8601(t::DateTime) = Dates.format(t, dateformat"yyyy-mm-dd\THH:MM:SS.sss")

"""Version string from the package's own Project.toml, or `nothing`."""
function package_version()
    try
        return get(TOML.parsefile(joinpath(PKG_ROOT, "Project.toml")), "version", nothing)
    catch
        return nothing
    end
end

# The git CLI is the reliable answer wherever the repository is checked out; the
# file fallback covers containers that vendor the source without git.
function git_state(root=PKG_ROOT)
    try
        commit = readchomp(`git -C $root rev-parse HEAD`)
        dirty = !isempty(readchomp(`git -C $root status --porcelain`))
        return commit, dirty
    catch
        return git_head_from_files(root), nothing
    end
end

function git_head_from_files(root)
    try
        dotgit = joinpath(root, ".git")
        (isdir(dotgit) || isfile(dotgit)) || return nothing
        # in a worktree, .git is a file pointing at the real gitdir
        gitdir = isfile(dotgit) ? strip(replace(readchomp(dotgit), "gitdir:" => "")) : dotgit
        head = readchomp(joinpath(gitdir, "HEAD"))
        startswith(head, "ref: ") || return head    # detached, already a sha
        ref = strip(head[6:end])
        # a worktree keeps its refs in the common directory, not its own gitdir
        common = joinpath(gitdir, "commondir")
        for dir in (gitdir, isfile(common) ? normpath(joinpath(gitdir, readchomp(common))) : gitdir)
            isfile(joinpath(dir, ref)) && return readchomp(joinpath(dir, ref))
        end
        return ref
    catch
        return nothing
    end
end

"""Versions of the direct dependencies, as resolved in the active manifest."""
function dependency_versions()
    versions = JSONObject()
    try
        names = sort(collect(keys(get(TOML.parsefile(joinpath(PKG_ROOT, "Project.toml")), "deps", Dict()))))
        manifest = joinpath(dirname(something(Base.active_project(), "")), "Manifest.toml")
        isfile(manifest) || return versions
        entries = TOML.parsefile(manifest)
        entries = get(entries, "deps", entries)   # manifest format 2 nests under "deps"
        for name in names
            version = try
                get(first(entries[name]), "version", nothing)   # stdlibs carry no version
            catch
                nothing
            end
            push!(versions, name => version)
        end
    catch
    end
    return versions
end

function software_info()
    commit, dirty = git_state()
    return obj(
        "Name" => "MRSI.jl",
        "Version" => package_version(),
        "GitCommit" => commit,          # of the checkout MRSI.jl is loaded from
        "GitDirty" => dirty,            # null when git was unavailable
        "Julia" => string(VERSION),
        "Platform" => string(Sys.MACHINE),
        "Dependencies" => dependency_versions(),
    )
end

"""
    input_info(path; hash=false)

Identify the input file. `hash=false` records size and modification time only,
which is enough to notice a swapped file; `hash=true` adds a SHA-256 at the cost
of reading the whole DAT, seconds per GB.
"""
function input_info(path; hash=false)
    info = obj("Filename" => basename(path), "Path" => abspath(path))
    try
        st = stat(path)
        push!(info, "SizeBytes" => st.size)
        push!(info, "ModifiedUTC" => iso8601(unix2datetime(st.mtime)))
    catch
    end
    push!(info, "SHA256" => hash ? bytes2hex(open(SHA.sha256, path)) : nothing)
    return info
end

## Citations
##############################
# Verified against Crossref. Keys are referenced by the step builders below.

const CITATIONS = Dict{String,NTuple{2,String}}(
    "crt" => ("Hingerl L, Bogner W, Moser P, Považan M, Hangel G, Heckova E, Gruber S, Trattnig S, Strasser B. Density-weighted concentric circle trajectories for high resolution brain magnetic resonance spectroscopic imaging at 7T. Magn Reson Med. 2018;79(6):2874-2885.",
        "10.1002/mrm.26987"),
    "musical" => ("Strasser B, Chmelik M, Robinson SD, Hangel G, Gruber S, Trattnig S, Bogner W. Coil combination of multichannel MRSI data at 7 T: MUSICAL. NMR Biomed. 2013;26(12):1796-1805.",
        "10.1002/nbm.3019"),
    "tmppca" => ("Olesen JL, Ianus A, Østergaard L, Shemesh N, Jespersen SN. Tensor denoising of multidimensional MRI data. Magn Reson Med. 2023;89(3):1160-1172.",
        "10.1002/mrm.29478"),
    "mppca" => ("Veraart J, Novikov DS, Christiaens D, Ades-Aron B, Sijbers J, Fieremans E. Denoising of diffusion MRI using random matrix theory. NeuroImage. 2016;142:394-406.",
        "10.1016/j.neuroimage.2016.08.016"),
    "shrinkage" => ("Gavish M, Donoho DL. Optimal shrinkage of singular values. IEEE Trans Inf Theory. 2017;63(4):2137-2152.",
        "10.1109/TIT.2017.2653801"),
    "xnuclei" => ("Christensen NV, Vaeggemose M, Bøgh N, Hansen ESS, Olesen JL, Kim Y, Vigneron DB, Gordon JW, Jespersen SN, Laustsen C. A user independent denoising method for x-nuclei MRI and MRS. Magn Reson Med. 2023;90(6):2539-2556.",
        "10.1002/mrm.29817"),
    "lipid" => ("Bilgic B, Gagoski B, Kok T, Adalsteinsson E. Lipid suppression in CSI with spatial priors and highly undersampled peripheral k-space. Magn Reson Med. 2013;69(6):1501-1511.",
        "10.1002/mrm.24399"),
    "niftimrs" => ("Clarke WT, Bell TK, Emir UE, Mikkelsen M, Oeltzschner G, Shamaei A, Soher BJ, Wilson M. NIfTI-MRS: A standard data format for magnetic resonance spectroscopy. Magn Reson Med. 2022;88(6):2358-2370.",
        "10.1002/mrm.29418"),
    "keywords" => ("Near J, Harris AD, Juchem C, Kreis R, Marjańska M, Öz G, Slotboom J, Wilson M, Gasparovic C. Preprocessing, analysis and quantification in single-voxel magnetic resonance spectroscopy: experts' consensus recommendations. NMR Biomed. 2021;34(5):e4257.",
        "10.1002/nbm.4257"),
)

## Processing steps
##############################

struct Step
    method::String              # NIfTI-MRS `Method`, a Near et al. keyword where one fits
    details::String             # what was applied, with the values used
    citations::Vector{String}   # keys into CITATIONS
end
Step(method, details) = Step(method, details, String[])

struct Skipped
    method::String
    reason::String
end

onoff(x) = x ? "on" : "off"

"""
    kspace_steps(o)

The per-circle k-space path both pipelines share, in the order
`reconstruct(c::Circle)` applies it, plus the slice transform.
"""
function kspace_steps(o)
    steps, skipped = Step[], Skipped[]

    push!(steps, Step("Raw data reading",
        "Siemens TWIX (VD/VE). Concentric ring trajectory; circle radii $(o.ice ? "calculated analytically" : "read from the MDH headers") (ice=$(o.ice)). $(o.n_fid) FID points, $(o.n_rep) repetition(s), $(o.n_channels) channel(s). Header layout: $(o.old_headers_applied ? "old, slab-wide circle counter, remapped onto (partition, circle)" : "current, per-partition circle index").",
        ["crt"]))

    if o.do_fov_shift
        push!(steps, Step("FOV shift",
            "Phase ramp to the prescribed FOV offset. " *
            (all(iszero, o.gradient_delay) ? "No gradient delay correction." : "Gradient delay $(o.gradient_delay) us.")))
    else
        push!(skipped, Skipped("FOV shift", "do_fov_shift=false"))
    end

    if o.conj_in_beginning
        push!(steps, Step("Conjugation",
            "k-space data conjugated before gridding, matching the ICE spectral convention."))
    else
        push!(skipped, Skipped("Conjugation", "conj_in_beginning=false"))
    end

    if o.do_freq_cor
        push!(steps, Step("Frequency and phase correction",
            "Frequency offset correction against the protocol reference frequency, fill factor $(o.frequency_offset_correction_fill_factor).",
            ["keywords"]))
    else
        push!(skipped, Skipped("Frequency and phase correction", "do_freq_cor=false"))
    end

    if o.density_weighted
        push!(steps, Step("Density weighting",
            "Density-weighted acquisition: the non-uniform sample density is the intended k-space apodization, so neither effective-area density compensation nor a Hamming filter is applied, in plane or along z.",
            ["crt"]))
    elseif o.do_dens_comp
        push!(steps, Step("Density compensation",
            "Sample-density compensation by the number of points per circle" *
            (o.effective_area ? ", weighted by the effective area per circle" : "") * " (ice=$(o.ice)).",
            ["crt"]))
        # the z filter rides along with the density compensation, but only in k-space
        # mode and only when there is a z to filter; :matlab is a separate stage
        z_in_kspace = (o.do_hamming_filter_z === true || o.do_hamming_filter_z === :ice) && o.grid[3] > 1
        if o.do_hamming_filter || z_in_kspace
            push!(steps, Step("Apodization",
                "Hamming filter in plane $(onoff(o.do_hamming_filter)), along z " *
                (z_in_kspace ? "on, per-partition scalar in k-space" :
                 o.grid[3] > 1 ? "off" : "not applicable, single partition") * ".",
                ["keywords"]))
        end
    else
        push!(skipped, Skipped("Density compensation", "do_dens_comp=false"))
    end

    push!(steps, Step("Fourier transform",
        "In-plane transform from the ring trajectory onto the $(o.grid[1])x$(o.grid[2]) Cartesian grid.",
        ["crt"]))
    push!(steps, Step("Fourier transform",
        o.density_weighted ?
        "Non-uniform DFT along z over the $(o.grid[3]) measured partition coordinates, which do not lie on the uniform grid an FFT assumes." :
        "FFT along z over $(o.grid[3]) partitions."))

    return steps, skipped
end

"""Steps `reconstruct_deuterium` performs, in order."""
function deuterium_steps(o)
    steps, skipped = kspace_steps(o)

    single_channel = o.n_channels == 1 ? "single 2H channel, nothing to combine" :
                     "the 2H path does not coil-combine ($(o.n_channels) channels kept separate)"
    push!(skipped, Skipped("Frequency drift correction",
        o.has_phascor ? "prescan path bypassed on the 2H route" : "no PHASCOR prescan in this measurement"))
    push!(skipped, Skipped("RF coil combination", single_channel))
    push!(skipped, Skipped("Noise decorrelation and coil compression",
        "prescan path bypassed on the 2H route"))

    append!(steps, denoise_steps(o))
    isnothing(o.denoise_options) && push!(skipped, Skipped("Denoising", "denoise=false"))
    append!(steps, zero_fill_steps(o))

    return steps, skipped
end

"""Steps `reconstruct_like_ICE` performs, in order."""
function ice_steps(o)
    steps, skipped = kspace_steps(o)

    # decorrelation needs the NOISADJSCAN, which is optional; report what ran
    decorrelated = o.do_noise_decorrelation && o.has_noisadjscan
    compressed = o.n_compressed_coils < o.n_channels
    if decorrelated || compressed
        push!(steps, Step("Noise decorrelation and coil compression",
            "Noise decorrelation $(onoff(decorrelated))$(decorrelated ? " from the NOISADJSCAN" : ""); $(o.n_channels) channels compressed to $(o.n_compressed_coils)."))
    end
    if !decorrelated
        push!(skipped, Skipped("Noise decorrelation",
            o.do_noise_decorrelation ? "no NOISADJSCAN in the measurement" : "do_noise_decorrelation=false"))
    end
    compressed || push!(skipped, Skipped("Coil compression", "no compression requested"))

    if isnothing(o.frequency_drift_correction)
        push!(skipped, Skipped("Frequency drift correction",
            o.has_phascor ? "frequency_drift_correction=nothing" : "no PHASCOR prescan"))
    else
        push!(steps, Step("Frequency and phase correction",
            "Frequency drift correction, mode $(o.frequency_drift_correction), fitted on the PHASCOR navigator.",
            ["keywords"]))
    end

    if o.do_hamming_filter_z === :matlab && o.grid[3] > 1
        push!(steps, Step("Apodization",
            "Hamming filter along z applied after the transform and before coil combination, matching MRSI_Reconstruction.m.",
            ["keywords"]))
    end

    if isnothing(o.lipid_decon)
        push!(skipped, Skipped("Nuisance peak removal", "lipid_decon=nothing"))
    else
        push!(steps, Step("Nuisance peak removal",
            "Lipid decontamination, $(o.lipid_decon) regularization against a lipid basis from the skull region.",
            ["lipid"]))
    end

    # the weights come from the PATREFSCAN, or from a caller who derived them
    # elsewhere; either way the PATREFSCAN itself is optional
    if o.combine && (o.external_weights || o.has_patrefscan)
        source = o.external_weights ?
                 "weights supplied by the caller, derived from another scan" :
                 "$(o.combine_method === :musical ? "MUSICAL, sensitivity-corrected" : "phase-only (unit-magnitude weights)") from the PATREFSCAN at FID point $(o.ref_point_for_combine)"
        push!(steps, Step("RF coil combination", uppercasefirst(source) * ".", ["musical"]))
    else
        push!(skipped, Skipped("RF coil combination",
            o.combine ? "no PATREFSCAN and no weights supplied" : "combine=false, channels kept separate"))
    end

    if o.do_B0_correction && o.has_patrefscan
        push!(steps, Step("Frequency and phase correction",
            "B0 correction of the FIDs from a field map estimated on the reference scan.", ["keywords"]))
    elseif o.do_B0_correction
        push!(skipped, Skipped("B0 correction", "no PATREFSCAN to estimate the field map from"))
    end

    append!(steps, denoise_steps(o))
    append!(steps, zero_fill_steps(o))

    return steps, skipped
end

function denoise_steps(o)
    isnothing(o.denoise_options) && return Step[]
    d = o.denoise_options
    return [Step("Denoising",
        "Tensor MP-PCA over a $(d.window) voxel sliding window, index groups $(d.indices) giving tensor modes $(d.modes), optimal shrinkage $(onoff(d.opt_shrink)). All $(o.n_rep) repetition(s) denoised together as one (x, y, z, FID, rep) array, as in MRSI_Reconstruction.m.",
        ["tmppca", "mppca", "shrinkage", "xnuclei"])]
end

zero_fill_steps(o) = o.zero_fill ?
                     [Step("Zero-filling", "FID zero-filled from $(o.n_fid) to the protocol vector size $(o.vec_size).", ["keywords"])] :
                     Step[]

## Record
##############################

"""Whether `read_scan_info` remapped the old header layout for this scan."""
old_headers_applied(scan) = haskey(scan, :old_headers_applied) && scan[:old_headers_applied]

"""Nucleus label for a gamma/2pi in MHz/T, from the table the detection uses."""
function nucleus_name(gamma)
    isnothing(gamma) && return nothing
    for (name, g) in NUCLEI
        isapprox(g, gamma; rtol=1e-3) && return name
    end
    return nothing
end

function acquisition_info(scan_info, scan; density_weighted, n_fid)
    maybe(f) = try
        f()
    catch
        nothing
    end
    gamma = maybe(() -> scan_info[:gyromagnetic_ratio])
    larmor = maybe(() -> scan_info[:larmor_frequency])
    dwell = maybe(() -> scan[:dwelltime])
    return obj(
        "Nucleus" => nucleus_name(gamma),
        "GyromagneticRatioMHzPerT" => gamma,
        "LarmorFrequencyHz" => larmor,
        "FieldStrengthT" => (isnothing(larmor) || isnothing(gamma)) ? nothing : round(larmor / 1e6 / gamma; digits=3),
        "DwellTimeNs" => dwell,
        "SpectralWidthHz" => isnothing(dwell) ? nothing : round(1e9 / dwell; digits=3),
        "MatrixSize" => maybe(() -> [scan[:n_frequency], scan[:n_frequency], scan[:n_part]]),
        "FIDPoints" => n_fid,
        "VectorSize" => maybe(() -> scan[:vec_size]),
        "Repetitions" => maybe(() -> scan[:n_rep]),
        "Channels" => maybe(() -> scan[:n_channels]),
        "FieldOfViewMm" => maybe(() -> [scan_info[:fov_readout], scan_info[:fov_phase], scan_info[:fov_slice]]),
        "DensityWeighted" => density_weighted,
    )
end

step_objects(steps, time, version) =
    [obj("Time" => time, "Program" => "MRSI.jl", "Version" => version,
        "Method" => s.method, "Details" => s.details) for s in steps]

function citation_objects(steps)
    used = String[]
    for s in steps, key in s.citations
        key in used || push!(used, key)
    end
    push!(used, "niftimrs")   # the format this record follows
    return [obj("Key" => key, "Citation" => CITATIONS[key][1], "DOI" => CITATIONS[key][2],
        "URL" => "https://doi.org/" * CITATIONS[key][2],
        "UsedBy" => key == "niftimrs" ? ["ProcessingApplied record format"] :
                    unique(s.method for s in steps if key in s.citations))
            for key in used]
end

function output_info(csi_list)
    isempty(csi_list) && return nothing
    first_volume = first(csi_list)
    return obj(
        "Volumes" => length(csi_list),
        "Dimensions" => collect(size(first_volume)),
        "DimensionNames" => ["x", "y", "z", "FID", "coil"][1:ndims(first_volume)],
        "ElementType" => string(eltype(first_volume)),
        "Domain" => "time (FIDs, not spectra)",
    )
end

"""
    record = provenance_record(pipeline, scan_info, scan, steps, skipped; kw...)

Assemble the sidecar. `steps` and `skipped` come from a pipeline's step builder,
so the record describes the run that produced the data rather than the defaults.
"""
function provenance_record(pipeline, scan_info, scan, steps, skipped;
    options=nothing, output=nothing, hash_input=false, density_weighted=false, n_fid=nothing)
    time = iso8601(now())
    version = something(package_version(), "unknown")
    return obj(
        "SchemaVersion" => PROVENANCE_SCHEMA_VERSION,
        "Description" => "Reconstruction provenance for MRSI.jl. ProcessingApplied follows the NIfTI-MRS convention; see Citations.",
        "GeneratedAt" => time,
        "Pipeline" => string(pipeline),
        "Software" => software_info(),
        "Input" => input_info(scan_info[:filename]; hash=hash_input),
        "Acquisition" => acquisition_info(scan_info, scan; density_weighted, n_fid),
        "Output" => output,
        "ProcessingApplied" => step_objects(steps, time, version),
        "NotApplied" => [obj("Method" => s.method, "Reason" => s.reason) for s in skipped],
        "Citations" => citation_objects(steps),
        "Reproduce" => options,
    )
end

"""Resolved tMPPCA settings for the record, or `nothing` when denoising is off."""
function denoise_provenance(csi_list, denoise)
    denoise === false && return nothing
    options = denoise_options(first(csi_list), denoise === true ? (;) : denoise)
    volume = size(first(csi_list))
    merged = (volume[1:4]..., volume[5] * length(csi_list))
    return (; options.window, options.indices,
        modes=tmppca_mode_sizes(merged, options.window, options.indices),
        opt_shrink=get(options, :opt_shrink, true))
end

function reproduce_block(pipeline, file, options)
    shown = join(("$k=$(repr(v))" for (k, v) in pairs(options) if k !== :Julia), ", ")
    return obj(
        "Julia" => "using MRSI; $pipeline(raw\"$file\"; $shown)",
        "Options" => obj((string(k) => v isa Union{Number,AbstractString,Bool,Nothing} ? v : string(v)
                          for (k, v) in pairs(options))...),
        "Note" => "Options not listed were at their library defaults for the recorded Version and GitCommit.",
    )
end

"""
    write_provenance(path, record)

Write a provenance record as a JSON sidecar. Returns `path`.
"""
function write_provenance(path::AbstractString, record)
    open(path, "w") do io
        write(io, to_json(record), "\n")
    end
    return path
end

## Pipeline entry points
##############################

"""
    deuterium_provenance(scan_info, scan, csi_list; options...)

Provenance record for a `reconstruct_deuterium` run. `kw` carries the options the
caller passed through to the lower-level recon; anything absent is reported at
its `RECON_DEFAULTS` value.
"""
function deuterium_provenance(scan_info, scan, csi_list;
        ice, do_freq_cor, gradient_delay, zero_fill, denoise, density_weighted, hash_input, kw)

    passed = NamedTuple(kw)
    o = merge(RECON_DEFAULTS, passed, (;
        ice, do_freq_cor, do_fov_shift=true, gradient_delay, zero_fill, density_weighted,
        n_fid=scan[:n_fid], n_rep=scan[:n_rep], n_channels=scan[:n_channels],
        vec_size=scan[:vec_size], grid=(scan[:n_frequency], scan[:n_frequency], scan[:n_part]),
        old_headers_applied=old_headers_applied(scan), has_phascor=haskey(scan_info, :PHASCOR),
        denoise_options=denoise_provenance(csi_list, denoise)))

    steps, skipped = deuterium_steps(o)
    reported = merge((; ice, do_freq_cor, gradient_delay, zero_fill, denoise), passed)
    return provenance_record("reconstruct_deuterium", scan_info, scan, steps, skipped;
        options=reproduce_block("reconstruct_deuterium", scan_info[:filename], reported),
        output=output_info(csi_list), hash_input, density_weighted, n_fid=scan[:n_fid])
end

"""
    ice_provenance(scan_info, csi_list; options...)

Provenance record for a `reconstruct_like_ICE` run. The protocol-derived defaults
this pipeline applies are already resolved in `kw` by the time it is called.
"""
function ice_provenance(scan_info, csi_list; ice, hash_input, kw)
    scan = scan_info[:ONLINE]
    passed = NamedTuple(kw)
    get_or(key, default) = get(passed, key, default)

    o = merge(RECON_DEFAULTS, Base.structdiff(passed, (; frequency_drift=0, channel_mixing_matrix=0)), (;
        ice, gradient_delay=get_or(:gradient_delay_us, [12.42 + 10.27im, 12.38 + 10.75im, 10.14 + 8.99im]),
        density_weighted=is_density_weighted(scan),
        n_fid=scan[:n_fid], n_rep=scan[:n_rep], n_channels=scan[:n_channels],
        old_headers_applied=old_headers_applied(scan),
        n_compressed_coils=scan_info[:n_compressed_coils],
        vec_size=scan[:vec_size], grid=(scan[:n_frequency], scan[:n_frequency], scan[:n_part]),
        do_noise_decorrelation=get_or(:do_noise_decorrelation, true),
        has_phascor=haskey(scan_info, :PHASCOR),
        has_noisadjscan=haskey(scan_info, :NOISADJSCAN),
        has_patrefscan=haskey(scan_info, :PATREFSCAN),
        external_weights=!isnothing(get_or(:coil_weights, nothing)),
        frequency_drift_correction=haskey(passed, :frequency_drift) ? get_or(:frequency_drift_correction, :per_TI) : nothing,
        lipid_decon=get_or(:lipid_decon, nothing),
        combine=get_or(:combine, true), combine_method=get_or(:combine_method, :musical),
        ref_point_for_combine=get_or(:ref_point_for_combine, 5),
        do_B0_correction=get_or(:do_B0_correction, false),
        zero_fill=get_or(:zero_fill, false),
        denoise_options=nothing))

    steps, skipped = ice_steps(o)
    return provenance_record("reconstruct_like_ICE", scan_info, scan, steps, skipped;
        options=reproduce_block("reconstruct_like_ICE", scan_info[:filename],
            merge((; ice), Base.structdiff(passed, (; frequency_drift=0, channel_mixing_matrix=0)))),
        output=output_info(csi_list), hash_input, density_weighted=o.density_weighted, n_fid=scan[:n_fid])
end
