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

"""The package entries of the manifest of a project file, or `nothing` without one."""
function manifest_entries(project)
    try
        manifest = Base.project_file_manifest_path(project)
        isnothing(manifest) && return nothing
        entries = TOML.parsefile(manifest)
        return haskey(entries, "manifest_format") ? get(entries, "deps", Dict{String,Any}()) : entries
    catch
        return nothing
    end
end

"""
Tree hash of an installed copy of the package (one without a git checkout), or `nothing`: the tree a manifest of the
load path names, if the copy is the one a depot keeps for that tree.
"""
function installed_tree_hash(root=PKG_ROOT; projects=nothing, depots=DEPOT_PATH)
    try
        uuid = Base.UUID(TOML.parsefile(joinpath(root, "Project.toml"))["uuid"])
        for project in something(projects, Base.load_path())
            entries = filter(e -> tryparse(Base.UUID, get(e, "uuid", "")) == uuid,
                             get(something(manifest_entries(project), Dict()), "MRSI", []))
            isempty(entries) && continue
            # the first environment that has MRSI is the one it is loaded from, a developed path has no tree
            tree = get(first(entries), "git-tree-sha1", nothing)
            isnothing(tree) && return nothing
            copies = [joinpath(depot, "packages", "MRSI", Base.version_slug(uuid, Base.SHA1(tree))) for depot in depots]
            return any(copy -> isdir(copy) && samefile(copy, root), copies) ? tree : nothing
        end
    catch
    end
    return nothing
end

# Taken when the package is precompiled: an installed copy never changes, whatever environment is active later
const INSTALLED_TREE_HASH = installed_tree_hash()

"""Versions of the direct dependencies, as resolved in the active manifest."""
function dependency_versions()
    versions = JSONObject()
    try
        names = sort(collect(keys(get(TOML.parsefile(joinpath(PKG_ROOT, "Project.toml")), "deps", Dict()))))
        entries = manifest_entries(Base.active_project())
        isnothing(entries) && return versions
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

function software_info(; denoised=false)
    tree = INSTALLED_TREE_HASH
    # an installed copy has no repository of its own: git would answer for one it lies in
    commit, dirty = isnothing(tree) ? git_state() : (nothing, nothing)
    dependencies = dependency_versions()
    # a weak dependency the user loads, so its version comes from the loaded package
    denoised && push!(dependencies, "TensorMPPCA" => tmppca_version())
    return obj(
        "Name" => "MRSI.jl",
        "Version" => package_version(),
        "GitCommit" => commit,          # of the checkout MRSI.jl is loaded from
        "GitDirty" => dirty,            # null when git was unavailable
        "GitTreeSha1" => tree,          # of an installed copy, null for a checkout
        "Julia" => string(VERSION),
        "Platform" => string(Sys.MACHINE),
        "Dependencies" => dependencies,
    )
end

"""
    input_info(path; hash=false)

Identify the input file. `hash=false` records size and modification time only,
which is enough to notice a swapped file; `hash=true` adds a SHA-256 at the cost
of reading the whole DAT, seconds per GB.
"""
# a measurement streamed from memory has no input file
input_info(::Nothing; hash=false) = nothing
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
    "crt3d" => ("Hingerl L, Strasser B, Moser P, Hangel G, Motyka S, Heckova E, Gruber S, Trattnig S, Bogner W. Clinical High-Resolution 3D-MR Spectroscopic Imaging of the Human Brain at 7 T. Invest Radiol. 2020;55(4):239-248.",
        "10.1097/RLI.0000000000000626"),
    "crt3t" => ("Moser P, Eckstein K, Hingerl L, Weber M, Motyka S, Strasser B, van der Kouwe A, Robinson S, Trattnig S, Bogner W. Intra-session and inter-subject variability of 3D-FID-MRSI using single-echo volumetric EPI navigators at 3T. Magn Reson Med. 2020;83(6):1920-1929.",
        "10.1002/mrm.28076"),
    "dmi" => ("Niess F, Strasser B, Hingerl L, Bader V, Frese S, Clarke WT, Duguid A, Niess E, Motyka S, Krššák M, Trattnig S, Scherer T, Lanzenberger R, Bogner W. Whole-brain deuterium metabolic imaging via concentric ring trajectory readout enables assessment of regional variations in neuronal glucose metabolism. Hum Brain Mapp. 2024;45(6):e26686.",
        "10.1002/hbm.26686"),
    "musical" => ("Strasser B, Chmelik M, Robinson SD, Hangel G, Gruber S, Trattnig S, Bogner W. Coil combination of multichannel MRSI data at 7 T: MUSICAL. NMR Biomed. 2013;26(12):1796-1805.",
        "10.1002/nbm.3019"),
    "imusical" => ("Moser P, Bogner W, Hingerl L, Heckova E, Hangel G, Motyka S, Trattnig S, Strasser B. Non-Cartesian GRAPPA and coil combination using interleaved calibration data - application to concentric-ring MRSI of the human brain at 7T. Magn Reson Med. 2019;82(5):1587-1603.",
        "10.1002/mrm.27822"),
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

# A window the protocol states says so, Hann chosen by option the option; the card's Hamming keeps its plain name.
function window_label(o)
    name = o.kspace_window === :hann ? "Hann" : "Hamming"
    o.kspace_window_source == STATED_WINDOW_SOURCE && return "$name ($STATED_WINDOW_SOURCE)"
    return o.kspace_window === :hann ? "$name (kspace_window=:hann)" : name
end

# Hann takes the Hamming kernel along z
z_kernel_note(o) = o.kspace_window === :hann ? " (Hamming kernel)" : ""

# the field or option that switched the window off
window_off_reason(o) = "k-space window off (" *
    (o.kspace_window_source == STATED_WINDOW_SOURCE ? STATED_WINDOW_SOURCE : "kspace_window=:none") * ")"

"""
    kspace_steps(o)

The per-circle k-space path both pipelines share, in the order
`reconstruct(c::Circle)` applies it, plus the slice transform.
"""
function kspace_steps(o)
    steps, skipped = Step[], Skipped[]

    push!(steps, Step("Raw data reading",
        "Concentric ring trajectory; circle radii $(o.online ? "calculated analytically" : "read from the readout headers") (online=$(o.online)). $(o.n_fid) FID points, $(o.n_rep) repetition(s), $(o.n_channels) channel(s). Header fixes: $(isempty(o.old_headers_applied) ? "none" : join(o.old_headers_applied, "; ")).",
        o.nucleus == "2H" ? ["crt", "dmi"] : ["crt"]))

    # both act on each readout as it is read, before any k-space step
    frequency_drift_steps!(steps, skipped, o)
    channel_mixing_steps!(steps, skipped, o)

    if o.do_fov_shift
        push!(steps, Step("FOV shift",
            "Phase ramp to the prescribed FOV offset, $(o.fov_shift_rotation) rotation" *
            (o.fov_shift_rotation === :matlab_legacy ? " (the rotation of Part1's MATLAB reconstruction, for parity with it)" : "") * ". " *
            (all(iszero, o.gradient_delay) ? "No gradient delay correction." : "Gradient delay $(o.gradient_delay) us.")))
    else
        push!(skipped, Skipped("FOV shift", "do_fov_shift=false"))
    end

    if o.conj_in_beginning
        push!(steps, Step("Conjugation",
            "k-space data conjugated before gridding, matching the online reconstruction's spectral convention."))
    else
        push!(skipped, Skipped("Conjugation", "conj_in_beginning=false"))
    end

    if o.do_freq_cor
        unaliased = o.unalias_lipids && o.lipids_alias
        push!(steps, Step("Frequency and phase correction",
            "Frequency offset correction against the protocol reference frequency, fill factor $(o.frequency_offset_correction_fill_factor)" *
            (unaliased ? ", lipids aliased above water rolled at their true frequency." : "."),
            ["keywords"]))
        if o.unalias_lipids && !o.lipids_alias
            push!(skipped, Skipped("Lipid un-aliasing",
                "outside the correction's condition: a proton spectrum of more than 80 points whose lower edge lies between 1.1 and 1.95 ppm"))
        end
    else
        push!(skipped, Skipped("Frequency and phase correction", "do_freq_cor=false"))
    end

    o.kspace_window === :none && push!(skipped, Skipped("Apodization", window_off_reason(o)))
    if o.density_weighted
        window = o.stated_kspace_window in (:hamming, :hann) ? "the protocol states a window, $(window_label(o)), applied" :
                 "do_hamming_filter=true applies a $(window_label(o)) window"
        push!(steps, Step("Density weighting",
            o.do_hamming_filter ?
            "Density-weighted acquisition: the non-uniform sample density is the intended k-space apodization, so no effective-area density compensation is applied; $window on top of it in plane and not along z." :
            "Density-weighted acquisition: the non-uniform sample density is the intended k-space apodization, so neither effective-area density compensation nor a Hamming filter is applied, in plane or along z.",
            ["crt"]))
    elseif o.do_dens_comp
        push!(steps, Step("Density compensation",
            "Sample-density compensation by the number of points per circle" *
            (o.effective_area ? ", weighted by the effective area per circle" : "") * " (online=$(o.online)).",
            ["crt"]))
        # the z filter rides along with the density compensation, but only in k-space
        # mode and only when there is a z to filter; :matlab is a separate stage
        z_in_kspace = o.z_apodization   # resolved in the plan, so it cannot disagree
        if o.do_hamming_filter || z_in_kspace
            push!(steps, Step("Apodization",
                "$(window_label(o)) filter in plane $(onoff(o.do_hamming_filter)), along z " *
                (z_in_kspace ? "on$(z_kernel_note(o)), per-partition scalar in k-space" :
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
        "FFT along z over $(o.grid[3]) partitions.",
        crt_3d_citations(o)))

    return steps, skipped
end

# The 3D proton sequence (7 T) and its 3 T version; 2H data cite their own paper on raw data reading.
function crt_3d_citations(o)
    (o.proton && o.grid[3] > 1) || return String[]
    at_3t = !isnothing(o.field_strength) && 2.5 < o.field_strength < 3.5
    return at_3t ? ["crt3d", "crt3t"] : ["crt3d"]
end

"""Frequency drift correction."""
function frequency_drift_steps!(steps, skipped, o)
    if isnothing(o.frequency_drift_correction)
        push!(skipped, Skipped("Frequency drift correction",
            o.has_freqdrift ? "frequency_drift_correction=nothing" : "no drift readouts"))
    else
        estimator = o.frequency_drift_estimator === :summed_power ?
                    "the peak of the channel-summed power spectrum, refined by a power centroid" :
                    "the per-channel spectral peaks, trimmed mean over the channels"
        reference = o.frequency_drift_reference === :first_freqdrift_readouts ?
                    "relative to the mean of the first $FREQDRIFT_REFERENCE_READOUTS drift readouts" : "as absolute frequency"
        push!(steps, Step("Frequency and phase correction",
            "Frequency drift correction, mode $(o.frequency_drift_correction), fitted on the drift readouts: $estimator, $reference.",
            ["keywords"]))
    end
    return nothing
end

"""Noise decorrelation and coil compression, which both pipelines apply."""
function channel_mixing_steps!(steps, skipped, o)
    # the plan resolved whether the optional noise scan allows it
    decorrelated = o.do_noise_decorrelation
    compressed = o.n_compressed_coils < o.n_channels
    if decorrelated || compressed
        push!(steps, Step("Noise decorrelation and coil compression",
            "Noise decorrelation $(onoff(decorrelated))$(decorrelated ? " from the noise scan" : ""); $(o.n_channels) channels compressed to $(o.n_compressed_coils)."))
    end
    if !decorrelated
        push!(skipped, Skipped("Noise decorrelation",
            o.has_noise ? "do_noise_decorrelation=false" : "no noise scan in the measurement"))
    end
    compressed || push!(skipped, Skipped("Coil compression", "no compression requested"))
    return nothing
end

"""Steps `reconstruct_online` performs, in order."""
function online_steps(o)
    steps, skipped = kspace_steps(o)

    if isnothing(o.lipid_decon)
        push!(skipped, Skipped("Nuisance peak removal", "lipid_decon=nothing"))
    else
        push!(steps, Step("Nuisance peak removal",
            "Lipid decontamination, $(o.lipid_decon) regularization against a lipid basis from the skull region.",
            ["lipid"]))
    end

    if o.matlab_z_apodization
        push!(steps, Step("Apodization",
            "$(window_label(o)) filter along z$(z_kernel_note(o)) applied after the transform and before coil combination" *
            (o.kspace_window === :hamming ? ", matching MRSI_Reconstruction.m." : "."),
            ["keywords"]))
    end

    source = o.coil_source
    method = o.combine_method === :musical ? "MUSICAL, sensitivity-corrected" : "phase-only (unit-magnitude weights)"
    if isnothing(source)
        push!(skipped, Skipped("RF coil combination", "combine=false, channels kept separate"))
    elseif source === :single_channel
        push!(skipped, Skipped("RF coil combination", "single channel passed on unchanged, it needs no coil reference"))
    else
        description = source === :supplied ? "weights supplied by the caller, derived from another scan" :
                      source === :refscan ? "$method from the reference scan at FID point $(o.ref_point_for_combine)" :
                      "$method from the prescan at FID point $PRESCAN_REFERENCE_POINT, on the MRSI grid"
        push!(steps, Step("RF coil combination", uppercasefirst(description) * ".",
            source === :refscan ? ["musical", "imusical"] : ["musical"]))
    end

    if o.do_B0_correction
        push!(steps, Step("Frequency and phase correction",
            "B0 correction of the FIDs from a field map estimated on the reference scan.", ["keywords"]))
    end

    append!(steps, denoise_steps(o))
    append!(steps, zero_fill_steps(o))

    return steps, skipped
end

function denoise_steps(o)
    isnothing(o.denoise_options) && return Step[]
    d = o.denoise_options
    return [Step("Denoising",
        "Tensor MP-PCA over a $(d.window) voxel sliding window, index groups $(d.indices) giving tensor modes $(d.modes), optimal shrinkage $(onoff(d.opt_shrink)). All $(d.n_rep) repetition(s) denoised together as one (x, y, z, FID, rep) array, as in MRSI_Reconstruction.m.",
        ["tmppca", "mppca", "shrinkage", "xnuclei"])]
end

zero_fill_steps(o) = o.zero_fill ?
                     [Step("Zero-filling", "FID zero-filled from $(o.n_fid) to the protocol vector size $(o.vec_size).", ["keywords"])] :
                     Step[]

## Record
##############################

"""The corrections of the source and of `measurement_info` applied to this scan."""
old_headers_applied(scan) = haskey(scan, :old_headers_applied) ? scan[:old_headers_applied] : String[]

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
    options=nothing, output=nothing, hash_input=false, density_weighted=false, n_fid=nothing, denoised=false)
    time = iso8601(now())
    version = something(package_version(), "unknown")
    return obj(
        "SchemaVersion" => PROVENANCE_SCHEMA_VERSION,
        "Description" => "Reconstruction provenance for MRSI.jl. ProcessingApplied follows the NIfTI-MRS convention; see Citations.",
        "GeneratedAt" => time,
        "Pipeline" => string(pipeline),
        "Software" => software_info(; denoised),
        "Input" => input_info(input_file(scan_info); hash=hash_input),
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
    merged = (volume[1:4]..., (length(volume) > 4 ? volume[5] : 1) * length(csi_list))
    return (; options.window, options.indices,
        modes=tmppca_mode_sizes(merged, options.window, options.indices),
        opt_shrink=get(options, :opt_shrink, true), n_rep=length(csi_list))
end

"""
    replay_input(data, file)

How a replay reads the input again, given the sample handle of a readout and the file the samples are read from:
`(; packages, input)`, the packages to load and the Julia expression of the input. `nothing` where the samples were
held in memory, so the record has no replay command. Each source of readouts adds a method for its handle.
"""
replay_input(data, file) = nothing

replay_source(scan_info) = replay_input(first(scan_info[:mrsi][:headers]).data, scan_info[:filename])

"""
    input_file(data, file)

The input file of the record, given the sample handle of a readout and the file the samples are read from: `nothing`
where that file is no input of the measurement.
"""
input_file(data, file) = file

input_file(scan_info) = input_file(first(scan_info[:mrsi][:headers]).data, scan_info[:filename])

function reproduce_block(pipeline, source, options; denoised=false)
    shown = join(("$k=$(repr(v))" for (k, v) in pairs(options) if k !== :Julia), ", ")
    # the denoising lives in TensorMPPCA, which MRSI never loads itself
    packages = isnothing(source) ? () : (source.packages..., (denoised ? ("TensorMPPCA",) : ())...)
    return obj(
        "Julia" => isnothing(source) ? nothing : "using $(join(packages, ", ")); $pipeline($(source.input); $shown)",
        "Options" => obj((string(k) => v isa Union{Number,AbstractString,Bool,Nothing} ? v : string(v)
                          for (k, v) in pairs(options))...),
        "Note" => (isnothing(source) ? "No replay command: the samples were not read from a file. " : "") *
                  "Options not listed were at their library defaults for the recorded Version and GitCommit or GitTreeSha1.",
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
    online_provenance(plan, scan_info, csi_list; call, hash_input)

Provenance record for a `reconstruct_online` run.
"""
online_provenance(plan, scan_info, csi_list; call=nothing, hash_input=false) =
    pipeline_provenance(online_steps, plan, scan_info, csi_list, call, hash_input)

function pipeline_provenance(build_steps, plan, scan_info, csi_list, call, hash_input)
    steps, skipped = build_steps(plan)
    return provenance_record(plan.pipeline, scan_info, scan_info[:mrsi], steps, skipped;
        options=call, output=output_info(csi_list), hash_input,
        density_weighted=plan.density_weighted, n_fid=plan.n_fid, denoised=!isnothing(plan.denoise_options))
end
