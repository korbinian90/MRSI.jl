# MRSI

Package for CRT MRSI reconstruction with low RAM requirement.

## Implemented steps

- Reading from Siemens DAT file
- Coil Compression with reference prescan (PATREFANDIMASCAN)
- Noise Decorrelation (NOISADJSCAN)
- FOV Shift
- Frequency Offset Correction
- Density Compensation
- Discrete Fourier Transform (from circles to cartesian)
- Slice FFT
- Coil combination with iMUSICAL scan (PATREFSCAN)
- Regularization (L1 and L2)
- Frequency drift correction (PHASCOR)
- B0 spectral correction (using B0 map estimated from iMUSICAL scan)

## Install this package

1. [Download](https://julialang.org/downloads/) and install a recent version of Julia (1.11+ recommended)

2. Install MRSI, either straight from GitHub (Option A) or from a local copy of the source (Option B). This repository is private, so either way you need a GitHub account that has been granted access to it.

### Option A: straight from GitHub

Julia clones the repository itself here, so it needs git credentials it can use without prompting: an SSH key registered with your GitHub account, or an HTTPS credential helper such as [Git Credential Manager](https://github.com/git-ecosystem/git-credential-manager) or the [GitHub CLI](https://cli.github.com/) (`gh auth login`, followed by `gh auth setup-git`).

```julia-repl
julia> ] # enters the package manager
(@v1.11) pkg> add https://github.com/korbinian90/MRSI.jl
```

All dependencies will be installed automatically

### Option B: from local source (no SSH key or credential helper needed)

Get the source once, then point Julia at the folder.

**Get the source.** Open <https://github.com/korbinian90/MRSI.jl>, sign in, then *Code -> Download ZIP*, and unpack it anywhere. Signing in to the website is all the authentication this needs. If git is already set up, cloning works just as well:

```sh
gh repo clone korbinian90/MRSI.jl     # GitHub CLI, handles the login for you
git clone https://github.com/korbinian90/MRSI.jl.git
```

**Install from that folder.** Either register it in your default environment, so `using MRSI` works from anywhere:

```julia-repl
julia> ] # enters the package manager
(@v1.11) pkg> dev C:\path\to\MRSI.jl
```

Or use the folder itself as the environment, leaving your default one untouched:

```sh
cd MRSI.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'   # installs the dependencies, a few minutes once
julia --project=.                                     # start a session, every later call needs --project=. too
```

A few things worth knowing about this route:

- Use `dev` for a local folder, not `add`. `add C:\path\to\MRSI.jl` expects the folder to be a git repository and fails on an unpacked ZIP.
- `dev` records the path rather than copying the code, so don't move or delete the folder afterwards. `pkg> rm MRSI` undoes it.
- To update later, unpack a newer ZIP over the folder or `git pull` inside it. Julia picks up the new source in the next session, no reinstall needed.

## Quick Start

It is recommended to use [Julia with VS Code](https://code.visualstudio.com/docs/languages/julia#_getting-started).

```julia
using MRSI
dat_file = "path-to-dat-file/file.dat"
image = reconstruct(dat_file)

image = reconstruct(dat_file; old_headers=true) # for old sequences with non-standardized header entries

# examples to extract info and headers from the scan
info = read_scan_info(dat_file)
info[:ONLINE][:dwelltime]
twix = read_twix_protocol(dat_file)
twix["MeasYaps"]["sKSpace"]["lBaseResolution"]
twix["Meas"]["alICEProgramPara"][20] # 1-based indexing in julia, corresponds to entry 19 in xbuilder
```

Saving to NIfTI

```julia
import Pkg; Pkg.add("MriResearchTools") # installs package, many dependencies, takes a minute or two
using MriResearchTools

savenii(abs.(image), "path-to-file/mag.nii")
savenii(angle.(image), "path-to-file/phase.nii")
```

Saving as MAT file

```julia
import Pkg; Pkg.add("MATLAB") # first time install of package
using MATLAB # automatically finds and uses installed MATLAB
write_matfile(filename; mat_var_name=image, n_frequency=info[:n_frequency], ...)  # writes all variables given in the keyword argument list to a MAT file
```

Saving for Python

```julia
import Pkg; Pkg.add("NPZ") # first time install of package
using NPZ
npzwrite(filename, image)
```

## Deuterium (2H / DMI)

`reconstruct_deuterium` reconstructs single-channel 2H CRT data. The nucleus is
detected from the protocol, density-weighted 3D acquisitions are dispatched to a
non-uniform DFT along z automatically, and `denoise=true` adds tensor MP-PCA.

```julia
csi = reconstruct_deuterium(dat_file)[:ONLINE][1]  # (x, y, z, FID, coil)
```

[examples/dmi/README.md](examples/dmi/README.md) is a step-by-step guide for new
Julia users; [examples/dmi/reconstruct_dmi.jl](examples/dmi/reconstruct_dmi.jl) is
a minimal runnable script.

## Threads

Reconstruction and `denoise_tmppca` both spread their inner loop over
`Threads.nthreads()`, so start julia with `--threads=auto`. BLAS is pinned to one thread for the
duration and restored afterwards, since these SVDs are small and run slower
multithreaded. Circles and patches are summed in a fixed order, so the
result is the same whatever the thread count, which is what keeps the
reconstruction comparable with ICE.

## Provenance

`reconstruct_like_ICE` and `reconstruct_deuterium` take a `provenance` path and
write a JSON sidecar next to the output describing the run:

```julia
reconstruct_deuterium(dat_file; denoise=true, provenance="reco_provenance.json")
```

It records the MRSI.jl version and git commit, the Julia and dependency versions,
the input file with its size and modification time, the acquisition parameters, and
an ordered list of every processing step that ran, with the values it used. Steps
deliberately skipped are listed separately with the reason, and the papers behind
the methods that ran are collected with their DOIs.

The step list follows the `ProcessingApplied` convention of NIfTI-MRS
([doi:10.1002/mrm.29418](https://doi.org/10.1002/mrm.29418)), so it drops into a
NIfTI-MRS header extension or a BIDS sidecar unchanged. `Method` names follow the
consensus keywords of Near et al.
([doi:10.1002/nbm.4257](https://doi.org/10.1002/nbm.4257)) where one fits.

Pass `hash_input=true` to add a SHA-256 of the input DAT. It is off by default
because it reads the whole file, seconds per GB.

## Options
To see the options of the `reconstruct` functions, use the help menu of the julia REPL

```julia-repl
julia> using MRSI
julia> ?reconstruct
```

## Reconstruct individual scans (uncombined)

```julia
dat_fn = "path-to-file/meas.dat"
scan_info = read_scan_info(dat_fn)

# this function takes the same arguments as reconstruct does
reconstructed = reconstruct_uncombined(scan_info; scans=[:ONLINE, :PATREFSCAN, :PATREFANDIMASCAN])
online = reconstructed[:ONLINE]
```

or

```julia
dat_fn = "path-to-file/meas.dat"
scan_info = read_scan_info(dat_fn)

# this is direct reconstruction without noise decorrelation, coil compression, frequency drift correction
mrsi = reconstruct(scan_info[:ONLINE])
imusical = reconstruct(scan_info[:PATREFSCAN])
prescan = reconstruct(scan_info[:PATREFANDIMASCAN])
```


## Work with the source code

This downloads the package to the `.julia/dev` directory, usually in `home` directory. The source code can be easily modified and used.

```julia
import Pkg; Pkg.dev(url="https://github.com/korbinian90/MRSI.jl")
using Revise # makes sure that changed code is immediately available in running session
using MRSI
# <Perform some modification in MRSI/src>
dat_file = "path-to-dat-file/file.dat"
image = reconstruct(dat_file) # uses changed package
```

This form clones from GitHub and therefore needs the git credentials described in Option A. If you installed via Option B, you already have exactly this setup: the folder you downloaded *is* the editable source, so just add `using Revise` before `using MRSI`.

## Questions

Please don't hesitate to write to me, or create an issue on this repository.
