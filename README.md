# MRSI

Research use only. Not a medical device. Not intended for diagnosis, treatment or clinical decisions.

Package for Vienna CRT MRSI reconstruction with low RAM requirement.

## Implemented steps

- Reading MRD streams of the [acquisition schema](docs/acquisition_schema.md) (core) and Siemens DAT files (the
  adapter package MRSITwix in `lib/MRSITwix`)
- Coil Compression with reference prescan (prescan)
- Noise Decorrelation (noise scan)
- FOV Shift
- Frequency Offset Correction
- Density Compensation
- Discrete Fourier Transform (from circles to cartesian)
- Slice FFT
- Coil combination with iMUSICAL scan (reference scan)
- Regularization (L1 and L2)
- Frequency drift correction
- B0 spectral correction (using B0 map estimated from iMUSICAL scan)

## Install this package

1. [Download](https://julialang.org/downloads/) and install a recent version of Julia (1.11+ recommended)

2. Add the package:

```julia-repl
julia> ] # enters the package manager
(@v1.11) pkg> add https://github.com/korbinian90/MRSI.jl
```

All dependencies install automatically.

DAT files need the adapter package MRSITwix from the same repository, added after MRSI:

```julia-repl
julia> import Pkg; Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/MRSITwix")
```

There are no releases yet, so this tracks the `main` branch. `pkg> update MRSI` moves to the newest commit on it.

Third-party code is acknowledged in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

## Quick Start

It is recommended to use [Julia with VS Code](https://code.visualstudio.com/docs/languages/julia#_getting-started).

```julia
using MRSI, MRSITwix # MRSITwix adds the DAT file methods of reconstruct, reconstruct_online, ...
dat_file = "path-to-dat-file/file.dat"
image = reconstruct(dat_file)

image = reconstruct(dat_file; old_headers=true) # for old sequences with non-standardized header entries

# examples to extract info and headers from the scan
info = read_scan_info(dat_file)
info[:mrsi][:dwelltime]
twix = read_twix_protocol(dat_file)
twix["MeasYaps"]["sKSpace"]["lBaseResolution"]
twix["Meas"]["alICEProgramPara"][20] # 1-based indexing in julia, corresponds to entry 19 (0-based) in the raw data header

# a DAT file as an MRD stream file; the core reconstructs that without MRSITwix
convert_to_mrd(dat_file, "path-to-file/file.mrd")
image = reconstruct(read_mrd("path-to-file/file.mrd"))

# an MRD stream while it arrives (a socket, a pipe): the same result as reconstruct_online(read_mrd(io)),
# with the work done during the scan where the data allows
reco = reconstruct_stream(io)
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
csi = reconstruct_deuterium(dat_file)[:mrsi][1]  # (x, y, z, FID, coil)
```

[examples/dmi/README.md](examples/dmi/README.md) is a step-by-step guide for new
Julia users; [examples/dmi/reconstruct_dmi.jl](examples/dmi/reconstruct_dmi.jl) is
a minimal runnable script.

The denoising is in a package of its own, [lib/TensorMPPCA](lib/TensorMPPCA), because
it is under another licence (see [Licence](#licence)). MRSI does not install or load
it; `denoise` and `denoise_tmppca` work once it is loaded next to MRSI:

```julia
using Pkg
Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/TensorMPPCA")

using MRSI, MRSITwix, TensorMPPCA
csi_list = reconstruct_deuterium(dat_file; denoise=true)[:mrsi]
```

## Coil combination

`reconstruct_online` combines the channels as the online reconstruction does. The protocol decides whether they are combined
at all (alFree[5], the console's uncombined-images request, and whether a patref is expected);
`combine=true` or `combine=false` overrides it. The coil reference is the first of

1. the reference scan,
2. the prescan (prescan) at FID point 2: on the MRSI grid, or for several channels from a finer
   grid over the same field of view, cropped and Fourier interpolated onto it (the MRSI needs an odd number
   of partitions),
3. a single channel, which needs none and is passed on unchanged.

Several channels without any of these are an error, as the online reconstruction reconstructs no MRSI for them. Pass
`coil_reference=:refscan` or `:prescan` to insist on one, or `coil_weights` derived from another scan.

## k-space window

A sequence states the k-space window in one ICE program slot, `alICEProgramPara[KSPACE_WINDOW_SLOT]`
(counted from 0; the constant is in `lib/MRSITwix/src/scaninfo.jl`), and the online reconstruction reads it by the same rule:

| value | window |
|---|---|
| 0 or unset | from the card's Density selection (`alFree[4]` byte 0): none when density weighted, Hamming when equidistant |
| 1 | off, with any circle count |
| 2 | Hamming |
| 3 | Hann in plane, Hamming along z |

Any other value is an error. With a stated window the circle count `alFree[0]` alone decides the layout:
equidistant at half the grid, density weighted otherwise; the Density selection is not read. Hamming and Hann
are meant for equidistant sampling: with another circle count `read_scan_info` warns and the scan is
reconstructed density weighted with the window in plane, or raises with `strict=true`. Every entry point takes the stated window unless `kspace_window` (`:hamming`, `:hann`, `:none`) is
given; `reconstruct_like_MATLAB_full` keeps Hamming, as Part1 does. The plan and the provenance record name where
the window came from.

## Frequency drift correction

With drift readouts, and a protocol that asks for it in `reconstruct_online`, the frequency of each
excitation is measured on its drift readout and removed from the data. Three keywords choose how:

| keyword | default | alternatives |
|---|---|---|
| `frequency_drift_estimator` | `:summed_power`: the peak of the spectral power summed over the channels, searched from -1.7 ppm up, refined by the power centroid within +-150 Hz of the peak | `:channel_peaks`: the peak of each channel, 20 % trimmed mean over the channels |
| `frequency_drift_reference` | `:first_freqdrift_readouts`: relative to the mean of the first 5 drift readouts (the mean of those that exist until then, so a value never depends on a later drift readout) | `:absolute` |
| `frequency_drift_correction` | `:per_circle`: every TI of an average uses the drift of its first TI | `:per_TI` (the drift of each TI's own drift readout), `:per_circle_mean`, `nothing` (off) |

The behaviour before these defaults is `frequency_drift_estimator=:channel_peaks, frequency_drift_reference=:absolute,
frequency_drift_correction=:per_TI`.

The absolute drift frequency depends on the estimator and on what else lies in the search window (at 3T scalp
lipid does, 3.4 ppm below water). The relative reference removes a constant offset of the estimate; contamination
that changes over the scan, or a switch to another peak, can still bias the drift. If lipid is
stronger than the water at the lower edge of the search window, the strongest line is that edge and the
reconstruction warns; the correction then has no valid value for those drift readouts.

## Noise spectrum

`MRSI.noise_spectrum(read_scan_info(dat_file))` is the mean spectrum of the raw noise readouts (noise scan), at
the protocol vector size; `MRSI.noise_spectrum_frequencies(n, scan_info)` gives its axis in Hz from the carrier. Each readout
of every channel is cut into consecutive segments of that length (rectangular window, no overlap, the remainder
dropped), and the spectrum is the square root of the mean `abs2` of their centred FFTs, in raw ADC units. The noise
ADC dwell is the parameter `noise_dwelltime` (`mrsi_noise_dwell_ns` in an MRD stream); for DAT files MRSITwix sets
the 10 us the sequence fixes. A measurement without noise readouts gives `nothing`.

## Threads

Reconstruction and `denoise_tmppca` both spread their inner loop over
`Threads.nthreads()`, so start julia with `--threads=auto`. BLAS is pinned to one thread for the
duration and restored afterwards, since these SVDs are small and run slower
multithreaded. Circles and patches are summed in a fixed order, so the
result is the same whatever the thread count, which is what keeps the
reconstruction comparable with the online reconstruction.

## Provenance

`reconstruct_online` and `reconstruct_deuterium` take a `provenance` path and
write a JSON sidecar next to the output describing the run:

```julia
reconstruct_deuterium(dat_file; denoise=true, provenance="reco_provenance.json")
```

It records the MRSI.jl version and git commit, the Julia and dependency versions
(TensorMPPCA's too when it denoised), the input file with its size and modification
time, the acquisition parameters, a Julia command that replays the run, and an
ordered list of every processing step that ran, with the values it used. Steps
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
reconstructed = reconstruct_uncombined(scan_info; scans=[:mrsi, :reference, :prescan])
online = reconstructed[:mrsi]
```

or

```julia
dat_fn = "path-to-file/meas.dat"
scan_info = read_scan_info(dat_fn)

# this is direct reconstruction without noise decorrelation, coil compression, frequency drift correction
mrsi = reconstruct(scan_info[:mrsi])
imusical = reconstruct(scan_info[:reference])
prescan = reconstruct(scan_info[:prescan])
```


## Work with the source code

`add` installs a fixed, read-only copy. `dev` checks out an editable one instead, into `~/.julia/dev/MRSI`. Do it in an environment of its own, so your default one keeps the released version:

```sh
mkdir mrsi-work && cd mrsi-work
julia --project=.
```

```julia-repl
julia> ] # enters the package manager
(mrsi-work) pkg> dev https://github.com/korbinian90/MRSI.jl
```

`pkg> dev C:/path/to/MRSI.jl` uses a clone you already have. Then, with `--project=.` from that folder:

Update that checkout with `git pull` in `~/.julia/dev/MRSI`, then `pkg> update`.

```julia
using Revise    # picks up your edits without restarting julia
using MRSI, MRSITwix
# <modify something in ~/.julia/dev/MRSI/src>
image = reconstruct("path-to-dat-file/file.dat")   # uses the changed code
```

## Licence

MRSI.jl is MIT licensed, see [LICENSE](LICENSE). That covers everything in this
repository except the folder [lib/TensorMPPCA](lib/TensorMPPCA): the tensor MP-PCA
denoiser is a port of GPL-3.0 code, so it is a separate package under GPL-3.0 with
its own licence file. MRSI.jl does not depend on it and never loads it. The glue in
`ext/MRSITensorMPPCAExt.jl`, which runs only once a user loads TensorMPPCA, is part
of MRSI.jl and MIT licensed.

## Questions

Please don't hesitate to write to me, or create an issue on this repository.
