# MRSI.jl

[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://korbinian90.github.io/MRSI.jl/dev/)
[![CI](https://github.com/korbinian90/MRSI.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/korbinian90/MRSI.jl/actions/workflows/CI.yml?query=branch%3Amain)

Reconstruction of Vienna concentric ring trajectory (CRT) MRSI from Siemens raw data (DAT files), with a low RAM requirement.

Research use only. Not a medical device. Not intended for diagnosis, treatment or clinical decisions.

## Features

- Reads MRD streams of the [acquisition schema](docs/acquisition_schema.md), and Siemens DAT files with their noise, prescan, iMUSICAL and drift readouts through the adapter package [MRSITwix](lib/MRSITwix)
- Noise decorrelation, coil compression, and coil combination with MUSICAL or iMUSICAL
- From circles to Cartesian: FOV shift, frequency offset correction, density compensation, k-space window, Fourier transform in plane and along z
- Frequency drift correction from the drift readouts and B0 spectral correction
- Lipid suppression with L1 or L2 regularisation
- Deuterium (2H), 31P and other non-proton nuclei, channels kept separate, with optional tensor MP-PCA denoising
- A provenance record of each run: every step with the values it used and the papers behind it

## Installation

Install [Julia](https://julialang.org/downloads/) (1.11 or newer recommended), then add the package:

```julia-repl
julia> ]  # enters the package manager
pkg> add https://github.com/korbinian90/MRSI.jl
```

DAT files need the adapter package MRSITwix from the same repository, added after MRSI:

```julia-repl
julia> import Pkg; Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/MRSITwix")
```

There is no release yet, so this tracks the `main` branch; `pkg> update MRSI MRSITwix` moves both to its newest
commit. [NEWS.md](NEWS.md) lists the changes that need edits to existing scripts.

## Quick start

```julia
using MRSI, MRSITwix  # MRSITwix adds the DAT file methods of reconstruct, reconstruct_online, ...
dat_file = "path/to/meas.dat"
image = reconstruct(dat_file)
image = reconstruct(dat_file; old_headers=true)  # older sequences with non-standard header entries

# a DAT file as an MRD stream file; the core reconstructs that without MRSITwix
convert_to_mrd(dat_file, "meas.mrd")
image = reconstruct(read_mrd("meas.mrd"))

# an MRD stream while it arrives (a socket, a pipe): the same result as reconstruct_online(read_mrd(io)), each circle
# transformed once its ADCs are in, and each repetition handed to on_result(key, i, value) when the next one begins
reco = reconstruct_stream(io; on_result=(key, i, value) -> send(key, i, value))
```

`reconstruct_online(dat_file)` reconstructs as the scanner's online reconstruction does, and `?reconstruct` in the REPL lists the options.

Saving to NIfTI with [MriResearchTools](https://github.com/korbinian90/MriResearchTools.jl):

```julia
using MriResearchTools  # pkg> add MriResearchTools
savenii(abs.(image), "mag.nii")
savenii(angle.(image), "phase.nii")
```

Saving reconstructed FIDs as [NIfTI-MRS](https://github.com/wtclarke/mrs_nifti_standard) (needs NIfTI 0.6.4 or newer, `pkg> add NIfTI`):

```julia
using MRSI, MRSITwix, NIfTI
info = read_scan_info(dat_file)
reco = reconstruct_deuterium(info; provenance="meas_provenance.json")
save_nifti_mrs("meas_mrs.nii.gz", reco[:mrsi], info; provenance=reco[:provenance], bids=true)
```

`reco[:mrsi]` is a vector of volumes, one per repetition, stacked along the last dimension (`DIM_MEAS`); the coil dimension, where there is more than one, is `DIM_COIL`. The header carries the nucleus, spectrometer frequency, dwell, echo and repetition time, flip angle, the processing steps and the geometry as one RAS affine; `bids=true` adds the BIDS sidecar `meas_mrs.json`. The FIDs are written as the default reconstruction returns them (`conj_in_beginning=true`), which is the NIfTI-MRS orientation.

## Deuterium (2H / DMI) and other nuclei

```julia
csi = reconstruct_deuterium(dat_file)[:mrsi][1]  # (x, y, z, FID, coil)
```

It takes every nucleus other than 1H alike, 31P too: the nucleus comes from the protocol, and the channels are kept separate.

`denoise=true` adds tensor MP-PCA denoising. Because of its licence it lives in a package of its own, [lib/TensorMPPCA](lib/TensorMPPCA), and works once that is loaded next to MRSI:

```julia
using Pkg
Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/TensorMPPCA")

using MRSI, MRSITwix, TensorMPPCA
csi_list = reconstruct_deuterium(dat_file; denoise=true)[:mrsi]
```

[examples/dmi](examples/dmi/README.md) is a step-by-step guide for new Julia users.

## Documentation

The [guide](https://korbinian90.github.io/MRSI.jl/dev/guide/) covers reading the headers, saving for MATLAB and Python, reconstructing single scans, coil combination, the k-space window, frequency drift correction, the noise spectrum, threads, provenance and working on the source code. The [API reference](https://korbinian90.github.io/MRSI.jl/dev/api/) lists the documented functions.

## Citation

If you use MRSI.jl, please cite it together with the papers of the methods your reconstruction used. [CITATION.cff](CITATION.cff) lists both, and "Cite this repository" in the About sidebar of this page exports the software citation as APA or BibTeX. The provenance record of a run (`provenance="reco_provenance.json"`) names the papers of the steps that actually ran.

The concentric ring trajectory:

> Hingerl L, Bogner W, Moser P, Považan M, Hangel G, Heckova E, Gruber S, Trattnig S, Strasser B. Density-weighted concentric circle trajectories for high resolution brain magnetic resonance spectroscopic imaging at 7T. Magn Reson Med. 2018;79(6):2874-2885. [doi:10.1002/mrm.26987](https://doi.org/10.1002/mrm.26987)

## Licence

MRSI.jl is MIT licensed, see [LICENSE](LICENSE), except the folder [lib/TensorMPPCA](lib/TensorMPPCA): the tensor MP-PCA denoiser is a port of GPL-3.0 code, so it is a separate package under GPL-3.0 with its own licence file. MRSI.jl does not depend on it and never loads it. The glue in `ext/MRSITensorMPPCAExt.jl`, which runs only once a user loads TensorMPPCA, is part of MRSI.jl and MIT licensed. Third-party code is acknowledged in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

## Questions

Please don't hesitate to write to me, or open an issue on this repository.
