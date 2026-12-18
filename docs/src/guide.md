# Guide

```@meta
CurrentModule = MRSI
```

Installation, a quick start and how to cite are in the
[README](https://github.com/korbinian90/MRSI.jl#readme). To see the options of the `reconstruct`
functions, use the help mode of the Julia REPL:

```julia-repl
julia> using MRSI
help?> reconstruct
```

## Reading the headers

```julia
using MRSI, MRSITwix  # MRSITwix reads DAT files
info = read_scan_info(dat_file)
info[:mrsi][:dwelltime]
twix = read_twix_protocol(dat_file)
twix["MeasYaps"]["sKSpace"]["lBaseResolution"]
twix["Meas"]["alICEProgramPara"][20]  # 1-based in Julia: entry 19 (0-based) in the raw data header
```

## Saving

To NIfTI with [MriResearchTools](https://github.com/korbinian90/MriResearchTools.jl), which has
many dependencies and takes a minute or two to install:

```julia
import Pkg; Pkg.add("MriResearchTools")
using MriResearchTools
savenii(abs.(image), "path-to-file/mag.nii")
savenii(angle.(image), "path-to-file/phase.nii")
```

As NIfTI-MRS, with [NIfTI.jl](https://github.com/JuliaNeuroscience/NIfTI.jl) 0.6.4 or newer, which MRSI.jl uses
only when it is loaded:

```julia
import Pkg; Pkg.add("NIfTI")
using NIfTI
reco = reconstruct_deuterium(info; provenance="reco_provenance.json")
save_nifti_mrs("meas_mrs.nii.gz", reco[:mrsi], info; provenance=reco[:provenance], bids=true)
```

The file is NIfTI-1 with the NIfTI-MRS header extension (JSON, extension code 44). `csi` is `(x, y, z, FID)` or
`(x, y, z, FID, coil)`, or a vector of such volumes: the repetitions, stacked along a further dimension tagged
`DIM_MEAS` (the coil dimension is `DIM_COIL`; a single coil is dropped). The geometry is one RAS affine for qform and
sform, built from the patient-frame (LPS) affine of `build_patient_affine` with the first two axes negated, the time
step is the dwell in seconds. The extension has the nucleus, spectrometer frequency and its chemical shift reference
(1H 4.7, 2H 4.8, 31P 0.0 ppm; the nucleus is written as in `23NA`), spectral width, echo and repetition time and flip angle where the protocol states them,
and with `provenance` the `ProcessingApplied` list; the rest of the record, without the call that reproduces it, is in an `MRSI.jl` object of the extension.
`bids=true` also writes the BIDS sidecar next to the file (it needs the echo time); its matrix and voxel size are those of the acquisition, not of the output grid.

The FIDs are written as they are: the default reconstruction (`conj_in_beginning=true`) returns them in the NIfTI-MRS
orientation, where the spectrum is `fftshift(fft(conj(fid)))` on the axis `ppm = shift + f / MHz`. The
conjugation shapes the spatial orientation too, so FIDs of a reconstruction with `conj_in_beginning=false` are not
accepted: `save_nifti_mrs` throws when the `provenance` record lists the conjugation as not applied, and without a
record it is up to the caller.

As a MAT file, with [MATLAB.jl](https://github.com/JuliaInterop/MATLAB.jl), which finds and uses an
installed MATLAB:

```julia
import Pkg; Pkg.add("MATLAB")
using MATLAB
write_matfile(filename; mat_var_name=image, n_frequency=info[:n_frequency], ...)  # writes every keyword argument as a variable
```

For Python, with [NPZ.jl](https://github.com/fhs/NPZ.jl):

```julia
import Pkg; Pkg.add("NPZ")
using NPZ
npzwrite(filename, image)
```

## Reconstruct individual scans (uncombined)

```julia
scan_info = read_scan_info(dat_file)

# takes the same arguments as reconstruct
reconstructed = reconstruct_uncombined(scan_info; scans=[:mrsi, :reference, :prescan])
online = reconstructed[:mrsi]
```

or, directly and without noise decorrelation, coil compression and frequency drift correction:

```julia
mrsi = reconstruct(scan_info[:mrsi])
imusical = reconstruct(scan_info[:reference])
prescan = reconstruct(scan_info[:prescan])
```

## Deuterium (2H / DMI) and other nuclei

`reconstruct_deuterium` reconstructs 2H CRT data, and every other nucleus than 1H alike (31P too). The
nucleus is detected from the protocol, the channels are kept separate, density-weighted 3D acquisitions
are dispatched to a non-uniform DFT along z automatically, and `denoise=true` adds tensor MP-PCA.

```julia
csi = reconstruct_deuterium(dat_file)[:mrsi][1]  # (x, y, z, FID, coil)
```

The [step-by-step guide](https://github.com/korbinian90/MRSI.jl/blob/main/examples/dmi/README.md)
is written for new Julia users, and
[reconstruct_dmi.jl](https://github.com/korbinian90/MRSI.jl/blob/main/examples/dmi/reconstruct_dmi.jl)
is a minimal runnable script.

The denoising is in a package of its own,
[lib/TensorMPPCA](https://github.com/korbinian90/MRSI.jl/tree/main/lib/TensorMPPCA), because it is
under another licence (GPL-3.0). MRSI does not install or load it; `denoise` and `denoise_tmppca`
work once it is loaded next to MRSI:

```julia
using Pkg
Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/TensorMPPCA")

using MRSI, MRSITwix, TensorMPPCA
csi_list = reconstruct_deuterium(dat_file; denoise=true)[:mrsi]
```

## Coil combination

`reconstruct_online` combines the channels as the online reconstruction does. The protocol decides whether they are combined
at all (slot 28 or alFree[5], the console's uncombined-images request, and whether a patref is expected);
`combine=true` or `combine=false` overrides it. One channel with no patref expected is combined when the
prescan can be its reference. The coil reference is the first of

1. the reference scan,
2. the prescan at FID point 2: on the MRSI grid, or from a finer
   grid over the same field of view, cropped and Fourier interpolated onto it (the MRSI needs an odd number
   of partitions),
3. a single channel, which needs none and is passed on unchanged.

A prescan whose circles lack ADCs for the FID points its parameters state is left out when the measurement is read,
with a warning; `strict=true` raises, as a release build of the online reconstruction does.

Several channels without any of these are an error, as the online reconstruction reconstructs no MRSI for them. Pass
`coil_reference=:refscan` or `:prescan` to insist on one, or `coil_weights` derived from another scan.

## Settings in protocol slots

A sequence can state these in `alICEProgramPara` (counted from 0), read online by the same rules. Other values are
errors, and a stated sampling has to fit the circle count (equidistant at half the grid). Slot 25 is not used; slot 23,
the k-space window, is described below.

| slot | setting | value | meaning |
|---|---|---|---|
| 26 | k-space sampling | 0 or unset | as before, from the card's Density selection (`alFree[4]` byte 0) |
| | | 1 | density weighted |
| | | 2 | equidistant |
| 27 | circle count | 0 or unset | as before, from the card (`alFree[0]`) |
| | | n > 0 | n circles |
| 28 | coil combination | 0 or unset | as before, from the card (`alFree[5]`) |
| | | 1 | auto |
| | | 2 | combine |
| | | 3 | no combination |
| | | 4 | combine with the prescan as reference where no patref is acquired |

## k-space window

A sequence states the k-space window in one ICE program slot, `alICEProgramPara[KSPACE_WINDOW_SLOT]`
(counted from 0; the constant is in `lib/MRSITwix/src/scaninfo.jl`), and the online reconstruction reads it by the same rule:

| value | window |
|---|---|
| 0 or unset | from the k-space sampling (slot 26 or `alFree[4]` byte 0): none when density weighted, Hamming when equidistant |
| 1 | off, with any circle count |
| 2 | Hamming |
| 3 | Hann in plane, Hamming along z |

Any other value is an error. With a stated window the circle count (slot 27, else `alFree[0]`) alone decides the
layout: equidistant at half the grid, density weighted otherwise; the card's Density selection is not read. Hamming and Hann
are meant for equidistant sampling: with another circle count `read_scan_info` warns and the scan is
reconstructed density weighted with the window in plane, or raises with `strict=true`. Every entry point takes
the stated window unless `kspace_window` (`:hamming`, `:hann`, `:none`) is given; `reconstruct_like_MATLAB_full`
keeps Hamming, as Part1 does. The plan and the provenance record name where the window came from.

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

## Work with the source code

`add` installs a fixed, read-only copy. `dev` checks out an editable one instead, into `~/.julia/dev/MRSI`.
Do it in an environment of its own, so your default one keeps the installed version:

```sh
mkdir mrsi-work && cd mrsi-work
julia --project=.
```

```julia-repl
julia> ]  # enters the package manager
(mrsi-work) pkg> dev https://github.com/korbinian90/MRSI.jl
(mrsi-work) pkg> add Revise
```

`pkg> dev C:/path/to/MRSI.jl` uses a clone you already have instead. Then, in julia started with
`--project=.` from that folder:

```julia
using Revise  # picks up your edits without restarting julia
using MRSI, MRSITwix
# <modify something in ~/.julia/dev/MRSI/src>
image = reconstruct("path-to-dat-file/file.dat")  # uses the changed code
```

Update the checkout with `git pull` in `~/.julia/dev/MRSI`, then `pkg> update`.
