# Deuterium (DMI) reconstruction with MRSI.jl

Getting started guide for reconstructing 2H CRT-MRSI data, written for someone who
has never used Julia. Everything below takes about 15 minutes the first time.

The online reconstruction on the scanner follows the same steps. With the default
settings (`denoise=false`) the two were compared on two 7T DMI test datasets
(equidistant and density weighted) and agreed to within numerical precision.


## 1. Install Julia

macOS or Linux, in a terminal:

```sh
curl -fsSL https://install.julialang.org | sh
```

Windows: `winget install julia -s msstore`, or download from https://julialang.org/downloads/

Close and reopen the terminal afterwards, then check it worked:

```sh
julia --version
```

Nothing else needs installing. Julia fetches its own dependencies in step 2.


## 2. Install

```julia-repl
julia> ] # enters the package manager
(@v1.11) pkg> add https://github.com/korbinian90/MRSI.jl
```

and the package that reads `.dat` files, from the same repository:

```julia-repl
julia> import Pkg; Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/MRSITwix")
```

Dependencies install automatically, a few minutes the first time.

Optional, to write `.mat` files: `pkg> add MAT`

There are no releases yet, so this follows the `main` branch. To pick up a newer
version later, update both packages together:

```julia-repl
(@v1.11) pkg> update MRSI MRSITwix
```

Changes that need edits to existing scripts are listed in [NEWS.md](../../NEWS.md).


## 3. Reconstruct

Either call the function directly:

```julia-repl
julia> using MRSI, MRSITwix
julia> csi_list = reconstruct_deuterium("/path/to/meas.dat")[:mrsi]
```

or run the example script that ships with the package, which also prints the
protocol and writes a `.mat`:

```sh
julia --threads=auto -e 'using MRSI, MRSITwix; include(joinpath(pkgdir(MRSI), "examples/dmi/reconstruct_dmi.jl"))' /path/to/scan.dat
```

`--threads=auto` matters either way: reconstruction and denoising both use every
core, and without it you get one. Start julia itself with `julia --threads=auto`
when working in the REPL. On a density-weighted 7T dataset the script prints:

```
grid              22 x 22 x 21
FID points        96
larmor frequency  45.625552 MHz
gyromagnetic ratio  6.536 MHz/T (2H = 6.536, 1H = 42.577)
density weighted  true
repetitions       1
wrote scan_provenance.json
csi (22, 22, 21, 96, 1)  = (x, y, z, FID, repetition), same order as csi.Data in MRSI_Reconstruction.m
spectral width    380.23 Hz over 96 points
central voxel peak at 4.89 ppm
wrote scan_csi.mat
```

The `.mat` goes into the directory you ran the command from (pass a second
argument to choose another one). It loads straight into MATLAB:

```matlab
d = load('scan_csi.mat');
size(d.csi)     % 22 22 21 96   (MATLAB drops the trailing singleton repetition dim)
```

A protocol with repetitions keeps them as the last dimension, so an 8-repetition
measurement loads as `22 22 21 96 8`.

Note the array is `single` precision, so use `double(d.csi)` if you need doubles.

Expect about 25 seconds for the first reconstruction, most of which is Julia
compiling itself. A second run in the same session takes 3 to 4 seconds. Times are
from 16 cores; see section 7 for keeping a session open.


## 4. What you get

`csi` has dimensions **(x, y, z, FID, repetition)**, the same order as `csi.Data`
in the MATLAB reference `MRSI_Reconstruction.m`. The library itself returns one volume per
repetition, each `(x, y, z, FID, coil)`; the script drops the singleton 2H coil
axis and stacks the repetitions last.

It holds **FIDs, not spectra**. Take an FFT along dimension 4 for the spectrum,
which is what the script does before reporting the peak position:

```julia
spectra = MRSI.fftshift(MRSI.fft(csi, 4), 4)
```

The ppm axis is built assuming the carrier sits on the HDO water line at 4.8 ppm.
Adjust that reference in the script if your protocol places it elsewhere.

The amplitudes are in units of the noise standard deviation of the noise scan, as in
the online reconstruction. `do_noise_decorrelation=false`
keeps raw ADC units.

Two things are handled automatically and need no flags:

- **The nucleus.** The gyromagnetic ratio is detected from the larmor frequency
  and B0, so the mislabelled `tNucleus` entry in the protocol does no harm.
- **Density weighting.** If the protocol's Density selection is Hamming
  (`sWipMemBlock.alFree[4]` byte 0 = 0), or the protocol states its k-space window and
  its circle count is not half the grid, the reconstruction reads the per-ADC kz from
  ICE parameters 9/10/11 and does a non-uniform DFT along z instead of the slice FFT.
  `density weighted true/false` in the output tells you which path
  ran; `reconstruct_deuterium(dat; density_weighted=false)` overrides it.


## 5. Denoising

`denoise=true` runs tensor MP-PCA, the same as the MATLAB `denoise_recursive_tensor.m`,
with the settings from `MRSI_Reconstruction.m` (an `nx/4` cubic patch,
tensor modes `{t, rep, xy, z}`). The denoiser is a package of its own, TensorMPPCA,
under GPL-3.0 like the MATLAB code it is ported from. Install it once:

```julia
using Pkg
Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/TensorMPPCA")
```

and load it next to MRSI:

```julia
using MRSI, MRSITwix, TensorMPPCA
csi_list = reconstruct_deuterium(dat; denoise=true)[:mrsi]
```

All repetitions are denoised together as one `(x, y, z, FID, rep)` array, exactly
as in `MRSI_Reconstruction.m`. That matters: the repetitions are the most
redundant axis in a dynamic series, so denoising them one at a time gives away
most of the effect. The port was checked against the MATLAB code on two
datasets and agrees to 8e-15, so it is the same numbers, not an approximation. On
the single-repetition density-weighted volume it removes about 9 % of the norm at a
median estimated SNR gain of 1.5, and takes about 10 seconds on 16 cores. A series
with more repetitions costs more: an 8-repetition set takes about a minute.

It is **off by default** on purpose, so the output stays comparable with the online
reconstruction, which does not denoise. Turn it on when you want denoised output.

Denoising is threaded, so start julia with `--threads=auto`. Reconstruction is
threaded too. On the 8-repetition `22x22x21x96` dataset, on 16
cores:

| stage                      | serial | threaded |
|----------------------------|--------|----------|
| reconstruction             | 197 s  | 75 s     |
| denoising, `nx/4` patch    | 204 s  | 54 s     |
| both, end to end           | 382 s  | 143 s    |

The result does not depend on the thread count: circles and patches are computed
in parallel but summed in a fixed order, so it is the same numbers either way.

To change the patch size or the mode grouping, pass a named tuple instead of
`true`:

```julia
csi_list = reconstruct_deuterium(dat; denoise=(; window=(3, 3, 3)))[:mrsi]
```


## 6. Provenance

Every run can write a JSON sidecar naming what it did:

```julia
csi_list = reconstruct_deuterium(dat; denoise=true, provenance="reco_provenance.json")[:mrsi]
```

`reconstruct_dmi.jl` writes one next to the `.mat` automatically. It holds the
MRSI.jl version and git commit, the Julia and package versions, the input file,
the acquisition parameters, and every processing step in the order it ran, with
the settings used, plus the papers to cite. Steps that did not run are listed with
the reason, so two reconstructions can be compared line by line.

The denoising entry is worth reading. It names the tensor modes the patch folded
into, for example

```
Tensor MP-PCA over a (5, 5, 5) voxel sliding window, index groups [[4], [5], [1, 2], [3]]
giving tensor modes [96, 8, 25, 5], optimal shrinkage on. All 8 repetition(s) denoised
together as one (x, y, z, FID, rep) array, as in MRSI_Reconstruction.m.
```

A single-repetition dataset reports three modes, `[96, 25, 5]`, because the
repetition mode is a singleton and drops out. That number is the quickest check
that the denoising saw the redundancy it was supposed to see.

The format follows the `ProcessingApplied` convention of NIfTI-MRS: `save_nifti_mrs` (with `using NIfTI`)
carries it into a NIfTI-MRS header, see the top-level `README.md`. With `provenance=` the reconstruction also returns
the record as `[:provenance]`.


## 7. Working interactively

Re-running the script recompiles and re-reads the file every time. For real work
it is nicer to keep a session open so the data stays in memory:

```sh
julia --threads=auto
```

```julia
using MRSI, MRSITwix
dat = "/path/to/meas.dat"

info = read_scan_info(dat)          # protocol and geometry
csi_list = reconstruct_deuterium(dat)[:mrsi]   # one volume per repetition
csi = csi_list[1]

?reconstruct_deuterium               # help, lists every option
```

For an editor, VS Code with the Julia extension is the usual choice:
https://code.visualstudio.com/docs/languages/julia


## 8. If something goes wrong

- **`reconstruct_deuterium` or `read_scan_info` not defined, or a `MethodError` for a file name** -
  `using MRSI, MRSITwix` was not run, MRSITwix is not installed (step 2), or step 2 installed into a
  different environment than the one you started. Scripts written before 2026-12-04 need the changes in
  [NEWS.md](../../NEWS.md).
- **Reconstruction looks like noise** - check the `density weighted` line matches
  what you acquired, and that `FID points` is what you expect. That number comes
  from `alICEProgramPara[7]` (entry 6 when counted from 0, as in the raw data header) and falls
  back to deriving it from the ADC data when the protocol leaves it at 0.
- **Only one repetition in the output** - `[:mrsi]` is a list with one volume
  per repetition; `[:mrsi][1]` takes only the first. The script stacks them all.
- **Out of memory on a large dataset** - pass `mmap=true` to
  `reconstruct_deuterium` to keep the volume on disk instead of in RAM.

The general (1H) reconstruction, export to NIfTI and NPZ, and the other entry
points are documented in the repository's top-level `README.md`.
