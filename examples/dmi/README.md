# Deuterium (DMI) reconstruction with MRSI.jl

Getting started guide for reconstructing 2H CRT-MRSI data, written for someone who
has never used Julia. Everything below takes about 15 minutes the first time.

This is the same reconstruction the ICE pipeline runs on the scanner. The two are
verified against each other on both 7T DMI datasets (equidistant and density
weighted) and agree to within numerical precision.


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

The repository is private, so Julia needs an SSH key it can use without prompting:
[generate one and add it to the agent](https://docs.github.com/en/authentication/connecting-to-github-with-ssh/generating-a-new-ssh-key-and-adding-it-to-the-ssh-agent),
then [add it to your GitHub account](https://docs.github.com/en/authentication/connecting-to-github-with-ssh/adding-a-new-ssh-key-to-your-github-account).

```julia-repl
julia> ] # enters the package manager
(@v1.11) pkg> add "git@github.com:korbinian90/MRSI.jl.git"
```

The quotes are needed because the URL contains `@`. Dependencies install
automatically, a few minutes the first time.

If the clone fails, Julia's own git client probably cannot see your key. Point it at
yours and repeat the `add`:

```julia-repl
julia> ENV["JULIA_PKG_USE_CLI_GIT"] = "true"
```

Optional, to write `.mat` files: `pkg> add MAT`


## 3. To change the code, or to run the example script

`add` installs a fixed, read-only copy. `dev` checks out an editable folder instead,
at `~/.julia/dev/MRSI`, which is also where the example script below lives:

```julia-repl
(@v1.11) pkg> dev "git@github.com:korbinian90/MRSI.jl.git"
```

Then `using Revise` before `using MRSI` picks up your edits without restarting
julia. `pkg> free MRSI` goes back to the fixed copy.

After a `git pull` in that folder, run `pkg> resolve` once. A pull can add a
dependency, and your environment does not learn about it on its own; the symptom is
`Package MRSI does not have <something> in its dependencies`.


## 4. Reconstruct

Either call the function directly:

```julia-repl
julia> using MRSI
julia> csi_list = reconstruct_deuterium("/path/to/meas.dat")[:ONLINE]
```

or run the example script, which also prints the protocol and writes a `.mat`. It
sits in the `dev` folder from step 3, `~/.julia/dev/MRSI` (`%USERPROFILE%\.julia\dev\MRSI`
on Windows):

```sh
julia --threads=auto ~/.julia/dev/MRSI/examples/dmi/reconstruct_dmi.jl /path/to/meas_MID00020_....dat
```

No `--project` flag: `dev` registered MRSI in your default environment, which is the
one julia starts in.

`--threads=auto` matters either way: reconstruction and denoising both use every
core, and without it you get one. Start julia itself with `julia --threads=auto`
when working in the REPL. On your density-weighted 7T dataset the script prints:

```
grid              22 x 22 x 21
FID points        96
larmor frequency  45.625552 MHz
gyromagnetic ratio  6.536 MHz/T (2H = 6.536, 1H = 42.577)
density weighted  true
repetitions       1
wrote meas_MID00020_..._provenance.json
csi (22, 22, 21, 96, 1)  = (x, y, z, FID, repetition), same order as csi.Data in MRSI_Reconstruction.m
spectral width    380.23 Hz over 96 points
central voxel peak at 4.89 ppm
wrote meas_MID00020_..._csi.mat
```

The `.mat` goes into the directory you ran the command from (pass a second
argument to choose another one). It loads straight into MATLAB:

```matlab
d = load('meas_MID00020_..._csi.mat');
size(d.csi)     % 22 22 21 96   (MATLAB drops the trailing singleton repetition dim)
```

A protocol with repetitions keeps them as the last dimension, so an 8-repetition
measurement loads as `22 22 21 96 8`.

Note the array is `single` precision, so use `double(d.csi)` if you need doubles.

Expect about 25 seconds for the first reconstruction, most of which is Julia
compiling itself. A second run in the same session takes 3 to 4 seconds. Times are
from 16 cores; see section 8 for keeping a session open.


## 5. What you get

`csi` has dimensions **(x, y, z, FID, repetition)**, the same order as `csi.Data`
in your `MRSI_Reconstruction.m`. The library itself returns one volume per
repetition, each `(x, y, z, FID, coil)`; the script drops the singleton 2H coil
axis and stacks the repetitions last.

It holds **FIDs, not spectra**. Take an FFT along dimension 4 for the spectrum,
which is what the script does before reporting the peak position:

```julia
spectra = MRSI.fftshift(MRSI.fft(csi, 4), 4)
```

The ppm axis is built assuming the carrier sits on the HDO water line at 4.8 ppm.
Adjust that reference in the script if your protocol places it elsewhere.

Two things are handled automatically and need no flags:

- **The nucleus.** The gyromagnetic ratio is detected from the larmor frequency
  and B0, so the mislabelled `tNucleus` entry in the protocol does no harm.
- **Density weighting.** If the sequence wrote per-ADC kz into ICE parameters
  9/10/11, the reconstruction detects it and does a non-uniform DFT along z
  instead of the slice FFT. `density weighted true/false` in the output tells you
  which path ran.


## 6. Denoising

`denoise=true` runs tensor MP-PCA, the same `denoise_recursive_tensor.m` you sent,
with the settings from your `MRSI_Reconstruction.m` (an `nx/4` cubic patch,
tensor modes `{t, rep, xy, z}`):

```julia
csi_list = reconstruct_deuterium(dat; denoise=true)[:ONLINE]
```

All repetitions are denoised together as one `(x, y, z, FID, rep)` array, exactly
as in `MRSI_Reconstruction.m`. That matters: the repetitions are the most
redundant axis in a dynamic series, so denoising them one at a time gives away
most of the effect. The port was checked against your MATLAB code on both of your
datasets and agrees to 8e-15, so it is the same numbers, not an approximation. On
the single-repetition density-weighted volume it removes about 9 % of the norm at a
median estimated SNR gain of 1.5, and takes about 10 seconds on 16 cores. A series
with more repetitions costs more: your 8-repetition set takes about a minute.

It is **off by default** on purpose, so the Julia and ICE reconstructions stay
bit-comparable. Turn it on when you want denoised output.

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
csi_list = reconstruct_deuterium(dat; denoise=(; window=(3, 3, 3)))[:ONLINE]
```


## 7. Provenance

Every run can write a JSON sidecar naming what it did:

```julia
csi_list = reconstruct_deuterium(dat; denoise=true, provenance="reco_provenance.json")[:ONLINE]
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

The format follows the `ProcessingApplied` convention of NIfTI-MRS, so it can be
carried into a NIfTI-MRS header or a BIDS sidecar as is.


## 8. Working interactively

Re-running the script recompiles and re-reads the file every time. For real work
it is nicer to keep a session open so the data stays in memory:

```sh
julia --threads=auto
```

```julia
using MRSI
dat = "/path/to/meas.dat"

info = read_scan_info(dat)          # protocol and geometry
csi_list = reconstruct_deuterium(dat)[:ONLINE]   # one volume per repetition
csi = csi_list[1]

?reconstruct_deuterium               # help, lists every option
```

For an editor, VS Code with the Julia extension is the usual choice:
https://code.visualstudio.com/docs/languages/julia


## 9. If something goes wrong

- **`reconstruct_deuterium` not defined** - `using MRSI` was not run, or step 2
  installed into a different environment than the one you started.
- **Reconstruction looks like noise** - check the `density weighted` line matches
  what you acquired, and that `FID points` is what you expect. That number comes
  from `alICEProgramPara[7]` (`YAPS.alICEProgramPara[6]` in xbuilder) and falls
  back to deriving it from the ADC data when the protocol leaves it at 0.
- **Only one repetition in the output** - `[:ONLINE]` is a list with one volume
  per repetition; `[:ONLINE][1]` takes only the first. The script stacks them all.
- **Out of memory on a large dataset** - pass `mmap=true` to
  `reconstruct_deuterium` to keep the volume on disk instead of in RAM.

The general (1H) reconstruction, export to NIfTI and NPZ, and the other entry
points are documented in the repository's top-level `README.md`.
