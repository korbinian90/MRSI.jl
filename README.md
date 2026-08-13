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

2. Open the Julia REPL and type

    ```julia-repl
    julia> ] # enters the package manager
    (@v1.11) pkg> add https://github.com/korbinian90/MRSI.jl
    ```

    All dependencies will be installed automatically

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

## Questions

Please don't hesitate to write to me, or create an issue on this repository.
