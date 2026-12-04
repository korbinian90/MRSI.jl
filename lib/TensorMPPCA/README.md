# TensorMPPCA

Tensor MP-PCA denoising (tMPPCA) of multidimensional MRI data: a Julia port of
[Tensor-MP-PCA](https://github.com/sunenj/Tensor-MP-PCA), the MATLAB reference
implementation of Olesen et al., Tensor denoising of multidimensional MRI data,
Magn Reson Med 2023, [doi:10.1002/mrm.29478](https://doi.org/10.1002/mrm.29478).

## Licence

The reference implementation is licensed under GPL-3.0, and so is this port: see
[LICENSE](LICENSE). That is why it is a package of its own. MRSI.jl is MIT
licensed and lists this package only as an optional weak dependency, which it never
loads itself.

## Use with MRSI.jl

```julia
using Pkg
Pkg.add(url="https://github.com/korbinian90/MRSI.jl", subdir="lib/TensorMPPCA")
```

Loading it next to MRSI switches the denoising on (Julia 1.9 or newer):

```julia
using MRSI, MRSITwix, TensorMPPCA

csi_list = reconstruct_deuterium(dat_file; denoise=true)[:mrsi]
denoised, sigma2, p, snr_gain = denoise_tmppca(csi_list[1], (3, 3, 3))
```

## Use on its own

The package exports nothing. `TensorMPPCA.denoise_tmppca(data, window; kw...)` is the
sliding-window denoiser, its docstring lists the options.

## Tests

```sh
julia --project=lib/TensorMPPCA -e 'using Pkg; Pkg.test()'
```

from the root of the MRSI.jl repository. They cover the denoiser against numbers
from the MATLAB reference and the `denoise` option of MRSI.jl, and need Julia 1.11
or newer.
