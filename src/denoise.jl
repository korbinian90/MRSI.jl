# Tensor MP-PCA denoising is implemented in the package TensorMPPCA, a port of GPL-3.0
# code that MRSI neither depends on nor loads. Once it is loaded next to MRSI, the
# extension MRSITensorMPPCAExt adds the methods that do the work.

const TMPPCA_NOT_LOADED = "tMPPCA denoising needs the package TensorMPPCA (GPL-3.0), which MRSI does " *
                          "not load itself: add it and run `using TensorMPPCA` (Julia 1.9 or newer)"

"""
    denoised, sigma2, p, snr_gain = denoise_tmppca(data, window; kw...)

Sliding-window tensor MP-PCA denoising, see `TensorMPPCA.denoise_tmppca` for the
keywords. Needs `using TensorMPPCA` next to MRSI.
"""
denoise_tmppca(args...; kw...) = error(TMPPCA_NOT_LOADED)

"""Sizes of the tensor modes a patch folds into, see `TensorMPPCA.tmppca_mode_sizes`."""
tmppca_mode_sizes(args...) = error(TMPPCA_NOT_LOADED)

tmppca_loaded() = isdefined(Base, :get_extension) &&
                  !isnothing(Base.get_extension(@__MODULE__, :MRSITensorMPPCAExt))

"""Version of the loaded TensorMPPCA, or `nothing` when it is not loaded."""
function tmppca_version()
    tmppca_loaded() || return nothing
    version = pkgversion(Base.get_extension(@__MODULE__, :MRSITensorMPPCAExt).TensorMPPCA)
    return isnothing(version) ? nothing : string(version)
end
