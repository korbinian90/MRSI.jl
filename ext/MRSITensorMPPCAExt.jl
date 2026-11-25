# MIT licensed like the rest of MRSI.jl. Gives MRSI's tMPPCA entry points their
# methods from the GPL-3.0 package TensorMPPCA once that package is loaded.
module MRSITensorMPPCAExt

import MRSI, TensorMPPCA

MRSI.denoise_tmppca(data::AbstractArray, window; kw...) = TensorMPPCA.denoise_tmppca(data, window; kw...)
MRSI.tmppca_mode_sizes(dims, window, indices) = TensorMPPCA.tmppca_mode_sizes(dims, window, indices)

end
