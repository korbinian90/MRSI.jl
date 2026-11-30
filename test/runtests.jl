using Pkg
# the raw-file adapter of this repository, tested with the core
Pkg.develop(path=joinpath(@__DIR__, "..", "lib", "MRSITwix"))

using MRSI
using Test
using TestItemRunner

# lib/TensorMPPCA is a package of its own and runs its tests in its own environment
@run_package_tests filter = ti -> !occursin(joinpath("lib", "TensorMPPCA"), ti.filename)
