using Pkg
# the raw-file adapter of this repository, tested with the core
Pkg.develop(path=joinpath(@__DIR__, "..", "lib", "MRSITwix"))

using MRSI
using Test
using TestItemRunner

@run_package_tests
