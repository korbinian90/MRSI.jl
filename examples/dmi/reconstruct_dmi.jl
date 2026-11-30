# Minimal deuterium (2H / DMI) reconstruction with MRSI.jl.
#
#   julia --project=. examples/dmi/reconstruct_dmi.jl /path/to/meas_MID00020_....dat
#
# Writes <datname>_csi.mat into the current directory. See examples/dmi/README.md.

using MRSI

if isempty(ARGS)
    error("usage: julia --project=. examples/dmi/reconstruct_dmi.jl <meas.dat> [outdir]")
end
dat = ARGS[1]
outdir = length(ARGS) >= 2 ? ARGS[2] : pwd()

## 1. What is in the file
info = read_scan_info(dat)
scan = info[:ONLINE]

println("grid              ", scan[:n_frequency], " x ", scan[:n_frequency], " x ", scan[:n_part])
# alICEProgramPara[7] is 0 on protocols older than 2026-07-17; read_scan_info then
# derives the length from the acquired ADC data.
println("FID points        ", scan[:n_fid])
println("larmor frequency  ", info[:larmor_frequency] / 1e6, " MHz")
println("gyromagnetic ratio", "  ", info[:gyromagnetic_ratio], " MHz/T (2H = 6.536, 1H = 42.577)")
println("density weighted  ", MRSI.is_density_weighted(scan))

## 2. Reconstruct
# reconstruct_deuterium picks the 2H settings and dispatches to the density-weighted
# path automatically when the protocol selects density weighting. One
# volume comes back per repetition; a single-measurement protocol gives a one-element list.
# `provenance` writes a JSON sidecar naming every processing step that ran, the
# software version and git commit, the acquisition, and the papers to cite.
provenance_file = joinpath(outdir, replace(basename(dat), r"\.dat$" => "") * "_provenance.json")
@time csi_list = reconstruct_deuterium(dat; provenance=provenance_file)[:ONLINE]
println("repetitions       ", length(csi_list))
println("wrote ", provenance_file)

# Each entry is (x, y, z, FID, coil). 2H is single channel, so the coil axis is dropped
# and the repetitions are stacked last, which is the layout MATLAB expects.
csi = cat(csi_list...; dims=6)
size(csi, 5) == 1 && (csi = dropdims(csi; dims=5))
println("csi ", size(csi), "  = (x, y, z, FID, repetition), same order as csi.Data in MRSI_Reconstruction.m")

# Optional: tensor MP-PCA denoising, the same algorithm as denoise_recursive_tensor.m.
# Off by default, and all repetitions are denoised together as one (x, y, z, FID, rep)
# array, as in MRSI_Reconstruction.m. About 10 s for one repetition on 16 cores, a
# minute for eight, so start julia with --threads. Needs the package TensorMPPCA,
# see examples/dmi/README.md.
# using TensorMPPCA
# csi_list = reconstruct_deuterium(dat; denoise=true)[:ONLINE]

## 3. Spectrum of the central voxel
# csi holds FIDs (time domain). The spectrum is an FFT along dimension 4.
spectra = MRSI.fftshift(MRSI.fft(csi, 4), 4)

sw = 1e9 / scan[:dwelltime]                     # spectral width in Hz (dwelltime is in ns)
n = size(csi, 4)
frequencies = range(-sw / 2, sw / 2; length=n + 1)[1:n]
ppm = 4.8 .- frequencies ./ (info[:larmor_frequency] / 1e6)   # carrier on the HDO water line

centre = (size(csi, 1) ÷ 2 + 1, size(csi, 2) ÷ 2 + 1, size(csi, 3) ÷ 2 + 1)
voxel = abs.(spectra[centre..., :, 1])   # first repetition
peak = argmax(voxel)
println("spectral width    ", round(sw; digits=2), " Hz over ", n, " points")
println("central voxel peak at ", round(ppm[peak]; digits=2), " ppm")

## 4. Save for MATLAB
if isnothing(Base.find_package("MAT"))
    println("\nto also write a .mat file, run  ] add MAT  in this project once, then re-run")
else
    @eval using MAT
    out = joinpath(outdir, replace(basename(dat), r"\.dat$" => "") * "_csi.mat")
    matwrite(out, Dict(
        "csi" => csi,                   # (x, y, z, FID, repetition), complex
        "n_repetitions" => length(csi_list),
        "ppm" => collect(ppm),
        "spectral_width_hz" => sw,
        "dwelltime_ns" => scan[:dwelltime],
        "larmor_frequency_hz" => info[:larmor_frequency],
    ))
    println("wrote ", out)
end
