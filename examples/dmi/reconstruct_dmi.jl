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
println("FID points        ", scan[:n_fid])
println("larmor frequency  ", info[:larmor_frequency] / 1e6, " MHz")
println("gyromagnetic ratio", "  ", info[:gyromagnetic_ratio], " MHz/T (2H = 6.536, 1H = 42.577)")
println("density weighted  ", MRSI.is_density_weighted(scan))

## 2. Reconstruct
# reconstruct_deuterium picks the 2H settings and dispatches to the density-weighted
# path automatically when the sequence wrote per-ADC kz into the MDH.
@time csi = reconstruct_deuterium(dat)[:ONLINE][1]
println("csi ", size(csi), "  = (x, y, z, FID, coil), same order as csi.Data in MRSI_Reconstruction.m")

# Optional: tensor MP-PCA denoising, the same algorithm as denoise_recursive_tensor.m.
# Off by default. Costs a couple of minutes on a 22x22x21x96 volume.
# csi = reconstruct_deuterium(dat; denoise=true)[:ONLINE][1]

## 3. Spectrum of the central voxel
# csi holds FIDs (time domain). The spectrum is an FFT along dimension 4.
spectra = MRSI.fftshift(MRSI.fft(csi, 4), 4)

sw = 1e9 / scan[:dwelltime]                     # spectral width in Hz (dwelltime is in ns)
n = size(csi, 4)
frequencies = range(-sw / 2, sw / 2; length=n + 1)[1:n]
ppm = 4.8 .- frequencies ./ (info[:larmor_frequency] / 1e6)   # carrier on the HDO water line

centre = (size(csi, 1) ÷ 2 + 1, size(csi, 2) ÷ 2 + 1, size(csi, 3) ÷ 2 + 1)
voxel = abs.(spectra[centre..., :, 1])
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
        "csi" => csi,                   # (x, y, z, FID, coil), complex
        "ppm" => collect(ppm),
        "spectral_width_hz" => sw,
        "dwelltime_ns" => scan[:dwelltime],
        "larmor_frequency_hz" => info[:larmor_frequency],
    ))
    println("wrote ", out)
end
