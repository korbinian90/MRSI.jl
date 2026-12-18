# The reconstruction entry points for a raw file: read it with `read_scan_info`, then reconstruct the measurement.

reconstruct(file::AbstractString; old_headers=:auto, kw...) = reconstruct(read_scan_info(file; old_headers, kw...); kw...)

reconstruct_uncombined(f::AbstractString; kw...) = reconstruct_uncombined(read_scan_info(f; kw...); kw...)

reconstruct_online(f::AbstractString; kw...) = reconstruct_online(read_scan_info(f; kw...); kw...)

reconstruct_deuterium(f::AbstractString; old_headers=:auto, gyromagnetic_ratio=:auto, density_weighted=:auto, kw...) =
    reconstruct_deuterium(read_scan_info(f; old_headers, strict=get(kw, :strict, false),
                                         gyromagnetic_ratio=(gyromagnetic_ratio === :auto ? nothing : gyromagnetic_ratio));
                          gyromagnetic_ratio, density_weighted,
                          (old_headers === :auto ? (;) : (; old_headers))..., kw...)   # in kw, so the replay reads the headers alike

reconstruct_like_MATLAB_full(f::AbstractString; old_headers=:auto, kw...) =
    reconstruct_like_MATLAB_full(read_scan_info(f; old_headers, kw...); old_headers, kw...)

coil_combine_weights(file::AbstractString; old_headers=:auto, kw...) = coil_combine_weights(read_scan_info(file; old_headers); kw...)

channel_mixing_matrix(file::AbstractString; old_headers=:auto, kw...) = channel_mixing_matrix(read_scan_info(file; old_headers); kw...)
