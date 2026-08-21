# SPDX-License-Identifier: GPL-3.0-only
# A port of GPL-3.0 code, licensed under the GNU GPL v3 (https://www.gnu.org/licenses/gpl-3.0.txt);
# not covered by the MIT licence of this repository.
# Tensor MP-PCA denoising (tMPPCA).
#
# Port of the reference MATLAB implementation:
#   Olesen JL, Ianus A, Ostergaard L, Shemesh N, Jespersen SN.
#   Tensor denoising of multidimensional MRI data. Magn Reson Med. 2022;
#   doi:10.1002/mrm.29478 -- github.com/sunenj/Tensor-MP-PCA (GPL-3.0)
#
# Julia and MATLAB share column-major storage and 1-based indexing, so the
# reshape/permute logic transcribes directly and `indices` is given 1-based,
# exactly as in the MATLAB call. MRSI_Reconstruction.m denoises the
# (x, y, z, t, rep) volume with
#
#     patch = floor(size(csi.Data,1)/4);
#     denoise_recursive_tensor(csi.Data, [patch patch patch], 'indices', {4 5 1:2 3});
#
# which is `denoise_tmppca(csi, (p, p, p); indices=[[4], [5], [1, 2], [3]])` here.
# The fifth axis holding the repetitions matters: it is the most redundant axis
# in a dynamic series, and denoising the repetitions one at a time throws that
# redundancy away. `denoise_reconstruction` stacks them before calling in.

"""
    denoised, sigma2, p, snr_gain = denoise_tmppca(data, window; indices, ...)

Sliding-window tensor MP-PCA denoising. The leading `length(window)` dimensions
of `data` are the voxel dimensions the patch slides over; the remaining ones are
grouped into tensor modes by `indices` (1-based, defaults to the voxel
dimensions combined plus one mode per remaining dimension).

Returns the denoised data, the estimated noise variance per voxel, the number of
retained components per voxel and mode, and the implied SNR gain. Voxels the
window never covers keep their original values and get `NaN` diagnostics.

- `opt_shrink=true` applies Frobenius-optimal singular value shrinkage.
- `sigma2` fixes the noise variance instead of estimating it per patch.
- `center_assign=true` writes only the centre voxel of each patch.
- `stride` skips patch positions; `mask` skips patches with no `true` voxel.
- `chunk` sets how many patches are held between accumulations; the default sizes
  it to a memory budget. It changes memory use and nothing else.
- `blas_threads=1` pins BLAS while the patch loop runs, restoring it afterwards.
  These SVDs are small and get slower multithreaded, and the loop is already
  spread over `Threads.nthreads()`. Pass `nothing` to leave the setting alone.

The patch loop is threaded; start julia with `--threads` to use it. The result
does not depend on the thread count.
"""
function denoise_tmppca(data::AbstractArray, window;
        indices=nothing, mask=nothing, center_assign=false, stride=nothing,
        opt_shrink=true, subtract_mean=false, full_sigma2_pass=true, sigma2=nothing,
        blas_threads=1, chunk=nothing)

    dims = size(data)
    n_window = length(window)
    window = Tuple(Int.(window))
    vox_dims = dims[1:n_window]

    num_vox = prod(vox_dims)
    flat = reshape(data, num_vox, :)

    isnothing(indices) && (indices = [collect(1:n_window), ([m] for m in n_window+1:length(dims))...])
    indices = [collect(g) for g in indices]
    isnothing(mask) && (mask = trues(vox_dims))
    size(mask) == vox_dims || error("mask dimensions $(size(mask)) do not match data dimensions $vox_dims")
    stride = isnothing(stride) ? ntuple(_ -> 1, n_window) : Tuple(Int.(stride))

    # patch dimensions, padded so every index named in `indices` exists
    array_size = [window..., dims[n_window+1:end]...]
    highest = maximum(maximum, indices)
    append!(array_size, ones(Int, max(0, highest - length(array_size))))

    # linear offsets of the voxels inside the window, relative to its corner
    linear = LinearIndices(vox_dims)
    index_increments = vec([linear[I] for I in CartesianIndices(window)]) .- 1

    permute_order = reduce(vcat, indices)
    append!(permute_order, setdiff(1:length(array_size), permute_order))
    permuted_size = array_size[permute_order]
    inverse_order = invperm(permute_order)

    # sizes of the tensor modes a patch is folded into. MATLAB keeps a trailing 1
    # that its `size` then drops, so `mode_sizes` is what it reports and
    # `patch_shape` is what it reshapes to (a matrix at minimum).
    mode_sizes = tmppca_mode_sizes(dims, window, indices)
    patch_shape = copy(mode_sizes)
    while length(patch_shape) < 2
        push!(patch_shape, 1)
    end
    num_inds = min(length(patch_shape), length(indices))

    denoised = zeros(eltype(flat), size(flat))
    count = zeros(Int, num_vox)
    sigma2_out = zeros(num_vox)
    p_out = nothing   # column count is decided by the first patch, as in MATLAB

    mask_flat = vec(mask)
    corners = CartesianIndices(vox_dims)
    centre = LinearIndices(window)[CartesianIndex(cld.(window, 2))]

    # the corners that actually produce a patch, in the order the serial loop met them
    todo = Int[]
    for i in 1:num_vox
        corner = Tuple(corners[i])
        any(corner .+ window .- 1 .> vox_dims) && continue
        any(mod.(corner .- 1, stride) .!= 0) && continue
        patch_mask = @view mask_flat[i .+ index_increments]
        any(patch_mask) || continue
        center_assign && !patch_mask[centre] && continue
        push!(todo, i)
    end

    # A patch depends only on its own voxels, so the expensive part runs over the
    # chunk in parallel. Accumulation stays serial and in corner order: windows
    # overlap, and keeping the summation order fixed makes the result independent
    # of the thread count, bit for bit.
    # Optimal shrinkage widens the singular values to Float64, so a patch can come
    # back in double even for single-precision input. The buffer holds it at that
    # width: rounding to the output type only in the accumulation keeps the sum
    # bit-identical to computing it patch by patch.
    accumulator = typeof(oneunit(eltype(flat)) * 1.0)
    chunk = something(chunk, patch_chunk_size(prod(patch_shape) * sizeof(accumulator)))
    n_target = center_assign ? 1 : length(index_increments)
    patches = [Matrix{accumulator}(undef, n_target, size(flat, 2)) for _ in 1:chunk]
    patch_sigmas = zeros(chunk)
    patch_ps = Vector{Vector{Float64}}(undef, chunk)

    progress = length(todo) > 1_000 ? Progress(length(todo); desc="tMPPCA: ") : nothing
    with_blas_threads(blas_threads) do
        for chunk_start in 1:chunk:length(todo)
            chunk_stop = min(chunk_start + chunk - 1, length(todo))

            Threads.@threads for k in chunk_start:chunk_stop
                slot = k - chunk_start + 1
                vox = todo[k] .+ index_increments

                patch = reshape(flat[vox, :], array_size...)
                patch = permutedims(patch, permute_order)
                patch = reshape(patch, patch_shape...)

                patch, patch_sigma2, patch_p = denoise_array_tmppca!(patch; num_inds, opt_shrink,
                                                                    subtract_mean, full_sigma2_pass, sigma2)

                patch = reshape(patch, permuted_size...)
                patch = permutedims(patch, inverse_order)
                patch = reshape(patch, length(vox), :)

                copyto!(patches[slot], center_assign ? view(patch, centre:centre, :) : patch)
                patch_sigmas[slot] = patch_sigma2
                patch_ps[slot] = patch_p
            end

            for k in chunk_start:chunk_stop
                slot = k - chunk_start + 1
                vox = todo[k] .+ index_increments
                target = center_assign ? vox[centre:centre] : vox

                isnothing(p_out) && (p_out = zeros(num_vox, length(patch_ps[slot])))
                denoised[target, :] .+= patches[slot]
                count[target] .+= 1
                sigma2_out[target] .+= patch_sigmas[slot]
                p_out[target, :] .+= transpose(patch_ps[slot])
            end
            isnothing(progress) || ProgressMeter.update!(progress, chunk_stop)
        end
    end
    isnothing(progress) || finish!(progress)
    isnothing(p_out) && (p_out = zeros(num_vox, 1))

    skipped = count .== 0
    denoised[skipped, :] .= flat[skipped, :]
    sigma2_out[skipped] .= NaN
    p_out[skipped, :] .= NaN

    count[skipped] .= 1
    denoised ./= count
    sigma2_out ./= count
    p_out ./= count

    snr_gain = tmppca_snr_gain(p_out, mode_sizes)

    return (reshape(denoised, dims), reshape(sigma2_out, vox_dims),
            reshape(p_out, vox_dims..., size(p_out, 2)), reshape(snr_gain, vox_dims))
end

# The patch loop is threaded, so BLAS must not also spread each small SVD over
# every core: on these shapes it is several times slower multithreaded. Scoped and
# restored, since the thread count is global to the caller's session.
function with_blas_threads(f, n)
    isnothing(n) && return f()
    old = BLAS.get_num_threads()
    BLAS.set_num_threads(n)
    try
        return f()
    finally
        BLAS.set_num_threads(old)
    end
end

# A chunk is held in memory until it is accumulated, so it is sized to a budget
# rather than fixed. A patch large enough to blow the budget on its own falls back
# to one at a time instead of running the machine out of memory.
patch_chunk_size(patch_bytes; budget=256 * 1024^2) =
    clamp(cld(budget, max(patch_bytes, 1)), 1, 8 * Threads.nthreads())

"""
    tmppca_mode_sizes(dims, window, indices)

Sizes of the tensor modes a patch of `window` voxels from a `dims` array folds
into under the grouping `indices`. Singleton modes drop out, which is why a
single-coil `[[4], [5], [1, 2], [3]]` call yields three modes, not four. The
provenance record reports these, so it reads the same numbers the denoiser uses.
"""
function tmppca_mode_sizes(dims, window, indices)
    array_size = [window..., dims[length(window)+1:end]...]
    groups = [collect(g) for g in indices]
    highest = maximum(maximum, groups)
    append!(array_size, ones(Int, max(0, highest - length(array_size))))

    sizes = [prod(array_size[g]) for g in groups]
    push!(sizes, prod(array_size) ÷ prod(sizes))
    return filter!(!isone, sizes)
end

"""
    denoise_array_tmppca(x; num_inds, ...)

Denoise a single patch tensor by recursive MP-PCA over its unfoldings. Returns
the denoised tensor, the pooled noise variance and the retained component count
per unfolding.
"""
denoise_array_tmppca(x::AbstractArray; kw...) = denoise_array_tmppca!(copy(x); kw...)

"""
    denoise_array_tmppca!(x; num_inds, ...)

As [`denoise_array_tmppca`](@ref) but consuming `x`. Every unfolding after the
first works on a temporary the routine made itself, and the first one is the
caller's array; overwriting it saves LAPACK a full copy per SVD, which is the
single largest allocation in the patch loop.
"""
function denoise_array_tmppca!(x::AbstractArray;
        num_inds=ndims(x), opt_shrink=true, subtract_mean=false,
        full_sigma2_pass=true, sigma2=nothing)

    dims = size(x)
    use_mppca = isnothing(sigma2)
    total = prod(dims)

    if length(dims) == 2
        minimum(dims) == 1 && return x, 0.0, [1.0]
        x_mean = 0
        subtract_mean && ((x, x_mean) = tmppca_subtract_mean(x))
        u, s, v = tmppca_svd!(x)
        use_mppca && ((sigma2, _) = tmppca_estimate_noise(s, total))
        u, s, v, p = tmppca_discard(u, s, v, sigma2)
        opt_shrink && (s = tmppca_shrink(u, s, v, sigma2))
        return (u * Diagonal(s)) * v' .+ x_mean, sigma2, [Float64(p)]
    end

    us = Vector{Any}(undef, num_inds)
    ss = Vector{Any}(undef, num_inds)
    vs = Vector{Any}(undef, num_inds)
    means = Any[0 for _ in 1:num_inds]
    p = zeros(Int, num_inds)

    work = x
    if use_mppca
        num_svds = full_sigma2_pass ? num_inds : 1
        for n in 1:num_svds
            work = reshape(work, dims[n], :)   # i_n-flattening
            subtract_mean && ((work, means[n]) = tmppca_subtract_mean(work))
            us[n], ss[n], vs[n] = tmppca_svd!(work)
            _, p[n] = tmppca_estimate_noise(ss[n], total)
            work = vs[n] * Diagonal(ss[n])     # rotates the current first index to the back
        end
        sigma2, combined = tmppca_combined_noise(view(ss, 1:num_svds), total, view(p, 1:num_svds))
        p[1:num_svds] .= combined
    else
        work = reshape(work, dims[1], :)
        subtract_mean && ((work, means[1]) = tmppca_subtract_mean(work))
        us[1], ss[1], vs[1] = tmppca_svd!(work)
    end

    # recursive SVD, reusing the first decomposition from above
    us[1], ss[1], vs[1], p[1] = tmppca_discard(us[1], ss[1], vs[1], sigma2)
    work = vs[1] * Diagonal(ss[1])

    p_len = num_inds
    for n in 2:num_inds
        if p[n-1] == 0
            p_len = n - 1
            break
        end
        work = reshape(work, dims[n], :)
        subtract_mean && ((work, means[n]) = tmppca_subtract_mean(work))
        us[n], ss[n], vs[n] = tmppca_svd!(work)
        us[n], ss[n], vs[n], p[n] = tmppca_discard(us[n], ss[n], vs[n], sigma2)
        opt_shrink && n == num_inds && (ss[n] = tmppca_shrink(us[n], ss[n], vs[n], sigma2))
        work = vs[n] * Diagonal(ss[n])
    end

    for n in p_len:-1:1
        work = if p[n] == 0
            zeros(eltype(x), size(us[n], 1), size(work, 1)) .+ means[n]
        else
            us[n] * reshape(work, :, p[n])' .+ means[n]
        end
    end

    p[p_len+1:end] .= 0
    return reshape(work, dims), sigma2, Float64.(p)
end

# MATLAB svd(x,'econ'): x == u * Diagonal(s) * v'
tmppca_svd(x) = (F = svd(x); (F.U, F.S, F.V))
tmppca_svd!(x) = (F = svd!(x); (F.U, F.S, F.V))   # overwrites x, which is always a temporary here

function tmppca_subtract_mean(x)
    m, n = size(x)
    mean = m < n ? sum(x, dims=2) ./ n : sum(x, dims=1) ./ m
    return x .- mean, mean
end

"""Marchenko-Pastur cutoff: the largest number of components whose residual
variance is still consistent with pure noise."""
function tmppca_estimate_noise(s, total)
    m = length(s)
    n = total / m
    vals2 = abs2.(s)
    counts = 0:(length(vals2)-1)
    estimates = reverse(cumsum(reverse(vals2))) ./ (m .- counts) ./ (n .- counts)
    cutoffs = estimates .* (sqrt(m) + sqrt(n))^2

    idx = findfirst(vals2 .< cutoffs)
    isnothing(idx) && return 0.0, length(vals2)   # no noise components found
    p = idx - 1
    p == 0 && min(m, n) == 1 && (p = 1)
    return estimates[idx], p
end

"""Pool the residual variance of every unfolding into one sigma2, then re-cut."""
function tmppca_combined_noise(ss, total, p)
    numerator = 0.0
    denominator = 0.0
    for (n, s) in enumerate(ss)
        m = length(s)
        cols = total / m
        numerator += sum(abs2, @view s[p[n]+1:end])
        denominator += (m - p[n]) * (cols - p[n])
    end
    sigma2 = numerator / denominator
    counts = map(ss) do s
        m = length(s)
        cols = total / m
        Base.count(>(sigma2 * (sqrt(m) + sqrt(cols))^2), abs2.(s))
    end
    return sigma2, counts
end

function tmppca_discard(u, s, v, sigma2)
    cutoff = sigma2 * (sqrt(size(u, 1)) + sqrt(size(v, 1)))^2
    p = Base.count(>(cutoff), abs2.(s))
    # leading columns, so the views are contiguous and go straight into BLAS
    return view(u, :, 1:p), view(s, 1:p), view(v, :, 1:p), p
end

"""Frobenius-optimal shrinkage of the retained singular values, DOI 10.1109/TIT.2017.2653801."""
function tmppca_shrink(u, s, v, sigma2)
    (!isempty(s) && all(iszero, s)) && return s
    p = length(s)
    m = max(size(u, 1) - p, 1)
    n = max(size(v, 1) - p, 1)
    vals2 = abs2.(s) .- 2 * (n + m) * sigma2 .+ (n - m)^2 * sigma2^2 ./ abs2.(s)
    return [v > 0 ? sqrt(v) : zero(eltype(s)) for v in vals2]   # MATLAB real(sqrt(negative)) == 0
end

"""SNR gain implied by the variance the cutoff removed."""
function tmppca_snr_gain(p_out, mode_sizes)
    # the mode sizes broadcast across P's columns: when the patch folded to a
    # matrix P has a single column, and every mode still counts
    modes = transpose(Float64.(mode_sizes))
    retained = if size(p_out, 2) == 1
        vec(p_out .^ 2 .+ sum((modes .- p_out) .* p_out, dims=2))
    else
        vec(prod(p_out, dims=2) .+ sum((modes .- p_out) .* p_out, dims=2))
    end
    return [r > 0 ? sqrt(prod(mode_sizes) / r) : (isnan(r) ? NaN : Inf) for r in retained]
end
