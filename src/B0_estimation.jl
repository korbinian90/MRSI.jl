function calculate_B0(uncombined_fids, dwelltime; average_func=mean)
    echo_diff = cat([getHIP(uncombined_fids; echoes=[i,i+1]) for i in 1:size(uncombined_fids, 4)-1]...; dims=4)
    B0 = average_func(angle.(echo_diff), dims=4) / 2pi / (dwelltime / 1e9) # in Hz
    return B0
end

function B0_correction_fids!(fids, B0, dwelltime)
    n_fid = size(fids, 4)
    dt = (0:n_fid-1) * (dwelltime / 1e9) # in seconds
    dt = reshape(dt, 1, 1, 1, n_fid)

    fids .*= exp.(-im * 2pi .* B0 .* dt)
end

# utility
function getHIP(compl; echoes=[1,2])
    e1, e2 = echoes
    c = zeros(eltype(compl), size(compl)[1:3])
    for iCha in axes(compl, 5)
        c .+=  compl[:,:,:,e2,iCha] .* conj.(compl[:,:,:,e1,iCha])
    end
    return c
end
