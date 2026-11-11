using TestItemRunner

@testsnippet GridImages begin
    using MRSI
    # The image `reconstruct` makes of one k-space component (kx, ky, kz), given in cycles
    # per FOV, on an (n, n, n_part) grid: in-plane through its DFT matrix, along the
    # partitions through its slice FFT. The same component on two grids is the same object.
    function component_image(kx, ky, kz, n, n_part)
        inplane = reshape(MRSI.calculate_dft_matrix([ComplexF64(kx, ky) / n], n), n, n)
        slab = zeros(ComplexF64, n_part)
        slab[n_part ÷ 2 + 1 + kz] = 1
        return inplane .* reshape(MRSI.fft_slice_dim(slab; dims=1), 1, 1, :)
    end
end

@testitem "resize_grid reproduces the reconstruction's image of an object on the other grid" setup = [GridImages] begin
    # odd and even sizes both ways; the frequencies lie inside the smaller band
    for (small, large) in (((36, 36, 23), (50, 50, 31)), ((15, 15, 8), (22, 22, 11)), ((17, 17, 9), (20, 20, 12)))
        for (kx, ky, kz) in ((0, 0, 0), (3, -5, 2), (-7, 6, -3))
            on_small = component_image(kx, ky, kz, small[1], small[3])
            on_large = component_image(kx, ky, kz, large[1], large[3])
            @test resize_grid(on_small, large) ≈ on_large atol = 1e-10
            @test resize_grid(on_large, small) ≈ on_small atol = 1e-10
        end
    end
end

@testitem "resize_grid up and back returns the input, and keeps a uniform image's value" begin
    using MRSI
    data = ComplexF64[cis(0.3i + 0.7j^2 + 1.1k + 0.2t) * (1 + 0.05c) for i in 1:14, j in 1:14, k in 1:9, t in 1:3, c in 1:2]
    for large in ((20, 20, 12), (21, 21, 13), (15, 15, 10))
        @test resize_grid(resize_grid(data, large), size(data)[1:3]) ≈ data atol = 1e-12
    end
    uniform = fill(2.5f0 + 1im, 36, 36, 23, 2)
    resized = resize_grid(uniform, (50, 50, 31))
    @test size(resized) == (50, 50, 31, 2)
    @test eltype(resized) == ComplexF32
    @test resized ≈ fill(2.5f0 + 1im, 50, 50, 31, 2)
    @test resize_grid(uniform, size(uniform)[1:3]) == uniform
    @test_throws ArgumentError resize_grid(uniform, (50, 50))
end

@testitem "resize_grid keeps a centred point source real and centred" begin
    using MRSI
    point = zeros(15, 15, 9)
    point[8, 8, 5] = 1
    for sz in ((20, 20, 12), (21, 21, 13), (10, 10, 6))
        resized = resize_grid(point, sz)
        @test eltype(resized) == Float64
        # in-plane the centre lies between the two middle voxels at an even size
        @test resized ≈ reverse(resized; dims=1) atol = 1e-12
        @test resized ≈ reverse(resized; dims=2) atol = 1e-12
        # along the partitions it is voxel n ÷ 2 + 1
        c = sz[3] ÷ 2 + 1
        for i in 1:(sz[3] - c)
            @test resized[:, :, c + i] ≈ resized[:, :, c - i] atol = 1e-12
        end
        middle = (sz[1] + 1) ÷ 2
        @test argmax(resized)[3] == c
        @test maximum(resized) ≈ resized[middle, middle, c]
    end
end
