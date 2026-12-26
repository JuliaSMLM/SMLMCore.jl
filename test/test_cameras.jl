using SMLMCore, Test

# A vector and a matrix indexed from 0, standing in for offset arrays
struct ZeroBasedVector{T} <: AbstractVector{T}
    v::Vector{T}
end
Base.size(z::ZeroBasedVector) = size(z.v)
Base.axes(z::ZeroBasedVector) = (0:length(z.v)-1,)
Base.getindex(z::ZeroBasedVector, i::Int) = z.v[i+1]
struct ZeroBasedMatrix{T} <: AbstractMatrix{T}
    m::Matrix{T}
end
Base.size(z::ZeroBasedMatrix) = size(z.m)
Base.axes(z::ZeroBasedMatrix) = map(n -> 0:n-1, size(z.m))
Base.getindex(z::ZeroBasedMatrix, i::Int, j::Int) = z.m[i+1, j+1]
# A matrix that, like a device array, copies in bulk but refuses element reads
struct NoScalarMatrix{T} <: AbstractMatrix{T}
    m::Matrix{T}
end
Base.size(z::NoScalarMatrix) = size(z.m)
Base.getindex(::NoScalarMatrix, ::Int...) = error("scalar indexing is disallowed")
# (in its own element type only, as some device arrays)
Base.copyto!(dest::Matrix{T}, src::NoScalarMatrix{T}) where {T} = copyto!(dest, src.m)

@testset "Coordinate Conversion" begin
    @testset "Basic Conversions" begin
        pixel_size = 0.1  # 100nm pixels

        # Test pixel center to physical coordinates
        x, y = pixel_to_physical(1.0, 1.0, pixel_size)
        @test x ≈ 0.05
        @test y ≈ 0.05

        # Test physical back to pixel coordinates
        px, py = physical_to_pixel(0.05, 0.05, pixel_size)
        @test px ≈ 1.0
        @test py ≈ 1.0

        # Test corner cases
        x, y = pixel_to_physical(0.5, 0.5, pixel_size)
        @test x ≈ 0.0
        @test y ≈ 0.0
    end

    @testset "Round Trip Conversions" begin
        pixel_size = 0.1

        # Test pixel → physical → pixel
        original_px, original_py = 1.5, 2.5
        x, y = pixel_to_physical(original_px, original_py, pixel_size)
        px, py = physical_to_pixel(x, y, pixel_size)
        @test px ≈ original_px
        @test py ≈ original_py

        # Test physical → pixel → physical
        original_x, original_y = 0.15, 0.25
        px, py = physical_to_pixel(original_x, original_y, pixel_size)
        x, y = pixel_to_physical(px, py, pixel_size)
        @test x ≈ original_x
        @test y ≈ original_y
    end

    @testset "Pixel Indexing" begin
        pixel_size = 0.1

        # Test center of pixels
        px, py = physical_to_pixel_index(0.05, 0.05, pixel_size)
        @test px == 1
        @test py == 1

        # Test edges
        px, py = physical_to_pixel_index(0.09, 0.09, pixel_size)
        @test px == 1
        @test py == 1

        px, py = physical_to_pixel_index(0.11, 0.11, pixel_size)
        @test px == 2
        @test py == 2
    end

    @testset "Pixel index of a position on a pixel edge" begin
        # Pixel i covers [(i-1)·pixel_size, i·pixel_size): a position on an edge belongs to the
        # pixel that starts there, and the camera's corner (0, 0) is in pixel (1, 1). 0.125 is
        # exact in binary, so every edge below is exactly representable.
        ps = 0.125
        @test physical_to_pixel_index(0.0, 0.0, ps) == (1, 1)
        @test physical_to_pixel_index(0.125, 0.0, ps) == (2, 1)
        @test physical_to_pixel_index(0.25, 0.375, ps) == (3, 4)
        @test physical_to_pixel_index(0.5, 0.25, ps) == (5, 3)
        @test physical_to_pixel_index(0.124, 0.249, ps) == (1, 2)
        # A 512-pixel camera's right edge is outside it, at pixel 513 (no bounds check)
        @test physical_to_pixel_index(64.0, 63.99, ps) == (513, 512)
        @test physical_to_pixel_index(-0.01, 0.0, ps) == (0, 1)
    end

    @testset "physical_to_pixel keeps the input's float type" begin
        px, py = physical_to_pixel(0.05f0, 0.15f0, 0.1f0)
        @test px isa Float32 && py isa Float32
        @test px ≈ 1.0f0 && py ≈ 2.0f0
        @test physical_to_pixel(0.05, 0.15, 0.1) isa Tuple{Float64,Float64}
        # Rational inputs give Float64, as in SMLMData 0.7.1; they gave Rationals, which can
        # overflow (1//typemax(Int) + 1//2 threw an OverflowError)
        @test physical_to_pixel(1//3, 2//3, 1//1) isa Tuple{Float64,Float64}
        @test all(physical_to_pixel(1//3, 2//3, 1//1) .≈ (5 / 6, 7 / 6))
        @test physical_to_pixel(1//typemax(Int), 2//3, 1//1)[1] ≈ 0.5
        # The quotient itself must not overflow either, and a Rational{BigInt} gives Float64
        @test physical_to_pixel(1//typemax(Int), 1//1, 2//1) == (0.5, 1.0)
        @test physical_to_pixel(1//typemax(Int), 1//3, 2//3) == (0.5, 1.0)
        @test physical_to_pixel(big(1)//3, big(1)//4, big(1)//1) isa Tuple{Float64,Float64}
        @test physical_to_pixel(1, 2, 1//2) === (2.5, 4.5)
        @test physical_to_pixel(1//2, 1//4, 1) === (1.0, 0.75)
        # The exact value, half included, rounded once to the nearest Float64, at any BigFloat
        # precision
        @test physical_to_pixel(1//3, 0//1, 1)[1] === 5 / 6
        @test physical_to_pixel(-200//1, -200//1, 24//1)[1] === -47 / 6
        @test physical_to_pixel(-1//2 + 1//2^60, 0//1, 1)[1] === 2.0^-60
        @test setprecision(() -> physical_to_pixel(1//3, 0//1, 1)[1], BigFloat, 24) === 5 / 6
        @test SMLMCore._nearest_float64(big(3) // big(2)^1075) === 2 * nextfloat(0.0)  # tie to even
        @test SMLMCore._nearest_float64(big(2)^1100 // 1) === Inf
        @test physical_to_pixel(-200, 0, 24//1)[1] === -47 / 6               # integer over Rational
        @test physical_to_pixel(1//0, -1//0, 1) === (Inf, -Inf)              # Rational infinities
        # Other number types keep the quotient's type, as in 0.1.0
        @test physical_to_pixel(big(1.0), big(2.0), big(1.0)) isa Tuple{BigFloat,BigFloat}
        @test physical_to_pixel(big(1), big(2), big(1)) isa Tuple{BigFloat,BigFloat}
        @test physical_to_pixel(Float16(0.1), Float16(0.3), Float16(0.1)) isa Tuple{Float16,Float16}
        @test physical_to_pixel(0.5f0, 1//2, 1//1) isa Tuple{Float32,Float64}
        @test physical_to_pixel(1, 2, 1) === (1.5, 2.5)
        # A Float32 position with a Float64 pixel size promotes as division does
        @test physical_to_pixel(0.05f0, 0.15f0, 0.1) isa Tuple{Float64,Float64}
    end
end

@testset "Camera" begin
    @testset "IdealCamera Construction" begin
        # Test square pixels
        cam = IdealCamera(1:512, 1:512, 0.1)
        @test length(cam.pixel_edges_x) == 513  # N+1 edges
        @test length(cam.pixel_edges_y) == 513
        
        # Test edge positions
        @test cam.pixel_edges_x[1] ≈ 0.0  # First edge at 0
        @test cam.pixel_edges_x[2] ≈ 0.1  # Second edge at pixel_size
        @test cam.pixel_edges_x[3] ≈ 0.2  # Third edge at 2*pixel_size
        
        # Verify first pixel center is at pixel_size/2
        centers_x, centers_y = get_pixel_centers(cam)
        @test centers_x[1] ≈ 0.05
        @test centers_y[1] ≈ 0.05
        
        # Test rectangular pixels
        cam_rect = IdealCamera(1:512, 1:256, (0.1, 0.2))
        @test cam_rect.pixel_edges_x[1] ≈ 0.0
        @test cam_rect.pixel_edges_y[1] ≈ 0.0
        @test cam_rect.pixel_edges_x[2] ≈ 0.1
        @test cam_rect.pixel_edges_y[2] ≈ 0.2
        
        # Test different numeric types
        cam_32 = IdealCamera(1:3, 1:3, 0.1f0)
        @test eltype(cam_32.pixel_edges_x) === Float32
        @test cam_32.pixel_edges_x[1] ≈ 0.0f0
        @test cam_32.pixel_edges_x[2] ≈ 0.1f0
    end

    @testset "Pixel Centers" begin
        cam = IdealCamera(1:3, 1:3, 0.1)
        centers_x, centers_y = get_pixel_centers(cam)

        # Test number of centers
        @test length(centers_x) == 3
        @test length(centers_y) == 3

        # Test center positions
        @test centers_x[1] ≈ 0.05
        @test centers_x[2] ≈ 0.15
        @test centers_x[3] ≈ 0.25

        # Test with rectangular pixels
        cam_rect = IdealCamera(1:3, 1:3, (0.1, 0.2))
        centers_x, centers_y = get_pixel_centers(cam_rect)
        @test centers_x[2] ≈ 0.15
        @test centers_y[2] ≈ 0.3
    end

    @testset "A pixel size of 0 or below is refused" begin
        message(p) = "a camera's pixel size must be above 0 µm, not $p"
        for p in (0.0, -0.0, -0.1, 0.0f0, -0.1f0, Float16(-0.5), 0, -1, 0//1, -1//10, -Inf)
            @test_throws ArgumentError(message(p)) IdealCamera(4, 3, p)
            @test_throws ArgumentError(message(p)) IdealCamera(1:4, 0:2, p)
            @test_throws ArgumentError(message(p)) compute_bin_edges(1:4, 1:3, p)
            @test_throws ArgumentError(message(p)) SCMOSCamera(4, 3, p, 1.5)
            # each axis of rectangular pixels
            for sizes in ((p, one(p)), (one(p), p))
                @test_throws ArgumentError(message(p)) IdealCamera(4, 3, sizes)
                @test_throws ArgumentError(message(p)) SCMOSCamera(4, 3, sizes, 1.5)
            end
        end
        # a camera with no pixels too
        @test_throws ArgumentError IdealCamera(0, 0, 0.0)
        @test_throws ArgumentError SCMOSCamera(0, 0, 0.0, 1.5)
        # pixel edges are not checked
        back = [0.2, 0.1, 0.1]
        @test IdealCamera(back, back).pixel_edges_x == back
        @test SCMOSCamera(back, back; readnoise = 1.5).pixel_edges_y == back
        # the smallest positive size is accepted
        p = nextfloat(0.0)
        @test IdealCamera(3, 1, p).pixel_edges_x == SCMOSCamera(3, 1, p, 1.5).pixel_edges_x == p .* (0:3)
        # NaN fails with the edges it gives, as before
        @test_throws InexactError IdealCamera(4, 3, NaN)
        @test_throws InexactError SCMOSCamera(4, 3, NaN, 1.5)
    end

    @testset "A quantum efficiency outside 0 to 1 is refused" begin
        edges = [0.0, 0.1, 0.2]
        message(q) = "a camera's quantum efficiency must be a fraction from 0 to 1, not $q"
        for q in (90.0, 1.02, 1.0 + eps(), -0.1, -eps(), Inf, -Inf)
            @test_throws ArgumentError(message(q)) SCMOSCamera(2, 2, 0.1, 1.5; qe = q)
            @test_throws ArgumentError(message(q)) SCMOSCamera(edges, edges; readnoise = 1.5, qe = q)
            # one bad pixel of a map, named by its row and column
            map = fill(0.8, 2, 2)
            map[1, 2] = q
            named = ArgumentError(message(q) * " (row 1, column 2 of the map)")
            @test_throws named SCMOSCamera(2, 2, 0.1, 1.5; qe = map)
            @test_throws named SCMOSCamera(edges, edges; readnoise = 1.5, qe = map)
        end
        # a number is named as given, and checked before a narrow type rounds it to 0 or 1
        @test_throws ArgumentError(message(90)) SCMOSCamera(2, 2, 0.1f0, 1.5f0; qe = 90)
        for q in (3//2, 100001//100000, -1//100000000)
            @test_throws ArgumentError(message(q)) SCMOSCamera(2, 2, 1, Float16(1); qe = q)
        end

        # both ends are accepted, and 0 and NaN mark a dead pixel in a map
        for T in (Float32, Float64), q in T.((0, eps(T), 0.82, 1, NaN))
            @test SCMOSCamera(2, 2, T(0.1), T(1.5); qe = q).qe === q
            map = T[q 1; 0 0.5]
            @test SCMOSCamera(2, 2, T(0.1), T(1.5); qe = map).qe === map
        end
        @test SCMOSCamera(2, 2, 1, 1; qe = 0).qe === 0
        # a dead pixel does not hide a wrong one after it
        @test_throws ArgumentError(message(90.0) * " (row 2, column 2 of the map)") SCMOSCamera(
            2, 2, 0.1, 1.5; qe = [NaN 0.8; 0.0 90.0])
        # a map for a camera with no pixels
        for (nx, ny) in ((0, 0), (2, 0), (0, 2))
            @test size(SCMOSCamera(nx, ny, 0.1, 1.5; qe = zeros(ny, nx)).qe) == (ny, nx)
        end
    end

    @testset "Pixel sizes" begin
        # A whole sensor gives the size it was built with: exactly for IdealCamera, to
        # rounding for SCMOSCamera, whose stored edges are rounded multiples of it
        for T in (Float32, Float64), p in T.((0.065, 0.0978, 0.1, 0.108, 0.1313)), n in (1, 2, 37, 512, 2048)
            @test @inferred(get_pixel_sizes(IdealCamera(n, 3, (p, 2p)))) === (p, 2p)
            sx, sy = @inferred get_pixel_sizes(SCMOSCamera(n, 3, (p, 2p), one(T)))
            @test abs(sx - p) <= eps(p) && abs(sy - 2p) <= eps(2p)
        end

        # A crop: `n` pixels of the size returned reach every edge to within the edges' rounding;
        # the first pixel's width misses by many times that
        for T in (Float32, Float64), p in T.((0.065, 0.0978, 0.1)), r in (1500:2000, 1025:1537, 2:2049)
            edges = IdealCamera(2048, 2048, p).pixel_edges_x[r]
            s, _ = get_pixel_sizes(IdealCamera(edges, edges))
            off(q) = maximum(abs(big(edges[i]) - edges[1] - (i - 1) * big(q)) for i in eachindex(edges))
            @test s isa T
            @test off(s) <= 3 * eps(edges[end])
            @test s ≈ p rtol=4 * eps(edges[end]) / (length(edges) - 1) / p
        end
        edges = IdealCamera(2048, 2048, 0.1f0).pixel_edges_x[1501:2001]
        @test 500 * abs((edges[2] - edges[1]) - 0.1f0) > 0.002
        # The axes are independent, and one pixel's size is its width
        @test get_pixel_sizes(IdealCamera(edges, edges[1:2])) === (0.1f0, edges[2] - edges[1])

        # Whole-number edges give a float and do not overflow a narrow type
        @test get_pixel_sizes(IdealCamera(4, 4, 1)) === (1.0, 1.0)
        @test get_pixel_sizes(IdealCamera(collect(Int8(-100):Int8(100)), Int8[-100, 100])) === (1.0, 200.0)
        # BigFloat keeps its precision
        @test get_pixel_sizes(IdealCamera(7, 7, big(1) / 10)) == (big(1) / 10, big(1) / 10)
        # Uneven pixels give the mean size
        @test get_pixel_sizes(IdealCamera([0.0, 1.0, 4.0], [0.0, 1.0]))[1] === 2.0
        # Any object with the two edge fields
        @test get_pixel_sizes((pixel_edges_x = 0.0:0.5:2.0, pixel_edges_y = Float32[3, 4])) === (0.5, 1.0f0)
        # No pixels, no size
        @test_throws "no pixels along x" get_pixel_sizes(IdealCamera(0, 3, 0.1))
        @test_throws "no pixels along y" get_pixel_sizes(IdealCamera(3, 0, 0.1))
    end

    @testset "Type Stability" begin
        @testset "Float32" begin
            # Test camera construction with Float32
            cam_32 = IdealCamera(1:3, 1:3, 0.1f0)
            @test eltype(cam_32.pixel_edges_x) === Float32
            @test eltype(cam_32.pixel_edges_y) === Float32

            # Verify edge values
            @test cam_32.pixel_edges_x[1] ≈ 0.0f0
            @test cam_32.pixel_edges_x[2] ≈ 0.1f0
        end

        @testset "Float64" begin
            # Test default Float64 behavior
            cam_64 = IdealCamera(1:3, 1:3, 0.1)
            @test eltype(cam_64.pixel_edges_x) === Float64
            @test eltype(cam_64.pixel_edges_y) === Float64
        end

        @testset "Coordinate Conversions" begin
            # Test type stability in coordinate conversions
            x32, y32 = pixel_to_physical(1, 1, 0.1f0)
            @test typeof(x32) === Float32
            @test typeof(y32) === Float32

            x64, y64 = pixel_to_physical(1, 1, 0.1)
            @test typeof(x64) === Float64
            @test typeof(y64) === Float64
        end
    end

    @testset "Edge Cases" begin
        # Test single pixel camera
        cam_single = IdealCamera(1:1, 1:1, 0.1)
        @test length(cam_single.pixel_edges_x) == 2
        @test cam_single.pixel_edges_x[1] ≈ 0.0
        @test cam_single.pixel_edges_x[2] ≈ 0.1

        # Test different numeric types
        cam_32 = IdealCamera(1:3, 1:3, 0.1f0)
        @test eltype(cam_32.pixel_edges_x) === Float32

        # Test different x/y dimensions
        cam_rect = IdealCamera(1:10, 1:5, 0.1)
        @test length(cam_rect.pixel_edges_x) == 11
        @test length(cam_rect.pixel_edges_y) == 6
    end
end

@testset "Bin Edge Computation" begin
    @testset "Square Pixels" begin
        edges_x, edges_y = compute_bin_edges(1:3, 1:3, 0.1)

        # Test number of edges
        @test length(edges_x) == 4  # N+1 edges for N pixels
        @test length(edges_y) == 4

        # Test edge positions
        @test edges_x[1] ≈ 0.0
        @test edges_x[2] ≈ 0.1
        @test edges_x[3] ≈ 0.2
        @test edges_x[4] ≈ 0.3
    end

    @testset "Rectangular Pixels" begin
        edges_x, edges_y = compute_bin_edges(1:3, 1:3, (0.1, 0.2))

        # Test edge spacing
        @test edges_x[2] - edges_x[1] ≈ 0.1
        @test edges_y[2] - edges_y[1] ≈ 0.2

        # Test total size
        @test edges_x[end] - edges_x[1] ≈ 0.3
        @test edges_y[end] - edges_y[1] ≈ 0.6
    end
end

@testset "Pixel ranges number the whole sensor from 0 or 1" begin
    # A range from 0 or 1 is the whole sensor, edges from 0 µm, as in 0.1.0
    ref = IdealCamera(64, 32, 0.1)
    for (rx, ry) in ((1:64, 1:32), (0:63, 0:31), (Base.OneTo(64), Base.OneTo(32)), (0:63, 1:32))
        cam = IdealCamera(rx, ry, 0.1)
        @test cam.pixel_edges_x == ref.pixel_edges_x
        @test cam.pixel_edges_y == ref.pixel_edges_y
    end
    @test IdealCamera(0:63, 0:31, (0.1, 0.2)).pixel_edges_y == IdealCamera(64, 32, (0.1, 0.2)).pixel_edges_y
    @test compute_bin_edges(0:2, 0:1, 0.5) == compute_bin_edges(1:3, 1:2, 0.5)
    empty = IdealCamera(0, 0, 0.1)                       # no pixels: 1:0 starts at 1
    @test empty.pixel_edges_x == [0.0]
    # and it displays (both displays read the second edge, which it lacks)
    @test sprint(show, empty) == "IdealCamera{Float64}(0×0, no pixels)"
    @test occursin("Pixel size: none", sprint(show, MIME("text/plain"), empty))
    @test sprint(show, SCMOSCamera(0, 0, 0.1, 1.6)) == "SCMOSCamera{Float64}(0×0, no pixels)"
    @test occursin("Dimensions: 0 × 0", sprint(show, MIME("text/plain"), SCMOSCamera(0, 0, 0.1, 1.6)))
    @test sprint(show, IdealCamera(4, 2, (0.1, 0.2))) == "IdealCamera{Float64}(4×2, 0.1×0.2μm)"

    # Any other start was silently a camera at 0 µm; it is refused, in each axis and form
    @test_throws ArgumentError IdealCamera(101:200, 1:100, 0.1)
    @test_throws ArgumentError IdealCamera(1:100, 101:200, 0.1)
    @test_throws ArgumentError IdealCamera(2:65, 1:64, (0.1, 0.2))
    @test_throws ArgumentError IdealCamera(-1:62, 0:63, 0.1)
    @test_throws ArgumentError compute_bin_edges(65:128, 1:128, 0.12)
    @test_throws ArgumentError compute_bin_edges(1:3, 3:5, (0.1, 0.2))
    err = try
        IdealCamera(101:200, 1:100, 0.1); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("101:200", err.msg)
    @test occursin("cropped camera", err.msg)
    @test occursin("pixel edges", err.msg)

    # A cropped camera is built from its edges
    crop = IdealCamera(collect(range(7.68, step = 0.12, length = 65)), collect(range(0.0, step = 0.12, length = 129)))
    @test crop.pixel_edges_x[1] == 7.68
    @test length(crop.pixel_edges_x) == 65
end

@testset "SCMOSCamera" begin
    @testset "Construction with scalar parameters" begin
        # Minimal constructor (readnoise only)
        cam = SCMOSCamera(512, 512, 0.1, 1.6)
        @test length(cam.pixel_edges_x) == 513
        @test length(cam.pixel_edges_y) == 513
        @test cam.offset === 0.0
        @test cam.gain === 1.0
        @test cam.readnoise === 1.6
        @test cam.qe === 1.0

        # With all parameters
        cam_full = SCMOSCamera(512, 512, 0.1, 1.6, offset=100.0, gain=0.46, qe=0.72)
        @test cam_full.offset === 100.0
        @test cam_full.gain === 0.46
        @test cam_full.readnoise === 1.6
        @test cam_full.qe === 0.72

        # Rectangular pixels
        cam_rect = SCMOSCamera(512, 256, (0.1, 0.15), 1.8)
        @test cam_rect.pixel_edges_x[2] ≈ 0.1
        @test cam_rect.pixel_edges_y[2] ≈ 0.15
        @test cam_rect.readnoise === 1.8
    end

    @testset "Construction with matrix parameters" begin
        # Create calibration maps
        readnoise_map = ones(Float64, 10, 10) .* 1.5
        readnoise_map[5, 5] = 2.0  # Hot pixel

        gain_map = ones(Float64, 10, 10) .* 0.5
        qe_map = ones(Float64, 10, 10) .* 0.85

        # With readnoise map only
        cam1 = SCMOSCamera(10, 10, 0.1, readnoise_map)
        @test cam1.readnoise isa Matrix{Float64}
        @test size(cam1.readnoise) == (10, 10)
        @test cam1.readnoise[5, 5] ≈ 2.0
        @test cam1.offset === 0.0  # Scalar default
        @test cam1.gain === 1.0

        # With all matrix parameters
        offset_map = ones(Float64, 10, 10) .* 100.0
        cam2 = SCMOSCamera(10, 10, 0.1, readnoise_map,
                          offset=offset_map, gain=gain_map, qe=qe_map)
        @test cam2.offset isa Matrix{Float64}
        @test cam2.gain isa Matrix{Float64}
        @test cam2.qe isa Matrix{Float64}
        @test size(cam2.offset) == (10, 10)

        # Mixed scalar and matrix
        cam3 = SCMOSCamera(10, 10, 0.1, readnoise_map,
                          offset=100.0, gain=gain_map, qe=0.85)
        @test cam3.offset isa Float64
        @test cam3.gain isa Matrix{Float64}
        @test cam3.qe isa Float64
    end

    @testset "Construction with custom edges" begin
        edges_x = collect(range(0.0, 1.0, length=11))
        edges_y = collect(range(0.0, 0.5, length=6))

        # Scalar parameters
        cam = SCMOSCamera(edges_x, edges_y, readnoise=1.5, gain=0.5)
        @test length(cam.pixel_edges_x) == 11
        @test length(cam.pixel_edges_y) == 6
        @test cam.readnoise === 1.5
        @test cam.gain === 0.5

        # Matrix parameters - size must be (ny, nx) = (rows, cols) following Julia convention
        # edges_x has 11 elements → nx = 10 columns
        # edges_y has 6 elements → ny = 5 rows
        noise_map = ones(Float64, 5, 10) .* 1.2  # (ny, nx) = (5, 10)
        cam2 = SCMOSCamera(edges_x, edges_y, readnoise=noise_map)
        @test size(cam2.readnoise) == (5, 10)
    end

    @testset "Type stability" begin
        # Float32
        cam32 = SCMOSCamera(10, 10, 0.1f0, 1.6f0)
        @test eltype(cam32.pixel_edges_x) === Float32
        @test eltype(cam32.pixel_edges_y) === Float32
        @test cam32.offset === 0.0f0
        @test cam32.readnoise === 1.6f0

        # Float64
        cam64 = SCMOSCamera(10, 10, 0.1, 1.6)
        @test eltype(cam64.pixel_edges_x) === Float64
        @test cam64.offset === 0.0

        # Matrix type matching
        noise_map32 = ones(Float32, 10, 10)
        cam_mat32 = SCMOSCamera(10, 10, 0.1f0, noise_map32)
        @test eltype(cam_mat32.readnoise) === Float32
    end

    @testset "Dimension validation" begin
        # Wrong matrix size should error
        wrong_size_map = ones(Float64, 5, 5)
        @test_throws DimensionMismatch SCMOSCamera(10, 10, 0.1, wrong_size_map)
        @test_throws DimensionMismatch SCMOSCamera(10, 10, 0.1, 1.5, gain=wrong_size_map)
        @test_throws DimensionMismatch SCMOSCamera(10, 10, 0.1, 1.5, offset=wrong_size_map)
        @test_throws DimensionMismatch SCMOSCamera(10, 10, 0.1, 1.5, qe=wrong_size_map)
    end

    @testset "Matrix convention (ny, nx) for rectangular cameras" begin
        # Rectangular camera: 512 columns (x), 256 rows (y)
        # Matrix must be (ny, nx) = (256, 512) following Julia [row, col] convention
        nx, ny = 512, 256

        # Create noise map with a marker at known position
        noise_map = ones(Float64, ny, nx)  # (256, 512) = (rows, cols)
        noise_map[100, 300] = 5.0  # row 100, col 300 → pixel (x=300, y=100)

        cam = SCMOSCamera(nx, ny, 0.1, noise_map)
        @test size(cam.readnoise) == (ny, nx)
        @test size(cam.readnoise) == (256, 512)

        # Verify semantic access: map[y, x] gives value for pixel at (x, y)
        @test cam.readnoise[100, 300] == 5.0

        # Transposed matrix should fail
        wrong_map = ones(Float64, nx, ny)  # (512, 256) - WRONG
        @test_throws DimensionMismatch SCMOSCamera(nx, ny, 0.1, wrong_map)
    end

    @testset "Realistic use cases" begin
        # ORCA-Flash4.0 V3
        cam_flash = SCMOSCamera(
            2048, 2048, 0.065,
            1.6,
            offset = 100.0,
            gain = 0.46,
            qe = 0.72
        )
        @test length(cam_flash.pixel_edges_x) == 2049
        @test cam_flash.readnoise === 1.6
        @test cam_flash.gain === 0.46

        # Low-noise camera, 4096 × 2304 pixels, 0.077 µm at the sample
        cam_quest = SCMOSCamera(4096, 2304, 0.077, 0.27, gain=0.5, qe=0.85)
        @test cam_quest.readnoise === 0.27
        @test cam_quest.qe === 0.85

        # With per-pixel calibration
        nx, ny = 512, 512
        readnoise_map = randn(nx, ny) .* 0.2 .+ 1.5  # ~1.5 ± 0.2 e⁻ rms
        gain_map = randn(nx, ny) .* 0.05 .+ 0.5      # ~0.5 ± 0.05 e⁻/ADU
        qe_map = randn(nx, ny) .* 0.02 .+ 0.85       # ~0.85 ± 0.02

        cam_calibrated = SCMOSCamera(
            nx, ny, 0.1, readnoise_map,
            offset = 100.0,
            gain = gain_map,
            qe = qe_map
        )
        @test size(cam_calibrated.readnoise) == (nx, ny)
        @test size(cam_calibrated.gain) == (nx, ny)
        @test cam_calibrated.offset === 100.0  # Scalar
    end

    @testset "Display methods" begin
        # Compact display (scalar)
        cam = SCMOSCamera(512, 512, 0.1, 1.6)
        str = sprint(show, cam)
        @test contains(str, "SCMOSCamera{Float64}")
        @test contains(str, "512×512")
        @test contains(str, "0.1μm")

        # Detailed display
        io = IOBuffer()
        show(io, MIME("text/plain"), cam)
        detailed = String(take!(io))
        @test contains(detailed, "SCMOSCamera{Float64}")
        @test contains(detailed, "Dimensions: 512 × 512 pixels")
        @test contains(detailed, "Pixel size: 0.1 μm")
        @test contains(detailed, "Offset: uniform")
        @test contains(detailed, "Gain: uniform")
        @test contains(detailed, "Read noise: uniform")
        @test contains(detailed, "QE: uniform")

        # With matrix parameters
        noise_map = ones(Float64, 10, 10)
        gain_map = ones(Float64, 10, 10)
        cam_matrix = SCMOSCamera(10, 10, 0.1, noise_map,
                                 offset=100.0, gain=gain_map, qe=0.85)
        io = IOBuffer()
        show(io, MIME("text/plain"), cam_matrix)
        detailed_matrix = String(take!(io))
        @test contains(detailed_matrix, "Offset: uniform")
        @test contains(detailed_matrix, "Gain: per-pixel")
        @test contains(detailed_matrix, "Read noise: per-pixel")
        @test contains(detailed_matrix, "QE: uniform")

        # Rectangular pixels
        cam_rect = SCMOSCamera(512, 256, (0.1, 0.15), 1.8)
        str_rect = sprint(show, cam_rect)
        @test contains(str_rect, "0.1×0.15μm")
    end

    # Arguments of any real number type are promoted to one camera type; 0.1.0 refused a whole
    # number or a mix of Float32 and Float64 with an UndefVarError, TypeError or MethodError.
    @testset "Number types are promoted" begin
        c = SCMOSCamera(64, 64, 0.1, 1.6; offset = 100, gain = 2, qe = 1)
        @test c isa SCMOSCamera{Float64}
        @test c.offset === 100.0 && c.gain === 2.0 && c.qe === 1.0
        c = SCMOSCamera(64, 64, 0.1, 2)
        @test c isa SCMOSCamera{Float64} && c.readnoise === 2.0
        c = SCMOSCamera(64, 64, 0.1f0, 1.6)
        @test c isa SCMOSCamera{Float64} && c.readnoise === 1.6
        @test c.pixel_edges_x[2] == Float64(0.1f0)
        m32 = fill(1.5f0, 64, 64)
        c = SCMOSCamera(64, 64, 0.1, m32)
        @test c isa SCMOSCamera{Float64} && c.readnoise isa Matrix{Float64} && c.readnoise == m32
        @test SCMOSCamera(10, 10, (0.1f0, 0.2), 1.6f0) isa SCMOSCamera{Float64}

        # All Float32 stays Float32, whole numbers included; a map of type T is stored as given
        c = SCMOSCamera(64, 64, 0.1f0, m32; offset = 100, gain = 0.5f0)
        @test c isa SCMOSCamera{Float32}
        @test c.readnoise === m32 && c.offset === 100.0f0 && c.qe === 1.0f0
        @test SCMOSCamera(10, 10, (0.1f0, 0.2f0), 1.6f0) isa SCMOSCamera{Float32}
        @test @inferred(SCMOSCamera(64, 64, 0.1f0, 1.6f0; offset = 100)) isa SCMOSCamera{Float32}

        # A call of one number type gives what 0.1.0 gave, whole numbers included
        c = SCMOSCamera(10, 10, 0.1, 1.6)
        @test c.offset === 0.0 && c.gain === 1.0 && c.qe === 1.0
        @test c.pixel_edges_x == collect(range(0.0, 10 * 0.1, length = 11))
        c = SCMOSCamera(10, 10, 1, 2)
        @test c isa SCMOSCamera{Int} && c.pixel_edges_x == collect(0:10) && c.readnoise === 2
        @test c.offset === 0 && c.gain === 1 && c.qe === 1
        @test SCMOSCamera(4, 2, (1, 2), 2).pixel_edges_y == [0, 2, 4]
        @test SCMOSCamera(4, 4, Int16(1), Int16(2)) isa SCMOSCamera{Int16}
        @test SCMOSCamera(4, 4, 1, 2; offset = 1.5) isa SCMOSCamera{Float64}
        # Whole-number edges are exact, and an edge that does not fit throws
        @test SCMOSCamera(2, 2, 2^53 + 1, 1).pixel_edges_x == [0, 2^53 + 1, 2 * (2^53 + 1)]
        @test SCMOSCamera(3, 1, Int8(40), Int8(2)).pixel_edges_x == Int8[0, 40, 80, 120]
        @test_throws OverflowError SCMOSCamera(2, 2, Int8(100), Int8(1))
        # A whole number the promoted type cannot hold exactly throws (a Float16 holds 2048,
        # not 2049): edges, pixel size, calibration values and maps alike
        @test SCMOSCamera([2047, 2048], [0, 1]; readnoise = Float16(1)).pixel_edges_x == Float16[2047, 2048]
        @test_throws InexactError SCMOSCamera([2048, 2049], [0, 1]; readnoise = Float16(1))
        @test_throws InexactError SCMOSCamera(1, 1, 2049, Float16(1))
        @test_throws InexactError SCMOSCamera(1, 1, Float16(0.1), Float16(1); offset = 2049)
        @test_throws InexactError SCMOSCamera(1, 1, Float16(0.1), [2049;;])
        # and edges generated from a whole-number pixel size
        @test SCMOSCamera(2048, 1, 1, Float16(1)).pixel_edges_x == Float16.(0:2048)
        @test_throws InexactError SCMOSCamera(4096, 1, 1, Float16(1))
        @test_throws InexactError SCMOSCamera(1, 1, (2049, 1), Float16(1))
        # whole numbers given as Rationals are held exactly too; a fraction is rounded, as before
        @test_throws InexactError SCMOSCamera([2048//1, 2049//1], [0//1, 1//1]; readnoise = Float16(1))
        @test_throws InexactError SCMOSCamera(1, 1, 2049//1, Float16(1))
        @test SCMOSCamera(1, 1, 1//10, 1.0).pixel_edges_x == [0.0, 0.1]
        # a generated grid whose edges a narrow type rounds together, or past its range, throws,
        # in both cameras; the IdealCamera at 2048 pixels is exact
        @test_throws InexactError SCMOSCamera(4096, 1, Float16(0.065), 1)
        @test_throws InexactError SCMOSCamera(4096, 1, 16, Float16(1))
        @test_throws InexactError IdealCamera(4096, 1, Float16(1))
        @test IdealCamera(2048, 1, Float16(1)).pixel_edges_x == Float16.(0:2048)
        # a fractional Rational is rounded once, on Julia 1.10 too (its parts are not converted
        # first: 100000 is past Float16's range)
        c = SCMOSCamera(128, 1, 6501//100000, Float16(1); gain = 100001//100000)
        @test c.gain === Float16(1) && isapprox(c.pixel_edges_x[2], 0.06501; atol = 1e-4)
        @test all(diff(c.pixel_edges_x) .> 0)
        @test SCMOSCamera(1, 1, Float16(0.1), [100001//100000;;]).readnoise == Float16[1;;]
        # a Rational meeting a BigFloat is converted at BigFloat's precision; one meeting a
        # Float64 is rounded once whatever BigFloat's precision
        @test SCMOSCamera(4, 4, 1//10, big(1.5)).pixel_edges_x[2] == big(1) / 10
        @test setprecision(() -> SCMOSCamera(4, 4, 0.5, 1.0; gain = 1//10).gain, BigFloat, 8) === 0.1
        # each part of the generated-edge check: exact for a whole-number pixel size (edges that
        # still increase), finite, the endpoint; a type that is not a float is not checked
        @test_throws InexactError SCMOSCamera(1000, 1, 3, Float16(1))
        @test_throws InexactError IdealCamera(1000, 1, Float16(3))
        @test_throws InexactError IdealCamera(4, 4, Inf)
        @test_throws InexactError SCMOSCamera(70000, 1, Float16(1.5), Float16(1))
        @test SCMOSCamera(4, 1, 1//2, 1).pixel_edges_x == [0, 1//2, 1, 3//2, 2]
        @test_throws InexactError compute_bin_edges(1:4, 1:4, NaN)
        # a Rational is rounded once to the nearest value, whatever BigFloat's precision: an
        # exactly representable gain stays exact, and a near tie rounds the right way
        q = Rational(0.065)
        @test setprecision(() -> SCMOSCamera(10, 1, 0.1, 1; gain = q).gain, BigFloat, 24) === 0.065
        @test SCMOSCamera(1, 1, 0.1f0, 1f0; gain = 1073741887//1073741823).gain === nextfloat(1f0)
        # a positive pixel size that becomes 0 in `T` throws; an integer edge past `T` overflows
        @test_throws InexactError SCMOSCamera(3, 1, 1//100_000_000, Float16(1))
        @test_throws OverflowError SCMOSCamera(100, 1, Int8(2), Int8(1))
        # an abstract element type keeps working, and a view's fresh copy is kept
        @test SCMOSCamera(Real[0, 1], Real[0, 1]; readnoise = [2.0;;]).readnoise == [2.0;;]
        mv = view(fill(1.5f0, 2, 2), :, :)
        @test SCMOSCamera(2, 2, 0.1f0, mv).readnoise == fill(1.5f0, 2, 2)
        # whole-number edges in any float type, BigFloat included, as in 0.1.0
        @test SCMOSCamera(49, 1, big(1.0), big(1.0)).pixel_edges_x == big.(0:49)
        # an integer map that refuses element reads is read once, in bulk
        @test SCMOSCamera(2, 2, 0.1f0, NoScalarMatrix(fill(UInt16(100), 2, 2))).readnoise == fill(100f0, 2, 2)
        # a map of floats is copied once, never read element by element (a device array)
        m = NoScalarMatrix(fill(1.6f0, 2, 2))
        @test SCMOSCamera(2, 2, 0.1f0, m).readnoise == fill(1.6f0, 2, 2)
        # A union of float types promotes; counts below 0 and missing edges are refused
        v = Union{Float32,Float64}[0f0, 1.0]
        @test SCMOSCamera(v, v; readnoise = 1f0) isa SCMOSCamera{Float64}
        @test SCMOSCamera(1, 1, 0.1, Union{Float32,Float64}[1f0;;]) isa SCMOSCamera{Float64}
        @test_throws ArgumentError SCMOSCamera(-1, 2, 1, 1)
        @test_throws ArgumentError SCMOSCamera(Float64[], [0.0, 1.0]; readnoise = 1.0)
        @test_throws ArgumentError IdealCamera(-1, 2, 0.1)
        @test_throws ArgumentError IdealCamera(2, -1, (0.1, 0.2))
        # IdealCamera's whole-number edges are checked too
        @test IdealCamera(3, 1, Int8(40)).pixel_edges_x == Int8[0, 40, 80, 120]
        @test_throws OverflowError IdealCamera(4, 1, Int8(40))
        @test_throws OverflowError IdealCamera(4096, 1, Int16(10))
        # Edges and maps with other indices are taken in order
        zv = ZeroBasedVector([0.0, 0.1, 0.2])
        c = SCMOSCamera(zv, zv; readnoise = ZeroBasedMatrix(fill(1.5, 2, 2)))
        @test c.pixel_edges_x == [0.0, 0.1, 0.2] && c.readnoise == fill(1.5, 2, 2)

        # The edges form promotes the same way, and takes any vector of edges
        ex32 = collect(range(0.0f0, 1.0f0, length = 11))
        c = SCMOSCamera(ex32, collect(range(0.0, 1.0, length = 11)); readnoise = 1)
        @test c isa SCMOSCamera{Float64} && c.readnoise === 1.0 && c.pixel_edges_x == Float64.(ex32)
        c = SCMOSCamera(ex32, copy(ex32); readnoise = 1.6f0)
        @test c isa SCMOSCamera{Float32} && c.pixel_edges_x === ex32
        @test SCMOSCamera(0:0.1:1, 0:0.1:1; readnoise = 1.6) isa SCMOSCamera{Float64}

        # A map of another matrix type is stored as a Matrix{T}
        c = SCMOSCamera(4, 2, 0.1, view(fill(2.0, 2, 8), :, 1:4))
        @test c.readnoise isa Matrix{Float64} && c.readnoise == fill(2.0, 2, 4)

        # A value that is not a number or a map of numbers, or a map of the wrong size, still fails
        @test_throws TypeError SCMOSCamera(4, 4, 0.1, 1.6; offset = "100")
        @test_throws DimensionMismatch SCMOSCamera(4, 4, 0.1, 1.6; gain = fill(1, 3, 3))
    end
end
