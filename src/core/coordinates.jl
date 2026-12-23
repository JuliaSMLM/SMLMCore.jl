"""
    pixel_to_physical(px, py, pixel_size) -> (x, y)

Convert pixel coordinates to positions in µm, for square pixels of `pixel_size` µm at the sample
with the camera's edges starting at 0.

Pixel coordinates are 1-based: `px` is the column and `py` the row, and `(1, 1)` is the center
of the top-left pixel, so `x = (px - 0.5) * pixel_size`. The result has `pixel_size`'s type, so
`pixel_size` must be a float. For rectangular pixels or a camera with its own edges, use
[`get_pixel_centers`](@ref). [Pixels and coordinates](@ref) gives the convention.

# Example
```jldoctest
julia> pixel_to_physical(1, 1, 0.1)   # the center of the top-left pixel
(0.05, 0.05)

julia> pixel_to_physical(10.5, 3, 0.1)
(1.0, 0.25)
```

# See also
[`physical_to_pixel`](@ref), [`physical_to_pixel_index`](@ref)
"""
function pixel_to_physical(px::Real, py::Real, pixel_size::T) where T
    x_physical = T((px - 0.5) * pixel_size)
    y_physical = T((py - 0.5) * pixel_size)
    return (x_physical, y_physical)
end

"""
    physical_to_pixel(x, y, pixel_size) -> (px, py)

Convert a position in µm to pixel coordinates, the inverse of [`pixel_to_physical`](@ref), for
square pixels of `pixel_size` µm at the sample with the camera's edges starting at 0.

`px` is the column and `py` the row, 1-based, and `(1, 1)` is the center of the top-left pixel,
so `px = x / pixel_size + 0.5`; the camera's corner, `(0, 0)` µm, is at `(0.5, 0.5)`. Each
coordinate is computed on its own. It has the type of `x / pixel_size` and is computed as
`x / pixel_size + 0.5` in that type, as in 0.1.0 (Float32 inputs give Float32, `Int` inputs
Float64, a `BigInt` BigFloat), except when the position or the pixel size is a `Rational` and
the other is a `Rational` or an integer: then it is a `Float64`, as in SMLMData 0.7.1, the
`Float64` nearest the exact value, rounded once (0.7.1 rounded twice), and `Inf` or `-Inf` for
a `Rational` infinity. For the integer index of the pixel that holds a position, use
[`physical_to_pixel_index`](@ref).

# Example
```jldoctest
julia> physical_to_pixel(0.05, 0.25, 0.1)
(1.0, 3.0)
```
"""
function physical_to_pixel(x::Real, y::Real, pixel_size::Real)
    # (0, 0) µm is the top-left corner of pixel (1, 1), at pixel coordinate (0.5, 0.5).
    return (_pixel_coordinate(x, pixel_size), _pixel_coordinate(y, pixel_size))
end

# `x / p + 1/2`. The half is converted to the quotient's type, so a Float32 input gives a Float32
# result. With only Rationals and integers, the exact value (in BigInt, so nothing overflows)
# rounded once to the nearest Float64.
_pixel_coordinate(x::Real, p::Real) = (q = x / p; q + oftype(q, 0.5))
_pixel_coordinate(x::Rational, p::Union{Integer,Rational}) =
    _nearest_float64(Rational{BigInt}(x) / p + big(1) // 2)
_pixel_coordinate(x::Integer, p::Rational) = _nearest_float64(Rational{BigInt}(x) / p + big(1) // 2)

# The Float64 nearest `q` (ties to even), from integers alone, so it does not depend on
# BigFloat's precision (`_nearest_float`, src/types/cameras.jl).
_nearest_float64(q::Rational{BigInt}) = _nearest_float(Float64, q)

"""
    physical_to_pixel_index(x, y, pixel_size) -> (px, py)

Return the 1-based (column, row) index of the pixel that contains the position, for square
pixels of `pixel_size` µm with the camera's edges starting at 0.

Along each axis, pixel `n` covers the half-open interval `[(n - 1)·pixel_size, n·pixel_size)`,
up to floating-point rounding: a position computed as `(n - 1) * pixel_size` can fall in pixel
`n - 1`. A position outside the camera gives an index outside `1:N`; the function does not check
bounds.

# Example
```jldoctest
julia> physical_to_pixel_index(0.0, 0.0, 0.1)   # the camera's corner is in pixel (1, 1)
(1, 1)

julia> physical_to_pixel_index(0.25, 0.05, 0.125)   # 0.25 µm is the left edge of pixel 3
(3, 1)

julia> physical_to_pixel_index(0.3, 0.05, 0.1)   # 0.3 / 0.1 rounds to just below 3
(3, 1)
```
"""
function physical_to_pixel_index(x::Real, y::Real, pixel_size::Real)
    return (floor(Int, x / pixel_size) + 1, floor(Int, y / pixel_size) + 1)
end

"""
    get_pixel_centers(cam::AbstractCamera) -> (centers_x, centers_y)

Return the positions (µm) of a camera's pixel centers along x and along y, each midway between
two edges.

It works for any camera with `pixel_edges_x` and `pixel_edges_y` fields, uniform or not, and
for rectangular pixels.

# Example
```jldoctest
julia> centers_x, centers_y = get_pixel_centers(IdealCamera(4, 3, (0.5, 0.25)));

julia> centers_x
4-element Vector{Float64}:
 0.25
 0.75
 1.25
 1.75

julia> centers_y
3-element Vector{Float64}:
 0.125
 0.375
 0.625
```
"""
function get_pixel_centers(cam::AbstractCamera)
    # Centers are midway between edges
    centers_x = [(cam.pixel_edges_x[i] + cam.pixel_edges_x[i+1])/2 for i in 1:length(cam.pixel_edges_x)-1]
    centers_y = [(cam.pixel_edges_y[i] + cam.pixel_edges_y[i+1])/2 for i in 1:length(cam.pixel_edges_y)-1]
    return centers_x, centers_y
end

"""
    get_pixel_sizes(cam::AbstractCamera) -> (size_x, size_y)

Return a camera's pixel size (µm) along x and along y, for a whole sensor or a crop.

Use it instead of `cam.pixel_edges_x[2] - cam.pixel_edges_x[1]`. Away from 0 each edge is rounded
in proportion to its value, so the first pixel's width in a crop is off by that rounding, and a
position computed from it is further off with every pixel. This function returns the first
pixel's width where that places the axis's last edge as closely as the edge is stored, and
otherwise the mean width along the axis. A whole-sensor [`IdealCamera`](@ref) with float edges
therefore gives exactly the pixel size it was built with; a [`SCMOSCamera`](@ref), whose stored
edges can differ from multiples of the pixel size by rounding, gives it to within
`2 * eps(pixel_size)`.

It works for any camera with `pixel_edges_x` and `pixel_edges_y`. The sizes have the edges' type,
or its float type for whole-number edges. Pixels are assumed uniform along each axis and this is
not checked: for uneven pixels the result is the mean size or, if it places the last edge, the
first pixel's width. A camera with no pixels along an axis throws an `ArgumentError`.

# Example
```jldoctest
julia> get_pixel_sizes(IdealCamera(512, 256, (0.1, 0.2)))
(0.1, 0.2)

julia> edges = IdealCamera(2048, 2048, 0.1f0).pixel_edges_x[1501:2001];   # columns 1501 to 2000

julia> crop = IdealCamera(edges, edges);

julia> crop.pixel_edges_x[2] - crop.pixel_edges_x[1]   # rounded edges
0.1000061f0

julia> get_pixel_sizes(crop)
(0.1f0, 0.1f0)
```

# See also
[`get_pixel_centers`](@ref)
"""
get_pixel_sizes(cam::AbstractCamera) =
    (_axis_pixel_size(cam.pixel_edges_x, "x"), _axis_pixel_size(cam.pixel_edges_y, "y"))

# The pixel size along one axis, computed in Float64 or wider so that narrow edges neither
# overflow nor round again.
function _axis_pixel_size(edges, axis)
    n = length(edges) - 1
    n >= 1 || throw(ArgumentError("the camera has no pixels along $axis, so no pixel size"))
    T = float(eltype(edges))
    W = promote_type(Float64, T)
    lo, hi = W(first(edges)), W(last(edges))
    width = W(edges[begin + 1]) - lo
    # The first width is the size if n of them reach the last edge to within its own rounding
    fits = abs(n * width - (hi - lo)) <= eps(T(max(abs(lo), abs(hi))))
    return T(fits ? width : (hi - lo) / n)
end
