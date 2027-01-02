export VesselShape, UprightCylinder, LyingCylinder, TankShape, Drum, vessel_volume, vessel_wall_area, liquid_level, level_area, wetted_area

"""
The shape of a [`Tank`](@ref) or a vessel with water and steam: [`UprightCylinder`](@ref), [`LyingCylinder`](@ref), [`TankShape`](@ref) or [`Drum`](@ref). Its sizes are numbers; other sizes need a new compilation.

- `vessel_volume(shape)` and `vessel_wall_area(shape)`: of the whole vessel, in m³ and m², inside.
- `liquid_level(shape, V)`: how high `V` m³ of liquid stand in it, in m above the bottom. `NaN` if they do not fit, or if there is less than nothing: the run then stops.
- `level_area(shape, level)`: the surface of the liquid in m²; `wetted_area(shape, level)`: the wall below it.
"""
abstract type VesselShape end

"    UprightCylinder(; diameter, height, V_inside = 0)\n\nA cylinder that stands on a flat bottom. `V_inside`: of it tubes or other parts take up this much above the liquid."
Base.@kwdef struct UprightCylinder <: VesselShape
    diameter::Float64
    height::Float64
    V_inside::Float64 = 0
end
"    LyingCylinder(; diameter, length, V_inside = 0)\n\nA cylinder on its side, with flat ends."
Base.@kwdef struct LyingCylinder <: VesselShape
    diameter::Float64
    length::Float64
    V_inside::Float64 = 0
end
"    TankShape(; heights, areas, V_inside = 0)\n\nAny upright tank with a round section: its `areas` in m² at the `heights` in m above the bottom, the first of them 0, and straight lines between them."
Base.@kwdef struct TankShape <: VesselShape
    heights::Vector{Float64}
    areas::Vector{Float64}
    V_inside::Float64 = 0
end
"""
    Drum(; parts, V_inside = 0, no_wall_below = nothing)
    Drum(; diameter, height, V_inside = 0)

An upright vessel of several pieces, from the bottom up, each `(shape, diameter, height)`: `:cylinder`, or `:bottom` and `:top` for half a ball, whose height is its radius. With `diameter` and `height` a cylinder that high between two
half balls; with the height 0 a ball.
If the lowest part belongs to something else, as in a drum on top of a reactor vessel, `no_wall_below` is the level in m from which on its wall counts for `wetted_area` and `vessel_wall_area`.
"""
struct Drum <: VesselShape
    parts::Vector{Tuple{Symbol, Float64, Float64}}
    V_inside::Float64
    no_wall_below::Union{Nothing, Float64}
end
Drum(; diameter = nothing, height = 0, parts = [(:bottom, diameter, diameter / 2), (:cylinder, diameter, height), (:top, diameter, diameter / 2)], V_inside = 0, no_wall_below = nothing) =
    Drum([(shape, d, shape == :cylinder ? h : d / 2) for (shape, d, h) in parts if shape != :cylinder || h > 0], V_inside, no_wall_below)

# For each shape: its height, and the volume, the surface and the wetted wall at a level inside it
vessel_height(s::UprightCylinder) = s.height
at_level(s::UprightCylinder, h) = (A = π / 4 * s.diameter^2; (A * h, A, A + π * s.diameter * h))
ceiling(s::UprightCylinder) = π / 4 * s.diameter^2

vessel_height(s::LyingCylinder) = s.diameter
function at_level(s::LyingCylinder, h)
    r = s.diameter / 2
    angle = acos(clamp(1 - h / r, -1, 1)) # half of the angle that the liquid covers
    half = sqrt(max(h * (2r - h), 0))
    section = r^2 * angle - (r - h) * half
    return section * s.length, 2 * half * s.length, 2 * section + 2 * r * angle * s.length
end
ceiling(::LyingCylinder) = 0.0

vessel_height(s::TankShape) = s.heights[end]
function at_level(s::TankShape, h)
    V, A, wall = zero(h), s.areas[1] * one(h), s.areas[1] * one(h)
    for (a, b, A_a, A_b) in zip(s.heights[1:(end - 1)], s.heights[2:end], s.areas[1:(end - 1)], s.areas[2:end])
        depth = h - a
        depth > 0 || break
        slope = (A_b - A_a) / (b - a)
        depth = min(depth, b - a)
        A = A_a + slope * depth
        V += (A_a + slope * depth / 2) * depth
        # The circumference is the root of 4π times the area, along the slanted wall
        u, u_a = sqrt(4π * A + slope^2), sqrt(4π * A_a + slope^2)
        wall += 2 / 3 * depth * (u^2 + u * u_a + u_a^2) / (u + u_a)
    end
    return V, A, wall
end
ceiling(s::TankShape) = s.areas[end]

vessel_height(s::Drum) = sum(h for (_, _, h) in s.parts)
function at_level(s::Drum, h)
    V, wall, bottom = zero(h), zero(h), 0.0
    A = (s.parts[1][1] == :bottom ? 0.0 : π / 4 * s.parts[1][2]^2) * one(h)
    wall += A
    for (shape, d, height) in s.parts
        x = h - bottom
        x > 0 || break
        x, r = min(x, height), d / 2
        V += shape == :cylinder ? π * r^2 * x : shape == :bottom ? π * x^2 * (r - x / 3) : π * x * (r^2 - x^2 / 3)
        A = shape == :cylinder ? π * r^2 * one(x) : shape == :bottom ? π * x * (2r - x) : π * (r^2 - x^2)
        wall += π * d * x
        bottom += height
    end
    s.no_wall_below === nothing || (wall = max(wall - drum_wall(s, s.no_wall_below), 0))
    return V, A, wall
end
drum_wall(s::Drum, h) = at_level(Drum(s.parts, s.V_inside, nothing), h)[3]
ceiling(s::Drum) = s.parts[end][1] == :cylinder ? π / 4 * s.parts[end][2]^2 : 0.0

vessel_volume(s::VesselShape) = at_level(s, vessel_height(s))[1]
vessel_wall_area(s::VesselShape) = at_level(s, vessel_height(s))[3] + ceiling(s)
# Beyond both ends by a millionth, for the rounding of the solver
inside(s, level) = clamp(level, zero(level), vessel_height(s) * one(level))
level_area(s::VesselShape, level) = max(at_level(s, inside(s, level))[2], 1.0e-6 * vessel_volume(s) / vessel_height(s))
wetted_area(s::VesselShape, level) = at_level(s, inside(s, level))[3]
function liquid_level(s::VesselShape, V)
    full, top = vessel_volume(s), vessel_height(s)
    -1.0e-6 * full <= plain(V) <= (1 + 1.0e-6) * full || return oftype(float(V), NaN)
    V = clamp(V, zero(V), full * one(V))
    low, high = 0.0, top
    for _ in 1:60 # the level as a number, then one step of Newton for the derivative
        middle = (low + high) / 2
        at_level(s, middle)[1] < plain(V) ? (low = middle) : (high = middle)
    end
    return high + (V - at_level(s, high)[1]) / level_area(s, high)
end
@register_symbolic liquid_level(s::VesselShape, V)
@register_symbolic level_area(s::VesselShape, level)
@register_symbolic wetted_area(s::VesselShape, level)
