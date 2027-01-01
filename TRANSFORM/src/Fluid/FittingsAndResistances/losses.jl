export AbstractLoss, FixedLoss, Bend, Cone, SpacerGrid, sudden_change, miter_bend_loss, orifice_loss

"""
    AbstractLoss

The pressure loss of a fitting, `K * rho * v^2 / 2`. A new one defines `loss_coefficients(option, parameters, Re_a, Re_b)`, the
coefficients K for flow from `a` to `b` and back, and `loss_section(option, parameters)`, the flow area and the diameter that the velocity and the
Reynolds numbers are for. `Re_a` is for the fluid that would enter at `a`.
"""
abstract type AbstractLoss end
circle(diameter) = (; area = π / 4 * diameter^2, diameter)
loss_section(::AbstractLoss, parameters) = circle(parameters.diameter)

"""
    FixedLoss(K; diameter, K_back = K)
    FixedLoss(K; area, K_back = K)

The same coefficient at every flow rate: `K` from `a` to `b` and `K_back` the other way, for the velocity in the given section. About 0.5
where a pipe starts at a large vessel with a sharp edge, and 1 where it ends in one. See also [`miter_bend_loss`](@ref), [`orifice_loss`](@ref) and
[`sudden_change`](@ref). TRANSFORM: `Entrance`, `Exit`, `MiterBend`, `Orifice`, `PerforatedPlate`.
"""
struct FixedLoss <: AbstractLoss
    K::Float64
    K_back::Float64
    area::Float64
    function FixedLoss(K; K_back = K, diameter = nothing, area = nothing)
        (diameter === nothing) == (area === nothing) && throw(ArgumentError("give either a diameter or an area"))
        return new(K, K_back, area === nothing ? circle(diameter).area : area)
    end
end
loss_section(::FixedLoss, parameters) = (; parameters.area, diameter = 1.0) # no Reynolds number needed
loss_coefficients(::FixedLoss, parameters, Re_a, Re_b) = (parameters.K, parameters.K_back)

"    miter_bend_loss(angle)\n\nK of two pipes joined at a sharp angle in rad, up to 150°: how far the flow turns (Rennels and Hudson, 2012)."
miter_bend_loss(angle) = 0.42 * sin(abs(angle) / 2) + 2.56 * sin(abs(angle) / 2)^3

"    orifice_loss(open)\n\nK of a thin plate with sharp holes in a pipe, for the velocity in the pipe: `open` is the area of the holes over that of the pipe (Idelchik, 1966)."
orifice_loss(open) = ((1 + 0.707 * sqrt(1 - open) - open) / open)^2

"""
    sudden_change(; diameter_a, diameter_b)

A [`FixedLoss`](@ref) where the pipe changes its diameter in a step, for turbulent flow (Idelchik). TRANSFORM: `SharpEdgedAdaptor`, which has tables for
Reynolds numbers below 10 000 too.
"""
function sudden_change(; diameter_a, diameter_b)
    ratio = (min(diameter_a, diameter_b) / max(diameter_a, diameter_b))^2
    widening, narrowing = (1 - ratio)^2, 0.5 * (1 - ratio)^0.75
    K, K_back = diameter_a < diameter_b ? (widening, narrowing) : (narrowing, widening)
    return FixedLoss(K; K_back, diameter = min(diameter_a, diameter_b))
end

"""
    Bend(; diameter, radius = 1.5diameter, angle = π / 2, roughness = 0)

A smooth bend of a round pipe: `radius` in m to the centre of the pipe, `angle` in rad. Includes the wall friction along the bend (Rennels and Hudson, 2012).
TRANSFORM: `Elbow`.
"""
struct Bend <: AbstractLoss
    diameter::Float64
    radius::Float64
    angle::Float64
    roughness::Float64
    Bend(; diameter, radius = 1.5diameter, angle = π / 2, roughness = 0) = new(diameter, radius, angle, roughness)
end
loss_coefficients(::Bend, (; diameter, radius, angle, roughness), Re_a, Re_b) =
    map(Re -> bend_loss(Re, diameter, radius, angle, roughness), (Re_a, Re_b))
@noinline function bend_loss(Re, diameter, radius, angle, roughness)
    f = friction_factor(Re, roughness / diameter)
    s, r = sin(abs(angle) / 2), radius / diameter
    return f * abs(angle) * r + (0.1 + 2.4f) * s + 6.6f * (sqrt(s) + s) / r^(4 * abs(angle) / π)
end
@register_symbolic bend_loss(Re, diameter, radius, angle, roughness)

"""
    Cone(; diameter_a, diameter_b, half_angle, roughness = 0)

A round pipe that widens or narrows gradually. `half_angle` in rad is between the wall and the axis (Rennels and Hudson, 2012). TRANSFORM: `SmoothAdaptor`.
"""
struct Cone <: AbstractLoss
    diameter_a::Float64
    diameter_b::Float64
    half_angle::Float64
    roughness::Float64
    Cone(; diameter_a, diameter_b, half_angle, roughness = 0) = new(diameter_a, diameter_b, half_angle, roughness)
end
loss_section(::Cone, parameters) = circle(min(parameters.diameter_a, parameters.diameter_b))
loss_coefficients(::Cone, (; diameter_a, diameter_b, half_angle, roughness), Re_a, Re_b) =
    cone_loss(Re_a, diameter_a, diameter_b, half_angle, roughness), cone_loss(Re_b, diameter_b, diameter_a, half_angle, roughness)
@noinline function cone_loss(Re, from, to, half_angle, roughness)
    from == to && return zero(Re)
    small = min(from, to)
    b = small / max(from, to)
    s = sin(half_angle)
    friction = friction_factor(Re, roughness / small) * (1 - b^4) / 8s
    if from > to
        l = 1 + 0.622 * (2half_angle / π)^0.8 * (1 - 0.215b^2 - 0.785b^5)
        return friction + 0.0696s * (1 - b^5) * l^2 + (l - 1)^2
    end
    degrees = rad2deg(2half_angle)
    wide = b < 0.5 ? 3.28 * (0.0625 - b^4) : 0.0
    K = if degrees <= 20
        8.3 * tan(half_angle)^1.75
    elseif degrees <= 60
        1.366 * sqrt(sin(2π * (degrees - 15) / 180)) - 0.17 - wide * sqrt((degrees - 20) / 40)
    else # without friction in the source
        friction = zero(friction)
        1.205 - wide - (b < 0.5 ? 12.8b^6 : 0.2) * sqrt((degrees - 60) / 120)
    end
    return K * (1 - b^2)^2 + friction
end
@register_symbolic cone_loss(Re, from, to, half_angle, roughness)

"""
    SpacerGrid(; blockage, area, diameter)

A grid that holds the rods of a bundle and blocks the part `blockage` of its flow area, 0.15 to 0.5 (Rehme, 1973, in the fit of Cigarini and Dalle
Donne). `diameter` is the hydraulic diameter of the bundle. Up to a blockage of about 0.2 the loss falls a little while the flow rises, near a Reynolds number of 1400:
there up to three flows belong to one pressure loss. Where that matters set the flow, or put a `FluidInertia` next to it. TRANSFORM: `SpacerGrid`.
"""
struct SpacerGrid <: AbstractLoss
    blockage::Float64
    area::Float64
    diameter::Float64
    SpacerGrid(; blockage, area, diameter) = new(blockage, area, diameter)
end
loss_section(::SpacerGrid, parameters) = (; parameters.area, parameters.diameter)
loss_coefficients(::SpacerGrid, parameters, Re_a, Re_b) = map(Re -> grid_loss(Re, parameters.blockage), (Re_a, Re_b))
@noinline grid_loss(Re, blockage) = min((3.5 + 73.14 / Re^0.264 + 2.79e10 / Re^2.79) * blockage^2, 2)
@register_symbolic grid_loss(Re, blockage)

"Darcy friction factor: laminar below Re = 2300, by Swamee and Jain above 4000, as in TRANSFORM's fittings."
function friction_factor(Re, Delta)
    turbulent = 0.25 / log10(Delta / 3.7 + 5.74 / Re^0.9)^2
    return splice_tanh(turbulent, 64 / Re, Re - 3150, 850)
end
