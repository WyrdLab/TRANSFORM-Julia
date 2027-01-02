export AbstractLoss, FixedLoss, Bend, Cone, SpacerGrid, SuddenChange, PipeLoss, miter_bend_loss, orifice_loss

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
where a pipe starts at a large vessel with a sharp edge, and 1 where it ends in one. See also [`miter_bend_loss`](@ref) and [`orifice_loss`](@ref). TRANSFORM: `Entrance`, `Exit`, `MiterBend`, `Orifice`, `PerforatedPlate`.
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
    SuddenChange(; diameter_a, diameter_b)

The pipe changes its diameter in a step (Idelchik): tables up to a Reynolds number of 3500 where it widens and 10 000 where it narrows, and the formulas for turbulent flow above.
TRANSFORM: `SharpEdgedAdaptor`, `K_suddenExpansion`, `K_suddenContraction` without their correction factors. The Reynolds number does not fall below 10, see [`Fitting`](@ref).
"""
struct SuddenChange <: AbstractLoss
    diameter_a::Float64
    diameter_b::Float64
    SuddenChange(; diameter_a, diameter_b) = new(diameter_a, diameter_b)
end
loss_section(::SuddenChange, parameters) = circle(min(parameters.diameter_a, parameters.diameter_b))
loss_coefficients(::SuddenChange, (; diameter_a, diameter_b), Re_a, Re_b) = step_loss(Re_a, diameter_a, diameter_b), step_loss(Re_b, diameter_b, diameter_a)
@noinline function step_loss(Re, from, to)
    ratio = (min(from, to) / max(from, to))^2
    rest = ratio > 0.6 ? (1 - ratio) / 0.4 : 1.0 # above the last row of the tables the loss falls to 0 at equal areas
    from > to && return splice_tanh(0.5 * (1 - ratio)^0.75, NARROWING(ratio, Re) * rest^0.75, Re - 1.0e4, 1.0e3)
    # Between 2000 and 3000 a straight line can fall faster than Re^-2: the loss would fall while the flow rises. There, and where the formula takes over, K falls with Re^-1.9 at most
    K(Re) = WIDENING(ratio, Re)
    K2, K3 = K(2000), max(K(3000), K(2000) * (2 / 3)^1.9)
    widening = Re <= 2000 ? K(Re) : Re < 3000 ? min(K2 + (K3 - K2) * (Re - 2000) / 1000, K3 * (3000 / Re)^1.9) : max(K(Re), K3 * (3000 / Re)^1.9)
    k = splice_tanh((1 - ratio)^2, widening * rest^2, Re - 3500, 200)
    return Re > 3000 ? max(k, K3 * rest^2 * (3000 / Re)^1.9) : k
end
@register_symbolic step_loss(Re, from, to)
# Rows: small over large area; columns: Reynolds number (diagrams 4.1 and 4.10)
const NARROWING = Table(
    0.1:0.1:0.6, [10, 20, 30, 40, 50, 100, 200, 500, 1000, 2000, 4000, 5000, 10000, 20000],
    [
        5 3.2 2.4 2 1.8 1.3 1.04 0.82 0.64 0.5 0.8 0.75 0.5 0.45
        5 3.1 2.3 1.84 1.62 1.2 0.95 0.7 0.5 0.4 0.6 0.6 0.4 0.4
        5 2.95 2.15 1.7 1.5 1.1 0.85 0.6 0.44 0.3 0.55 0.55 0.35 0.35
        5 2.8 2 1.6 1.4 1 0.78 0.5 0.35 0.25 0.45 0.5 0.3 0.3
        5 2.7 1.8 1.46 1.3 0.9 0.65 0.42 0.3 0.2 0.4 0.42 0.25 0.25
        5 2.6 1.7 1.35 1.2 0.8 0.56 0.35 0.24 0.15 0.35 0.35 0.2 0.2
    ]; hold = true,
)
const WIDENING = Table(
    0.1:0.1:0.6, [10, 15, 20, 30, 40, 50, 100, 200, 500, 1000, 2000, 3000, 3500],
    [
        3.1 3.2 3 2.4 2.15 1.95 1.7 1.65 1.7 2 1.6 1 0.81
        3.1 3.2 2.8 2.2 1.85 1.65 1.4 1.3 1.3 1.6 1.25 0.7 0.64
        3.1 3.1 2.6 2 1.6 1.4 1.2 1.1 1.1 1.3 0.95 0.6 0.5
        3.1 3 2.4 1.8 1.5 1.3 1.1 1 0.85 1.05 0.8 0.4 0.36
        3.1 2.8 2.3 1.65 1.35 1.15 0.9 0.75 0.65 0.9 0.65 0.3 0.25
        3.1 2.7 2.15 1.55 1.25 1.05 0.8 0.6 0.4 0.6 0.5 0.2 0.16
    ]; hold = true,
)

"""
    PipeLoss(; diameter, length, roughness = 2.5e-5, K = 0, K_back = K)
    PipeLoss(; section, length, ...)

A pipe too short or too small to have a volume: wall friction and the coefficient `K` of what is in it, for flow from `a` to `b`, and `K_back`. For a pipe that is not round give its
[`CrossSection`](@ref). Laminar down to zero flow. In a compiled model a round pipe is as wide as its `diameter`; of
another section change `diameter` and `area` together, for a section of the same shape only. TRANSFORM: `PipeLoss` with its geometries, `GenericPipe` without volumes.
"""
struct PipeLoss <: AbstractLoss
    section::CrossSection
    area::Float64
    diameter::Float64
    length::Float64
    roughness::Float64
    K::Float64
    K_back::Float64
    PipeLoss(; diameter = nothing, section = CrossSection(:circle; diameter), length, roughness = 2.5e-5, K = 0, K_back = K) =
        new(section, section.area, 4 * section.area / section.perimeter, length, roughness, K, K_back)
end
function fitting_m_flow(loss::PipeLoss, p, dp, a, b, m_flow, dp_small)
    area = isapprox(loss.area, π / 4 * loss.diameter^2; rtol = 1.0e-12) ? π / 4 * p.diameter^2 : p.area # so that a round pipe can be changed by its diameter
    return law_m_flow(loss.section, [dp, a.rho, b.rho, a.mu, b.mu, p.length, p.diameter, area, p.roughness, p.K, p.K_back])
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

# The flow for a pressure loss, from the coefficients above
function fitting_m_flow(option::AbstractLoss, loss, dp, a, b, m_flow, dp_small)
    section = loss_section(option, loss)
    # At least 10: a coefficient that grows without limit towards no flow would undo the rounding at 0
    reynolds(mu) = max(10.0, abs(m_flow) * section.diameter / (section.area * mu))
    K, K_back = loss_coefficients(option, loss, reynolds(a.mu), reynolds(b.mu))
    small(K) = max(K, 1.0e-6) # a fitting without loss would divide by 0
    return section.area * signed_root(dp, 2 * a.rho / small(K), 2 * b.rho / small(K_back), dp_small)
end
