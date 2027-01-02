export AbstractFriction, WallFriction, LinearFriction, segment_m_flow, serghides, laminar_friction, wire_wrap_friction, wire_wrap_channels, two_phase_multiplier

"""
    AbstractFriction

How the flow through a pipe segment follows from its friction loss. A new one defines
`segment_m_flow(friction, parameters, dp, a, b, g)`: the mass flow rate for the friction loss `dp`, with `a` and `b` the
fluid on both sides (`medium`, `p`, `rho`, `mu`, the temperature `T_wall` of the wall there) and `g` the segment (`length`, its `share` of the pipe, `diameter`, `area`, `roughness`). `parameters` holds the
numbers of the option, as parameters of the model.
"""
abstract type AbstractFriction end

"""
    WallFriction(law = nothing; properties = :upstream)

Laminar and turbulent flow in a rough pipe, [`friction_m_flow`](@ref), also of boiling water. The density and viscosity are
those of the side the fluid comes from, or with `properties = :mean` the mean of both sides. Take the mean where a fluid boils
or condenses and the flow may stop or turn around: the density upstream then jumps, a thousandfold at 1 bar.

`law(Re, roughness / diameter)` is another friction factor `f`, for the loss `f L / D * rho v^2 / 2`:

    WallFriction((Re, Delta) -> 0.184 / Re^0.2)
    WallFriction(serghides)
    WallFriction(CrossSection(:rectangle; width = 0.02, height = 0.005))    # the section of a [`FlowChannel`](@ref)
    WallFriction(wire_wrap_friction(rod = 8.0e-3, wire = 1.0e-3, lead = 0.2))

It works with numbers and may be any function, but `law(Re, Delta) * Re^2` must rise with `Re`: where it falls, several flows belong to one loss and the flow jumps. Below `Re = 1` the loss is
in proportion to the flow. TRANSFORM: `SinglePhase_Developed_2Region_Simple`, `SinglePhase_ReynoldsRelation_NumStable`, `SinglePhase_Turbulent_MSL`, `SinglePhase_WireWrappedRodBundle`.
"""
struct WallFriction{F} <: AbstractFriction
    law::F
    properties::Symbol
    function WallFriction(law = nothing; properties = :upstream)
        properties in (:upstream, :mean) || throw(ArgumentError("properties is :upstream or :mean"))
        return new{typeof(law)}(law, properties)
    end
end
@register_symbolic friction_m_flow(dp, rho_a, rho_b, mu_a, mu_b, L, D, A, roughness)
friction_flow(::WallFriction{Nothing}, numbers...) = friction_m_flow(numbers...)
friction_flow(f::WallFriction, numbers...) = law_m_flow(f.law, collect(numbers))
function segment_m_flow(f::WallFriction, parameters, dp, a, b, g)
    if f.properties === :mean
        rho, mu = (a.rho + b.rho) / 2, (a.mu + b.mu) / 2
        return friction_flow(f, dp, rho, rho, mu, mu, g.length, g.diameter, g.area, g.roughness)
    end
    return friction_flow(f, dp, a.rho, b.rho, a.mu, b.mu, g.length, g.diameter, g.area, g.roughness)
end
# The flow for the loss (law(Re, roughness / D) L / D + K) rho v² / 2, with one K for each direction
@noinline function law_m_flow(law, numbers)
    dp, rho_a, rho_b, mu_a, mu_b, L, D, A, roughness, K, K_back = length(numbers) == 9 ? [numbers; 0; 0] : numbers
    rho, mu, K = dp >= 0 ? (rho_a, mu_a, K) : (rho_b, mu_b, K_back)
    target = abs(dp) * 2 * D^2 * rho / mu^2
    Re = solve_rising(Re -> (law(max(Re, 1), roughness / D) * L / D + K) * max(Re, 1) * Re - target, 0.0, 1.0)
    return (dp >= 0 ? 1 : -1) * A / D * mu * Re
end
@register_symbolic law_m_flow(law::Any, numbers::AbstractVector)

"    serghides(Re, Delta)\n\nFriction factor of turbulent flow in a pipe of relative roughness `Delta`, within 0.003 % of the Colebrook-White equation (Serghides, 1984)."
function serghides(Re, Delta)
    step(x) = -2 * log10(Delta / 3.7 + x / max(Re, 20))
    A = step(12)
    B = step(2.51A)
    C = step(2.51B)
    bend = C - 2B + A
    return abs(bend) > eps() ? 1 / (A - (B - A)^2 / bend)^2 : 1 / A^2
end

"""
    laminar_friction(shape; ratio, angle)

Friction factor times Reynolds number in laminar flow, exact for a `:circle` (64), a `:rectangle` and an `:ellipse` of the given `ratio` of their sides or axes, and for a `:triangle`
with two equal sides and the `angle` between them in rad.
"""
function laminar_friction(shape; ratio = 1, angle = nothing)
    r = min(ratio, 1 / ratio)
    shape === :circle && return 64.0
    shape === :rectangle && return 96 / ((1 + r)^2 * (1 - 192r / π^5 * sum(tanh(k * π / 2r) / k^5 for k in 1:2:19)))
    if shape === :ellipse
        # The perimeter from the arithmetic-geometric mean
        a, b, s = 1.0, float(r), 1 - (1 - r^2) / 2
        for k in 1:7
            c = (a - b) / 2
            a, b, s = a - c, sqrt(a * b), s - 2^(k - 1) * c^2
        end
        return 8 * (1 + r^2) * (2a / s)^2
    end
    shape === :triangle || throw(ArgumentError("shape is :circle, :rectangle, :ellipse or :triangle"))
    return Table(
        deg2rad.([0, 10, 20, 30, 40, 50, 60, 80, 100, 120, 150, 180]),
        [48, 49.9, 51.29, 52.26, 52.89, 53.23, 53.33, 52.99, 52.13, 50.95, 49.07, 48]; hold = true,
    )(angle)
end

"""
    wire_wrap_channels(; rod, wire, pitch = rod + wire, lead, wall = pitch)

Flow areas and wetted perimeters of one channel between three rods, one at the flat wall and one in a corner of a hexagonal bundle with a wire around each rod. `rod` and `wire` are diameters,
`lead` is the length of one turn of the wire, `wall` the diameter of a rod plus its gap to the wall. All in m.
"""
function wire_wrap_channels(; rod, wire, pitch = rod + wire, lead, wall = pitch)
    a = wall - rod / 2 # from the middle of an outer rod to the wall
    slant = wire > 0 ? sqrt(lead^2 + (π * (rod + wire))^2) / lead : 1.0
    section, around = π * wire^2 / 4 * slant, π * wire * slant
    areas = [sqrt(3) / 4 * pitch^2 - π * rod^2 / 8 - section / 2, pitch * a - π * rod^2 / 8 - section / 2, a^2 / sqrt(3) - π * rod^2 / 24 - section / 6]
    perimeters = [π * rod / 2 + around / 2, pitch + π * rod / 2 + around / 2, 2a / sqrt(3) + π * rod / 6 + around / 6]
    return (; areas, perimeters)
end

"""
    wire_wrap_friction(; rod, wire, pitch = rod + wire, lead, wall = pitch, channels = (1, 0, 0))

The friction factor of a hexagonal bundle with a wire around each rod, for [`WallFriction`](@ref) (Cheng and Todreas, 1986). The sizes are those of [`wire_wrap_channels`](@ref); `channels` is the number of inner, wall
and corner channels: `(6k^2, 6k, 6)` for `k` rings of rods. Give the pipe the area and the perimeter of the same channels:

    (; areas, perimeters) = wire_wrap_channels(; rod, wire, lead)
    FlowChannel(; area = sum(areas .* (6k^2, 6k, 6)), perimeter = sum(perimeters .* (6k^2, 6k, 6)), length)

`wire = 0` for bare rods. The roughness has no effect.
"""
function wire_wrap_friction(; rod, wire, pitch = rod + wire, lead = Inf, wall = pitch, channels = (1, 0, 0))
    (A, S), (A_bare, S_bare) = wire_wrap_channels(; rod, wire, pitch, lead, wall), wire_wrap_channels(; rod, wire = 0, pitch, lead, wall)
    D = 4 .* A ./ S
    x = [pitch, wall, wall] ./ rod .- 1
    # Bare rods, a + b x + c x²: rows for the inner, wall and corner channel
    row(low, high) = [evalpoly(x[k], x[k] < 0.1 ? low[k] : high[k]) for k in 1:3]
    laminar = row(((26.0, 888.2, -3334), (26.18, 554.5, -1480), (26.98, 1636, -10050)), ((62.97, 216.9, -190.2), (44.4, 256.7, -267.6), (87.26, 38.59, -55.12)))
    turbulent = row(
        ((0.09378, 1.398, -8.664), (0.09377, 0.8732, -3.341), (0.1004, 1.625, -11.85)),
        ((0.1458, 0.03632, -0.03333), (0.143, 0.04199, -0.04428), (0.1499, 0.006706, -0.009567)),
    )
    if wire > 0
        projected = π * (rod + wire) * wire .* [1 / 6, 1 / 4, 1 / 6]
        drag = (19.56 - 98.71 * wire / rod + 303.47 * (wire / rod)^2) * (lead / rod)^(-0.541) * 3 * projected[1] / A_bare[1] * D[1] / lead
        swirl = 1 .+ (19 - 11 * log10(lead / rod)) .* projected ./ A_bare .* (π * (rod + wire) / lead)^2
        inner = laminar[1] * S_bare[1] / S[1] + 1.4 * drag * D[1] / wire, turbulent[1] * S_bare[1] / S[1] + drag * (D[1] / wire)^0.18
        laminar, turbulent = [inner[1]; laminar[2:3] .* swirl[2:3]], [inner[2]; turbulent[2:3] .* swirl[2:3] .^ 1.41]
    end
    # All channels have the same pressure loss; their flows add up
    D_all = 4 * sum(channels .* A) / sum(channels .* S)
    share = channels .* A ./ sum(channels .* A)
    C_laminar = D_all^2 / sum(share .* D .^ 2 ./ laminar)
    C_turbulent = D_all^1.18 / sum(share .* (D .^ 1.18 ./ turbulent) .^ (1 / 1.82))^1.82
    Re_laminar, Re_turbulent = 320 * exp10(pitch / rod - 1), 10000 * exp10(0.7 * (pitch / rod - 1))
    return function (Re, Delta)
        Re <= Re_laminar && return C_laminar / Re
        Re >= Re_turbulent && return C_turbulent / Re^0.18
        psi = log(Re / Re_laminar) / log(Re_turbulent / Re_laminar)
        root = psi^2 * ((1 + 1.0e-4) / (psi^2 + 1.0e-4))^(5 / 6) # the cube root, without its infinite slope at 0
        return C_laminar / Re * cbrt(1 - psi) * (1 - psi^7) + C_turbulent / Re^0.18 * root
    end
end

"""
    two_phase_multiplier(x, mu_l, mu_v, rho_l, rho_v)

The friction of boiling water of quality `x` over that of the same mass flow as liquid, in turbulent flow without slip (Collier and Thome). It takes the friction factor as `Re^-0.25`. [`WallFriction`](@ref) needs no
multiplier: it has the mean density and viscosity of the mixture already, with its own friction factor, and the loss comes out 4.7 in place of 4.2 times that of the liquid at 7 MPa, a quality of 0.2 and 0.3 kg/s in a 20 mm tube.
"""
two_phase_multiplier(x, mu_l, mu_v, rho_l, rho_v) = (1 + x * (rho_l / rho_v - 1)) / (1 + x * (mu_l / mu_v - 1))^0.25

"""
    LinearFriction(; m_flow_nominal, dp_nominal)

Flow proportional to the loss: `dp_nominal` is the loss per metre at `m_flow_nominal`. For a first try.
"""
Base.@kwdef struct LinearFriction <: AbstractFriction
    m_flow_nominal::Float64
    dp_nominal::Float64
end
segment_m_flow(::LinearFriction, parameters, dp, a, b, g) =
    parameters.m_flow_nominal * dp / (parameters.dp_nominal * g.length)
