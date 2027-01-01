export AbstractFriction, WallFriction, LinearFriction, segment_m_flow

"""
    AbstractFriction

How the flow through a pipe segment follows from its friction loss. A new one defines
`segment_m_flow(friction, parameters, dp, a, b, g)`: the mass flow rate for the friction loss `dp`, with `a` and `b` the
fluid on both sides (`rho`, `mu`) and `g` the segment (`length`, `diameter`, `area`, `roughness`). `parameters` holds the
numbers of the option, as parameters of the model.
"""
abstract type AbstractFriction end

"Laminar and turbulent flow in a rough pipe, [`friction_m_flow`](@ref)."
struct WallFriction <: AbstractFriction end
@register_symbolic friction_m_flow(dp, rho_a, rho_b, mu_a, mu_b, L, D, A, roughness)
segment_m_flow(::WallFriction, parameters, dp, a, b, g) =
    friction_m_flow(dp, a.rho, b.rho, a.mu, b.mu, g.length, g.diameter, g.area, g.roughness)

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
