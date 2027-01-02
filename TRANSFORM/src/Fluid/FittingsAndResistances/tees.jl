export TeeLosses, tee_coefficients

"""
    TeeLosses(; diameter, branch = diameter, angle = π / 2, m_flow_small = 1e-4)

The pressure losses of a tee, to give to a [`MixingVolume`](@ref) as `losses`:

    MixingVolume(; n = 3, V, medium, start, losses = TeeLosses(diameter = 0.05, branch = 0.03))

`port_1` carries the sum of the flows, `port_2` goes straight on and `port_3` is the branch; `angle` in rad is that between the branch and `port_2`, 30° to 90° where flows join. The coefficients are
those of Crane, Technical Paper 410 (2009), for the velocity at `port_1`. They are wrong where another port carries the sum. TRANSFORM: `TeeJunctionVolumeLoss`.
"""
Base.@kwdef struct TeeLosses
    diameter::Float64
    branch::Float64 = diameter
    angle::Float64 = π / 2
    m_flow_small::Float64 = 1.0e-4
end

"""
    tee_coefficients(s::TeeLosses, share)

Loss coefficients of the straight way and of the branch where the branch takes the `share` of the flow: `dividing` and `joining`, each `(straight, branch)`. They may be negative: the faster flow drags the other along.
"""
function tee_coefficients(s::TeeLosses, share)
    beta = (s.branch / s.diameter)^2
    degrees, tee = rad2deg(s.angle), s.angle >= deg2rad(75)
    # Dividing
    M = beta <= 0.4 ? 0.4 : (share <= 0.5 ? 2.0 : 0.3) * (2share - 1)
    H, J = tee && s.branch / s.diameter > 2 / 3 ? (0.3, 0.0) : (1.0, 2.0)
    G = tee ? (beta <= 2 / 3 ? 1.0 : 1 + 0.3 * share^2) : beta <= 0.35 ? (share <= 0.4 ? 1.1 - 0.7share : 0.85) : share <= 0.6 ? 1 - 0.6share : 0.6
    dividing = (M * share^2, G * (1 + H * (share / beta)^2 - J * share / beta * cos(s.angle)))
    # Joining
    F = Table([30, 45, 60, 90], [1.74, 1.41, 1.0, 0.0])(degrees)
    C = beta <= 0.35 ? 1.0 : share <= 0.4 ? 0.9 * (1 - share) : 0.55
    # The straight way has no factor for 90°, so from 60° on it goes on along the last line, as in TRANSFORM
    F_straight = Table([30, 45, 60, 75], [1.74, 1.41, 1.0, 0.59])(degrees)
    straight = tee ? 1.55share - share^2 : 1 - (1 - share)^2 - F_straight / beta * share^2
    joining = (straight, C * (1 + (share / beta)^2 - 2 * (1 - share)^2 - F / beta * share^2))
    return (; dividing, joining)
end

# What the pressure at a port lies below that in the volume
@noinline function tee_loss(s::TeeLosses, port, m_1, m_2, m_3, rho)
    port == 1 && return zero(m_1)
    share = abs(m_3) / max(abs(m_2) + abs(m_3), 1.0e-12)
    (; dividing, joining) = tee_coefficients(s, share)
    head = m_1^2 / (2 * rho * circle(s.diameter).area^2)
    return splice_tanh(dividing[port - 1], -joining[port - 1], m_1, s.m_flow_small) * head
end
@register_symbolic tee_loss(s::TeeLosses, port::Int, m_1, m_2, m_3, rho)
