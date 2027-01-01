# Wall friction in a pipe. The friction factor f follows from the pressure loss, not from the flow: in terms of
# `lambda2 = f Re²`, which is known from the loss, the laminar law and the Colebrook-White equation are both explicit, and
# all formulas stay finite at zero flow. From Modelica.Fluid's detailed wall friction as TRANSFORM uses it
# (LaminarTurbulent_MSLDetailed.Internal.m_flow_of_dp_fric).
#
# TRANSFORM has a second function for the other direction, with the Swamee-Jain approximation and another curve between
# laminar and turbulent. Here is one only, so that a pipe gives the same answer however it is connected.

const RE_TURBULENT = 4000.0

"""
    reynolds_from_loss(lambda2, Delta)

Reynolds number from `lambda2 = f Re²` and the relative roughness `Delta`: laminar, Colebrook-White from Re = 4000 on, and
a smooth curve between them. A rough pipe leaves the laminar law earlier.
"""
function reynolds_from_loss(lambda2, Delta)
    Re1 = min((745 * exp(Delta <= 0.0065 ? one(Delta) : 0.0065 / Delta))^0.97, RE_TURBULENT)
    lambda2 <= 64 * Re1 && return lambda2 / 64 * one(Delta)
    # Where the turbulent range starts, by Swamee-Jain
    L2 = 0.25 * (RE_TURBULENT / log10(Delta / 3.7 + 5.74 / RE_TURBULENT^0.9))^2
    lambda2 >= L2 && return colebrook_white(lambda2, Delta)
    Re2 = colebrook_white(L2, Delta)
    slope2 = 0.5 + 2.51 / log(10) / (Re2 * (2.51 / sqrt(L2) + 0.27 * Delta))
    y, _ = cubic_hermite(log10(lambda2), log10(64 * Re1), log10(L2), log10(Re1), log10(Re2), 1, slope2)
    return exp10(y)
end
colebrook_white(lambda2, Delta) = -2 * sqrt(lambda2) * log10(2.51 / sqrt(lambda2) + 0.27 * Delta)

"""
    friction_m_flow(dp, rho_a, rho_b, mu_a, mu_b, L, D, A, roughness)

Mass flow rate of one pipe in kg/s, positive from `a` to `b`, from its friction loss `dp` in Pa. Density and viscosity are
those of the side that the fluid comes from.
"""
@noinline function friction_m_flow(dp, rho_a, rho_b, mu_a, mu_b, L, D, A, roughness)
    rho, mu = dp >= 0 ? (rho_a, mu_a) : (rho_b, mu_b)
    lambda2 = abs(dp) * 2 * D^3 * rho / (L * mu^2)
    return (dp >= 0 ? 1 : -1) * A / D * mu * reynolds_from_loss(lambda2, roughness / D)
end
