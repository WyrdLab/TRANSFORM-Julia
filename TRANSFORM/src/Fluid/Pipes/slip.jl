export void_fraction, drift_flux_void_fraction, subcooled_boiling_quality

"""
    void_fraction(x, rho_l, rho_v; slip = 1)

Share of the cross section that is steam, where `x` is the share of the steam in the mass flow and the steam moves `slip` times as fast as the water. TRANSFORM: `alphaV_Homogeneous_wSlipRatio`.
"""
void_fraction(x, rho_l, rho_v; slip = 1) = rho_l * x / (slip * rho_v * (1 - x) + rho_l * x)

"""
    drift_flux_void_fraction(x, G, rho_l, rho_v, sigma; C_0 = 1.2, v_drift = 1.53 * (sigma * 9.80665 * (rho_l - rho_v) / rho_l^2)^(1 / 4))

The same for bubbles in water that flows upward (Zuber and Findlay, 1965), with the mass flux `G` in kg/(s·m²) and the surface tension `sigma` in N/m: bubbles gather in the fast middle of the pipe and rise through the water.
Not for a flow that is mostly steam: at `x = 1` it gives about `1 / C_0`. TRANSFORM: `alphaV_DriftFlux`.
"""
function drift_flux_void_fraction(x, G, rho_l, rho_v, sigma; C_0 = 1.2, v_drift = 1.53 * (sigma * 9.80665 * (rho_l - rho_v) / rho_l^2)^(1 / 4))
    below = C_0 * (x + (1 - x) * rho_v / rho_l) * abs(G) + rho_v * v_drift
    return below == 0 ? zero(below) : x * abs(G) / below
end

"""
    subcooled_boiling_quality(x, q, G, diameter, lambda_l, cp_l, h_lv)

Share of the steam in the mass flow along a heated wall, where steam forms before all of the water boils: `x` is the quality from the enthalpy, below 0 in cold water, and `q` the heat flux in W/m². With the onset of
Saha and Zuber (1974) and the profile of Levy (1967), for steady flow. Steam that gets into an unheated part does not condense here. TRANSFORM: `x_SubcooledBoiling`.
"""
function subcooled_boiling_quality(x, q, G, diameter, lambda_l, cp_l, h_lv)
    onset = -max(1.0e-6, max(0, q) * min(0.0022 * diameter * cp_l / lambda_l, 153.8 / max(1.0e-6, abs(G))) / h_lv)
    x <= onset && return zero(x / h_lv)
    left = onset * exp(x / onset - 1)
    return min(1, (x - left) / (1 - left))
end

# A volume holds the quality x, of its mass. What moves through it has the quality y, of the mass flow: y / (1 - y) = S x / (1 - x), because the steam passes S times as fast
slip_ratio(slip, sat) = slip isa Function ? slip(sat.rho_l, sat.rho_v) : slip
function with_quality(change, medium, p, h)
    sat = saturation_state(medium, min(p, highest_boiling_pressure(medium)))
    x = clamp((h - sat.h_l) / (sat.h_v - sat.h_l), 0, 1)
    return h + (change(x, sat) - x) * (sat.h_v - sat.h_l)
end
moving_enthalpy(slip, medium, p, h) = with_quality(medium, p, h) do x, sat
    S = slip_ratio(slip, sat)
    S * x / (1 - x + S * x)
end
held_enthalpy(slip, medium, p, h) = with_quality(medium, p, h) do y, sat
    y / (y + slip_ratio(slip, sat) * (1 - y))
end
