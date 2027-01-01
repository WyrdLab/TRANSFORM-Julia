# The balances of one volume, shared by pipes and volumes. A flow is positive into the volume.

"""
    mass_and_energy(fluid, p, h, rho, V, m_b, E_b)

d(rho V)/dt = m_b and d((rho h - p) V)/dt = E, solved for the derivatives of `p` and `h`. `m_b` is the net mass flow rate and `E_b`
the net energy flow rate less `h * m_b`.
"""
mass_and_energy(fluid, p, h, rho, V, m_b, E_b) = [
    D(p) ~ (m_b - fluid.rho_h / rho * E_b) / (V * (fluid.rho_p + fluid.rho_h / rho)),
    D(h) ~ (E_b / V + D(p)) / rho,
]

"d(m C)/dt = C_b for a trace substance, solved for the derivative of `C_scaled`, the concentration `C` over its usual size."
trace_balance(C_scaled, size, m, C, m_b, C_b) = [C ~ size * C_scaled, D(C_scaled) ~ (C_b - C * m_b) / (size * m)]

# The concentrations start at their values also in a steady start: ModelingToolkit 11.50 fails (NaN or BoundsError) when it
# has to find them together with the rest
function with_traces(conditions, values)
    return (; conditions..., initial_conditions = [get(conditions, :initial_conditions, Any[]); Any[values...]])
end
