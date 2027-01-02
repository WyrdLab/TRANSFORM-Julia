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

# The trace substances of a lumped region: `inflow` gives C_b, what comes in less what goes out, for each, and `gen` what is made of all, from their concentrations
function lumped_traces(name, medium, start, m, m_b, inflow; gen = C -> zeros(length(C)))
    sizes = trace_sizes(medium)
    n = length(sizes)
    n == 0 && return (; C = Num[], eqs = Equation[], vars = [], pars = [], values = [])
    scaled, started = Symbol(name, :_scaled), Symbol(name, :_start)
    C = only(@variables ($name(t))[1:n] [description = "Concentration of each trace substance, per kg of fluid"])
    s = only(@variables ($scaled(t))[1:n] [description = "The same over its usual size"])
    C_start = only(@parameters $started[1:n] = filled(start, 1, n)[1, :] [description = "Start concentrations per kg of fluid"])
    made = filled(gen([C[k] for k in 1:n]), n)
    eqs = reduce(vcat, [trace_balance(s[k], sizes[k], m, C[k], m_b, inflow(k) + made[k]) for k in 1:n])
    return (; C, eqs, vars = [C, s], pars = [C_start], values = [s => [C_start[k] / sizes[k] for k in 1:n]])
end
