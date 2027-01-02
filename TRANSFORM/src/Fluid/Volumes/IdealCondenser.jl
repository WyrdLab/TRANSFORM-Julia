export IdealCondenser, Thermocline

"""
    IdealCondenser(; name, medium, p, V, V_liquid_start, C_start = 0, drain = :given)

Steam condenses at the pressure `p`, whatever it takes: `Q_flow`, in W, is the heat that this needs, positive into the fluid and so mostly negative. `port_a` takes the steam and `port_b` gives off boiling water.
`V` in m³ holds both. With `drain = :follows` what leaves is what enters, and the amount of water stays; then `port_b` sets the flow. TRANSFORM: `Volumes.IdealCondenser`.
"""
@component function IdealCondenser(; name, medium, p, V, V_liquid_start, C_start = 0, drain = :given)
    drain in (:given, :follows) || throw(ArgumentError("drain is :given or :follows"))
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    pars = @parameters begin
        p = p, [description = "Pressure in Pa"]
        V = V, [description = "Volume in m³"]
        V_liquid_start = V_liquid_start, [description = "Volume of the water at the start in m³"]
    end
    vars = @variables begin
        V_liquid(t), [description = "Volume of the water"]
        m(t), [description = "Mass of water and steam"]
        m_b(t), [description = "Net mass flow rate into the condenser"]
        Q_flow(t), [description = "Heat flow rate into the fluid"]
    end
    sat = saturation_state(medium, p)
    traces = lumped_traces(:C, medium, C_start, m, m_b, k -> sum(semi_linear(port.m_flow, instream(outflow_traces(port, medium)[k]), outflow_traces(port, medium)[k]) for port in (port_a, port_b)))
    drho = sat.rho_l - sat.rho_v
    eqs = [
        m ~ V_liquid * sat.rho_l + (V - V_liquid) * sat.rho_v
        m_b ~ port_a.m_flow + port_b.m_flow
        D(V_liquid) ~ m_b / drho * holds(V_liquid, V)
        # Water and steam change place at a constant pressure
        Q_flow ~ (sat.rho_l * sat.h_l - sat.rho_v * sat.h_v) * m_b / drho - sum(semi_linear(port.m_flow, instream(port.h_outflow), port.h_outflow) for port in (port_a, port_b))
        port_a.p ~ p
        drain == :follows ? port_b.m_flow ~ -port_a.m_flow : port_b.p ~ p
        port_a.h_outflow ~ sat.h_v
        port_b.h_outflow ~ sat.h_l
        traces.eqs
    ]
    append!(eqs, [C_out ~ C for port in (port_a, port_b) for (C_out, C) in zip(outflow_traces(port, medium), collect(traces.C))])
    return System(eqs, t, [vars; traces.vars], [pars; traces.pars]; name, systems = [port_a, port_b], initial_conditions = [V_liquid => V_liquid_start; traces.values])
end

"""
    Thermocline(; name, medium, area, length, start_upper, start_lower, share_start = 0.5, p_gas = start_upper.p, g_n = 9.80665)

A full tank with hot liquid above cold: two well-mixed zones with a sharp boundary that moves. What enters at `port_upper`, at the surface, pushes the same volume out at `port_lower`, at the bottom, or the other way
round. `port_upper` sets the pressure, `port_lower` the flow. The zones exchange neither heat nor mass. TRANSFORM: `Volumes.Thermocline`, which sets both flows.

- `area` in m² and `length` in m: of the tank. `share_start`: of the length, for the upper zone. `start_upper`, `start_lower`: a [`FixedStart`](@ref) for each.

Variables: `share` of the upper zone, `T_upper`, `T_lower`. The run stops when one zone is gone. It also stops where much colder water enters a lower zone that is close to boiling: that shrinks the
zone by more than comes in, and no flow fits.
"""
@component function Thermocline(; name, medium, area, length, start_upper::FixedStart, start_lower::FixedStart, share_start = 0.5, p_gas = start_upper.p, g_n = 9.80665)
    @named port_upper = FluidPort(; medium)
    @named port_lower = FluidPort(; medium)
    q = Quantities()
    p_gas = quantity!(q, :p_gas, p_gas)
    start_h(start) = start.h === nothing ? enthalpy(medium, start.p, start.T) : start.h
    pars = @parameters begin
        V = area * length, [description = "Volume of the tank in m³"]
        area = area, [description = "Cross section in m²"]
        g_n = g_n, [description = "Gravitational acceleration in m/s²"]
        share_start = share_start, [description = "Share of the upper zone at the start"]
        h_upper_start = start_h(start_upper), [description = "Start specific enthalpy of the upper zone in J/kg"]
        h_lower_start = start_h(start_lower), [description = "Start specific enthalpy of the lower zone in J/kg"]
    end
    vars = @variables begin
        share(t), [description = "Share of the volume that is the upper zone"]
        h_upper(t), [description = "Specific enthalpy of the upper zone"]
        h_lower(t), [description = "Specific enthalpy of the lower zone"]
        T_upper(t), [description = "Temperature of the upper zone"]
        T_lower(t), [description = "Temperature of the lower zone"]
        p_upper(t), [description = "Pressure of the gas"]
        p_lower(t), [description = "Pressure at the boundary"]
        rho_upper(t), [description = "Density of the upper zone"]
        rho_lower(t), [description = "Density of the lower zone"]
    end
    upper, lower = fluid_state(medium, p_upper, h_upper), fluid_state(medium, p_lower, h_lower)
    V_upper, V_lower = share * V, (1 - share) * V
    # As for a tank: rho dV = m_b - V (rho_p dp + rho_h dh) with rho V dh = E_b + V dp
    E_upper = semi_linear(port_upper.m_flow, instream(port_upper.h_outflow) - h_upper, 0)
    E_lower = semi_linear(port_lower.m_flow, instream(port_lower.h_outflow) - h_lower, 0)
    dp = D(p_upper), D(p_upper) + g_n * port_upper.m_flow / area # the lower zone carries the mass of the upper one
    dV = (port_upper.m_flow - upper.rho_h * E_upper / rho_upper - V_upper * (upper.rho_p + upper.rho_h / rho_upper) * dp[1]) / rho_upper
    pushed = V_lower * (lower.rho_p + lower.rho_h / rho_lower) * dp[2] - rho_lower * dV
    left_over = 1 - ifelse(pushed > 0, lower.rho_h / rho_lower * (instream(port_lower.h_outflow) - h_lower), 0)
    traces = [
        lumped_traces(:C_upper, medium, start_upper.C, rho_upper * V_upper, port_upper.m_flow, k -> semi_linear(port_upper.m_flow, instream(outflow_traces(port_upper, medium)[k]), outflow_traces(port_upper, medium)[k])),
        lumped_traces(:C_lower, medium, start_lower.C, rho_lower * V_lower, port_lower.m_flow, k -> semi_linear(port_lower.m_flow, instream(outflow_traces(port_lower, medium)[k]), outflow_traces(port_lower, medium)[k])),
    ]
    eqs = [
        q.equations
        rho_upper ~ upper.rho
        rho_lower ~ lower.rho
        T_upper ~ upper.T
        T_lower ~ lower.T
        p_upper ~ p_gas
        p_lower ~ p_upper + rho_upper * g_n * V_upper / area
        D(share) ~ dV / V * holds(share, 1)
        D(h_upper) ~ (E_upper / V_upper + dp[1]) / rho_upper
        D(h_lower) ~ (E_lower / V_lower + dp[2]) / rho_lower
        # The lower zone gives way: m_b = pushed + rho_h / rho E_b, solved for the flow, which E_b contains. Cold water may make a zone close to boiling shrink by more than
        # comes in: then no flow fits, and the run stops
        port_lower.m_flow ~ pushed / max(left_over, 0)
        port_upper.p ~ p_upper
        port_upper.h_outflow ~ h_upper
        port_lower.h_outflow ~ h_lower
        reduce(vcat, [tr.eqs for tr in traces])
    ]
    for (port, tr) in zip((port_upper, port_lower), traces)
        append!(eqs, [C_out ~ C for (C_out, C) in zip(outflow_traces(port, medium), collect(tr.C))])
    end
    return System(
        eqs, t, [vars; q.variables; (tr.vars for tr in traces)...], [pars; q.parameters; (tr.pars for tr in traces)...]; name, systems = [port_upper, port_lower],
        initial_conditions = [share => share_start; h_upper => h_upper_start; h_lower => h_lower_start; (tr.values for tr in traces)...]
    )
end
