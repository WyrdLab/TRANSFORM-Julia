export EquilibriumVessel

"""
    EquilibriumVessel(; name, medium, shape, level_start, p_start, C_start = 0, ports = (feed = InSteam(), drain = InLiquid()), heat_port = false, Q_gen = 0, g_n = 9.80665)

A vessel of water with steam above it, both at the boiling point of one pressure. TRANSFORM: `Volumes.Deaerator`, `Condenser`, `Condenser2` and `Pressurizer_Simple`, always with the mass of the steam (`use_VaporMass = true`).

- `shape`: a [`VesselShape`](@ref). What stands in it, such as tubes, is its `V_inside`.
- `ports`: a name and a place for each, [`InLiquid`](@ref) or `InSteam`. `ports = (feed = InSteam(), drain = InLiquid())` gives `port_feed` and `port_drain`.
- `heat_port`: a heat port at the temperature of the fluid, for tubes or a wall. `Q_gen`: heat made in it, in W.
- `p_start` and `level_start`: there is water and steam at the start.

Variables: `p`, `T`, `level`, `V_liquid`, `x` (share of steam in the mass), `m`. It may fill up or dry out: then it holds only liquid or only steam.
"""
@component function EquilibriumVessel(;
        name, medium, shape, level_start, p_start, C_start = 0, ports = (feed = InSteam(), drain = InLiquid()), heat_port = false, Q_gen = 0, g_n = 9.80665
    )
    q = Quantities()
    fluid_ports = System[FluidPort(; name = Symbol(:port_, place), medium) for place in keys(ports)]
    pars = @parameters begin
        level_start = level_start, [description = "Level at the start in m"]
        p_start = p_start, [description = "Pressure at the start in Pa"]
        g_n = g_n, [description = "Gravitational acceleration in m/s²"]
    end
    Q_gen = quantity!(q, :Q_gen, Q_gen)
    vars = @variables begin
        p(t), [description = "Pressure of the steam"]
        h(t), [description = "Specific enthalpy of water and steam together"]
        T(t), [description = "Temperature"]
        rho(t), [description = "Density of both together"]
        x(t), [description = "Share of steam in the mass"]
        m(t), [description = "Mass of both"]
        V_liquid(t), [description = "Volume of the liquid"]
        level(t), [description = "Level above the bottom"]
        Q_flow(t), [description = "Heat flow rate into the fluid"]
        m_b(t), [description = "Net mass flow rate into the vessel"]
        E_b(t), [description = "Net energy flow rate into the vessel, less h times m_b"]
    end
    V = vessel_volume(shape) - shape.V_inside
    fluid, sat = fluid_state(medium, p, h), saturation_state(medium, p)
    first = saturation_state(medium, p_start)
    m_l, m_v = level_volume(shape, level_start) * first.rho_l, (V - level_volume(shape, level_start)) * first.rho_v
    # Where there is no water or no steam, what leaves is what there is
    h_l = min(h, sat.h_l)
    h_v = h_l + (max(h, sat.h_v) - h_l) * liquid_share((V - V_liquid) / level_area(shape, level)) # with less than 1 cm of steam left, water leaves with it
    rho_l = ifelse(h < sat.h_l, rho, sat.rho_l)
    traces = lumped_traces(:C, medium, C_start, m, m_b, k -> sum(semi_linear(port.m_flow, instream(outflow_traces(port, medium)[k]), outflow_traces(port, medium)[k]) for port in fluid_ports; init = Num(0)))
    eqs = [
        q.equations
        rho ~ fluid.rho
        T ~ fluid.T
        m ~ rho * V
        x ~ clamp((h - sat.h_l) / (sat.h_v - sat.h_l), 0, 1)
        V_liquid ~ ifelse(h <= sat.h_l, V, (1 - x) * m / sat.rho_l)
        level ~ liquid_level(shape, V_liquid)
        m_b ~ sum((port.m_flow for port in fluid_ports); init = Num(0))
        E_b ~ sum((semi_linear(port.m_flow, instream(port.h_outflow) - h, port.h_outflow - h) for port in fluid_ports); init = Num(0)) + Q_flow + Q_gen
        mass_and_energy(fluid, p, h, rho, V, m_b, E_b)
        traces.eqs
    ]
    for (place, port) in zip(values(ports), fluid_ports)
        drawn = liquid_drawn(place, level)
        append!(eqs, [port.p ~ p + rho_l * g_n * liquid_above(place, level), port.h_outflow ~ drawn * h_l + (1 - drawn) * h_v])
        append!(eqs, [C_out ~ C for (C_out, C) in zip(outflow_traces(port, medium), collect(traces.C))])
    end
    systems = copy(fluid_ports)
    if heat_port
        @named heat_port = HeatPort(; n = 1)
        push!(systems, heat_port)
        push!(eqs, heat_port.T[1] ~ T, heat_port.Q_flow[1] ~ Q_flow)
    else
        push!(eqs, Q_flow ~ 0)
    end
    return System(
        eqs, t, [vars; traces.vars; q.variables], [pars; traces.pars; q.parameters]; name, systems,
        initial_conditions = [p => p_start; h => (m_l * first.h_l + m_v * first.h_v) / (m_l + m_v); traces.values]
    )
end
