export MixingVolume

"""
    MixingVolume(; name, medium, V, start, n = 2, heights = 0, losses = nothing, separator = nothing, heat_port = false, Q_gen = 0, trace_gen = nothing, g_n = 9.80665)

A well-mixed volume of `V` m³ with the ports `port_1` to `port_n`, which all set the pressure: join them to something that sets
the flow. A port that is not connected is closed. TRANSFORM: `Fluid.Volumes.MixingVolume`, `SimpleVolume` and `TeeJunctionVolume`.

- `heights`: how far each port is above the middle, in m. A port below it has a higher pressure.
- `losses`: [`TeeLosses`](@ref), for the pressure losses between three ports.
- `separator`: the share of the liquid in what flows in, such as `0.95`, that is taken out at once and leaves at one more port, `port_liquid`. That port sets the flow: join it to something that sets
  the pressure. TRANSFORM: `Separator`, `Separator_2phaseOnly` and `MoistureSeparator`, which takes the quality of the volume instead of that of the inflow.
- `heat_port`: whether there is a `heat_port` at the temperature of the fluid.
- `Q_gen`: heat in W that is made in it. `trace_gen`: what is made of the trace substances. Both may be functions, see [`GenericPipe`](@ref).
- `start`: a [`FixedStart`](@ref) or a [`SteadyStart`](@ref).
"""
@component function MixingVolume(; name, medium, V, start, n = 2, heights = 0, losses = nothing, separator = nothing, heat_port = false, Q_gen = 0, trace_gen = nothing, g_n = 9.80665)
    one(x) = x isa AbstractVector ? only(x) : x # a start for a single volume may be a vector, as in a pipe
    ports = [FluidPort(; name = Symbol(:port_, i), medium) for i in 1:n]
    pars = @parameters begin
        V = V, [description = "Volume in m³"]
        heights[1:n] = filled(heights, n), [description = "Height of each port above the middle in m"]
        g_n = g_n, [description = "Gravitational acceleration in m/s²"]
        p_start = one(start.p), [description = "Start pressure in Pa"]
    end
    if start.h === nothing
        given = @parameters T_start = one(start.T) [description = "Start temperature in K"]
        h_start = enthalpy(medium, p_start, T_start)
    else
        given = @parameters h_start = one(start.h) [description = "Start specific enthalpy in J/kg"]
    end
    vars = @variables begin
        p(t), [description = "Pressure in the middle"]
        h(t), [description = "Specific enthalpy"]
        T(t), [description = "Temperature"]
        rho(t), [description = "Density"]
        Q_flow(t), [description = "Heat flow rate into the fluid"]
        m_b(t), [description = "Net mass flow rate into the volume"]
        E_b(t), [description = "Net energy flow rate into the volume, less h times m_b"]
    end
    fluid = fluid_state(medium, p, h)
    systems = copy(ports)
    liquid_eqs = Equation[]
    drained = (0, 0) # mass and energy that the separator takes out
    if separator !== nothing
        efficiency = only(@parameters efficiency = separator [description = "Share of the liquid that is taken out"])
        push!(pars, efficiency)
        @named port_liquid = FluidPort(; medium)
        push!(systems, port_liquid)
        sat = saturation_state(medium, min(p, highest_boiling_pressure(medium)))
        wet(h) = ifelse(p < sat.p_critical, 1, 0) * (1 - clamp((h - sat.h_l) / (sat.h_v - sat.h_l), 0, 1)) # above there is no liquid to take out
        liquid_eqs = [
            port_liquid.m_flow ~ -efficiency * sum(semi_linear(port.m_flow, wet(instream(port.h_outflow)), 0) for port in ports)
            port_liquid.h_outflow ~ min(h, sat.h_l)
        ]
        drained = (port_liquid.m_flow, port_liquid.m_flow * (port_liquid.h_outflow - h))
    end
    all_ports = copy(systems)
    q = Quantities()
    contents(C) = (; i = 1, C, T, p, V, mass = rho * V)
    traces = lumped_traces(
        :C, medium, start.C, rho * V, m_b, k -> sum(semi_linear(port.m_flow, instream(outflow_traces(port, medium)[k]), outflow_traces(port, medium)[k]) for port in all_ports);
        (trace_gen === nothing ? (;) : (; gen = C -> trace_gen(contents(C))))...
    )
    Q_gen = Q_gen isa Function ? Q_gen(contents(collect(traces.C))) : quantity!(q, :Q_gen, Q_gen)
    eqs = [
        q.equations
        rho ~ fluid.rho
        T ~ fluid.T
        liquid_eqs
        m_b ~ sum(port.m_flow for port in ports) + drained[1]
        # What flows out takes the enthalpy of the volume with it
        E_b ~ sum(semi_linear(port.m_flow, instream(port.h_outflow) - h, 0) + port.m_flow * g_n * heights[i] for (i, port) in enumerate(ports)) + drained[2] + Q_flow + Q_gen
        mass_and_energy(fluid, p, h, rho, V, m_b, E_b)
    ]
    for (i, port) in enumerate(ports)
        push!(eqs, port.p ~ p - rho * g_n * heights[i] - (losses === nothing ? 0 : tee_loss(losses, i, (ports[k].m_flow for k in 1:3)..., rho)), port.h_outflow ~ h)
    end
    if heat_port
        @named heat_port = HeatPort(; n = 1)
        push!(systems, heat_port)
        push!(eqs, heat_port.T[1] ~ T, heat_port.Q_flow[1] ~ Q_flow)
    else
        push!(eqs, Q_flow ~ 0)
    end
    # In units of 10 g/s and 10 kW, see ADR 5
    conditions = starting(start, [p => p_start, h => h_start], [100 * m_b, E_b / 1.0e4])
    append!(eqs, [C_out ~ C for port in all_ports for (C_out, C) in zip(outflow_traces(port, medium), collect(traces.C))])
    return System([eqs; traces.eqs], t, [vars; q.variables; traces.vars], [pars; given; q.parameters; traces.pars]; name, systems, with_traces(conditions, traces.values)...)
end
