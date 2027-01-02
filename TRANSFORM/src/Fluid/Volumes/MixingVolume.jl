export MixingVolume

"""
    MixingVolume(; name, medium, V, start, n = 2, heights = 0, losses = nothing, heat_port = false, g_n = 9.80665)

A well-mixed volume of `V` m³ with the ports `port_1` to `port_n`, which all set the pressure: join them to something that sets
the flow. A port that is not connected is closed. TRANSFORM: `Fluid.Volumes.MixingVolume`, `SimpleVolume` and `TeeJunctionVolume`.

- `heights`: how far each port is above the middle, in m. A port below it has a higher pressure.
- `losses`: [`TeeLosses`](@ref), for the pressure losses between three ports.
- `heat_port`: whether there is a `heat_port` at the temperature of the fluid.
- `start`: a [`FixedStart`](@ref) or a [`SteadyStart`](@ref).
"""
@component function MixingVolume(; name, medium, V, start, n = 2, heights = 0, losses = nothing, heat_port = false, g_n = 9.80665)
    one(x) = x isa AbstractVector ? only(x) : x # a start for a single volume may be a vector, as in a pipe
    ports = [FluidPort(; name = Symbol(:port_, i), medium) for i in 1:n]
    sizes = trace_sizes(medium)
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
    eqs = [
        rho ~ fluid.rho
        T ~ fluid.T
        m_b ~ sum(port.m_flow for port in ports)
        # What flows out takes the enthalpy of the volume with it
        E_b ~ sum(semi_linear(port.m_flow, instream(port.h_outflow) - h, 0) + port.m_flow * g_n * heights[i] for (i, port) in enumerate(ports)) + Q_flow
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
    if !isempty(sizes)
        nC = length(sizes)
        given = [given; @parameters C_start[1:nC] = filled(start.C, 1, nC)[1, :] [description = "Start concentrations per kg of fluid"]]
        traces = @variables begin
            (C(t))[1:nC], [description = "Concentration of each trace substance, per kg of fluid"]
            (C_scaled(t))[1:nC], [description = "The same over its usual size"]
        end
        vars = [vars; traces]
        for k in 1:nC
            C_b = sum(semi_linear(port.m_flow, instream(outflow_traces(port, medium)[k]), C[k]) for port in ports)
            append!(eqs, trace_balance(C_scaled[k], sizes[k], rho * V, C[k], m_b, C_b))
            append!(eqs, [outflow_traces(port, medium)[k] ~ C[k] for port in ports])
        end
        conditions = with_traces(conditions, [C_scaled => [C_start[k] / sizes[k] for k in 1:nC]])
    end
    return System(eqs, t, vars, [pars; given]; name, systems, conditions...)
end
