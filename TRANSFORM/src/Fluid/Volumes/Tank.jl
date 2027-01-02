export Tank

"""
    Tank(; name, medium, shape, level_start, start, p_gas = start.p, n_gas = nothing, ports = (a = 0.0, b = 0.0), openings = (;), heat_port = false, Q_gen = 0, trace_gen = nothing, g_n = 9.80665)

Liquid with a free surface and gas above it, well mixed. TRANSFORM: `Volumes.Tank`, `ExpansionTank`, `ExpansionTank_1Port` and `DumpTank`.

- `shape`: a [`VesselShape`](@ref). `level_start` in m above the bottom.
- `ports`: a name and a height in m for each. `ports = (feed = 2.0, outlet = 0.0)` gives the ports `port_feed` and `port_outlet`, which set the pressure: that of the gas and of the liquid above the port. All the same,
  liquid may enter above the level. A tank that gives off liquid above its level, or that is empty or overflows, stops the run.
- `openings`: the diameter in m of ports that run dry, as in `openings = (outlet = 0.1,)`, with the height of the port at their lower edge. Less liquid leaves through an opening that is only partly covered, and through a dry one
  a millionth, so that the pressure behind it has a value.
- `p_gas`: pressure of the gas, a number or an expression. Or `n_gas`, for gas that is closed in and keeps `p * V^n_gas`: 1 if its temperature stays, 1.4 for air in a fast change. Its pressure is at first that of `start`.
- `start`: a [`FixedStart`](@ref) with the pressure of the gas.
- `heat_port`: a heat port at the temperature of the liquid. `Q_gen`: heat made in it, in W. `trace_gen`: what is made of the trace substances. Both may be functions, see [`GenericPipe`](@ref).

Variables: `level`, `V`, `T`, `p` of the gas. Two zones of a thermocline are two tanks with one port each, see the guide.
"""
@component function Tank(;
        name, medium, shape, level_start, start::FixedStart, p_gas = start.p, n_gas = nothing, ports = (a = 0.0, b = 0.0), openings = (;), heat_port = false, Q_gen = 0, trace_gen = nothing, g_n = 9.80665
    )
    q = Quantities()
    given_p, closed = p_gas, n_gas !== nothing
    fluid_ports = System[FluidPort(; name = Symbol(:port_, place), medium) for place in keys(ports)]
    pars = @parameters begin
        level_start = level_start, [description = "Level at the start in m"]
        p_start = start.p, [description = "Pressure of the gas at the start in Pa"]
        g_n = g_n, [description = "Gravitational acceleration in m/s²"]
        heights[1:max(length(ports), 1)] = isempty(ports) ? [0.0] : collect(Float64, values(ports)), [description = "Height of each port above the bottom in m"]
    end
    if start.h === nothing
        given = @parameters T_start = start.T [description = "Start temperature in K"]
        h_start = enthalpy(medium, p_start, T_start)
    else
        given = @parameters h_start = start.h [description = "Start specific enthalpy in J/kg"]
    end
    Q_gen isa Function || (Q_gen = quantity!(q, :Q_gen, Q_gen))
    vars = @variables begin
        p(t), [description = "Pressure of the gas above the liquid"]
        h(t), [description = "Specific enthalpy"]
        V(t), [description = "Volume of the liquid"]
        level(t), [description = "Level above the bottom"]
        T(t), [description = "Temperature"]
        rho(t), [description = "Density"]
        Q_flow(t), [description = "Heat flow rate into the liquid"]
        m_b(t), [description = "Net mass flow rate into the tank"]
        E_b(t), [description = "Net energy flow rate into the tank, less h times m_b"]
    end
    fluid = fluid_state(medium, p, h)
    flows = [port.m_flow for port in fluid_ports]
    V_total = vessel_volume(shape) - shape.V_inside
    V_first = level_volume(shape, level_start)
    # dh = (E_b / V + dp) / rho and rho dV = m_b - V (rho_p dp + rho_h dh), the gas presses on a liquid that gives way a little
    swells, yields = (m_b - fluid.rho_h * E_b / rho) / rho, V * (fluid.rho_p + fluid.rho_h / rho) / rho
    if closed
        gas = only(@parameters n_gas = n_gas [description = "Exponent of the closed gas"])
        push!(pars, gas)
        V_gas = max(V_total - V, 1.0e-9 * V_total)
        pressure = p_start * ((V_total - V_first) / V_gas)^gas
        # Solved for dV: an algebraic loop over the two derivatives would stop the run where a flow jumps
        dV = swells / (1 + yields * gas * p / V_gas)
        dp = gas * p / V_gas * dV
    else
        pressure = quantity!(q, :p_gas, given_p)
        dp = D(p)
        dV = swells - yields * dp
    end
    contents(C) = (; i = 1, C, T, p, V, mass = rho * V)
    traces = lumped_traces(
        :C, medium, start.C, rho * V, m_b, k -> sum(semi_linear(port.m_flow, instream(outflow_traces(port, medium)[k]), outflow_traces(port, medium)[k]) for port in fluid_ports; init = Num(0));
        (trace_gen === nothing ? (;) : (; gen = C -> trace_gen(contents(C))))...
    )
    Q_gen isa Function && (Q_gen = Q_gen(contents(collect(traces.C))))
    eqs = [
        q.equations
        p ~ pressure
        level ~ liquid_level(shape, V)
        rho ~ fluid.rho
        T ~ fluid.T
        m_b ~ sum(flows; init = Num(0))
        E_b ~ sum((semi_linear(port.m_flow, instream(port.h_outflow) - h, 0) for port in fluid_ports); init = Num(0)) + Q_flow + Q_gen
        D(h) ~ (E_b / V + dp) / rho
        D(V) ~ dV * holds(V, V_total) * prod(haskey(openings, place) ? 1 : ifelse((level > heights[i]) | (port.m_flow >= -1.0e-4), 1, NaN) for (i, (place, port)) in enumerate(zip(keys(ports), fluid_ports)); init = 1)
    ]
    systems = copy(fluid_ports)
    for (i, (place, port)) in enumerate(zip(keys(ports), fluid_ports))
        head = p + rho * g_n * max(0, level - heights[i])
        if haskey(openings, place)
            diameter = only(@parameters $(Symbol(:diameter_, place)) = openings[place] [description = "Diameter of the opening in m"])
            push!(pars, diameter)
            # The unknown is the speed in the covered share, which hardly changes while the opening runs dry. With the flow as the unknown, its last
            # digits decide over the pressure behind the opening, and runs with a pipe there stopped (7 of 9)
            v = only(@variables $(Symbol(:v_, place))(t) [description = "Speed of the liquid that leaves through the covered share of the opening", guess = 0.0, irreducible = true])
            push!(vars, v)
            covered = covered_fraction(level - heights[i], diameter)
            append!(eqs, [port.p ~ head - rho / 2 * max(v, 0)^2 * (1 - covered^2), port.m_flow ~ -rho * π / 4 * diameter^2 * v * ifelse(v > 0, max(covered, 1.0e-6), 1)])
        else
            push!(eqs, port.p ~ head)
        end
        push!(eqs, port.h_outflow ~ h)
    end
    if heat_port
        @named heat_port = HeatPort(; n = 1)
        push!(systems, heat_port)
        push!(eqs, heat_port.T[1] ~ T, heat_port.Q_flow[1] ~ Q_flow)
    else
        push!(eqs, Q_flow ~ 0)
    end
    append!(eqs, traces.eqs)
    append!(eqs, [C_out ~ C for port in fluid_ports for (C_out, C) in zip(outflow_traces(port, medium), collect(traces.C))])
    return System(eqs, t, [vars; q.variables; traces.vars], [pars; given; q.parameters; traces.pars]; name, systems, initial_conditions = [V => V_first; h => h_start; traces.values])
end

# 1, or NaN if the liquid does not fit or is gone: that stops the run
holds(V, V_total) = -1.0e-6 * V_total <= V <= (1 + 1.0e-6) * V_total ? 1.0 : NaN
@register_symbolic holds(V, V_total)

level_volume(s::VesselShape, level) = at_level(s, level)[1]
@register_symbolic level_volume(s::VesselShape, level)

"Share of an upright round opening below a liquid that stands `depth` above its lower edge. TRANSFORM: `coveredFraction_round`."
function covered_fraction(depth, diameter)
    z = 2 * depth / diameter - 1
    abs(plain(z)) >= 1 && return oftype(z, plain(z) > 0) # at the edge too: there the slope of the formula is 0/0
    return 0.5 + (asin(z) + z * sqrt(1 - z^2)) / π
end
@register_symbolic covered_fraction(depth, diameter)
