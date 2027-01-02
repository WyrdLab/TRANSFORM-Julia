export GenericPipe

"""
    GenericPipe(; name, medium, geometry, start, n = 1, friction = WallFriction(), heat_transfer = nothing,
         pressure_at_a = true, pressure_at_b = false, n_parallel = 1, g_n = 9.80665, wall_found = false)

Flow through a pipe, divided along its length into `n` volumes with their own pressure and enthalpy. TRANSFORM:
`Fluid.Pipes.GenericPipe_MultiTransferSurface`, with a steady momentum balance and one heat transfer surface.

- `port_a`, `port_b`: the ends. `m_flow[1]` enters at `a`; `m_flow[n + 1]` leaves at `b`.
- `heat_port`: the inner face of the wall, one element per volume; only with a `heat_transfer`.
- `pressure_at_a`, `pressure_at_b`: whether the pipe sets the pressure at that end (a volume is there), or the flow (a
  resistance is there). Join an end that sets the pressure to something that sets the flow.
- `start`: a [`FixedStart`](@ref) or a [`SteadyStart`](@ref).
- `n_parallel`: the pipe stands for this many identical ones. The flows at the ports are those of all of them; every
  variable inside is that of one.
- `wall_found`: says that a body with its own resistance to heat is at the `heat_port`, and nothing there gives the temperature. Thousands of pipes with such a body need this to
  find their start. A [`CoreChannel`](@ref) sets it. The heat transfer
  coefficient must then be above 0.
"""
@component function GenericPipe(;
        name, medium, geometry, start, n = 1, friction = WallFriction(), heat_transfer = nothing,
        pressure_at_a = true, pressure_at_b = false, n_parallel = 1, g_n = 9.80665, wall_found = false
    )
    pressure_at_a && pressure_at_b && n == 1 &&
        throw(ArgumentError("a pipe that sets the pressure at both ends needs at least two volumes"))
    shape, option = geometry, friction # the names `geometry` and `friction` become systems below
    heat = heat_transfer

    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    geometry = pipe_geometry(shape, n; name = :geometry)
    friction = closure_system(option; name = :friction)
    systems = [port_a, port_b, geometry, friction]
    heat === nothing || push!(systems, @named heat_port = HeatPort(; n))

    p_start = filled(start.p, n)
    pars = @parameters begin
        n_parallel = n_parallel, [description = "Number of identical pipes"]
        g_n = g_n, [description = "Gravitational acceleration in m/s²"]
        p_start[1:n] = p_start, [description = "Start pressure in Pa"]
    end
    if start.h === nothing
        given = @parameters T_start[1:n] = filled(start.T, n) [description = "Start temperature in K"]
        h_start = [enthalpy(medium, p_start[i], T_start[i]) for i in 1:n]
    else
        given = @parameters h_start[1:n] = filled(start.h, n) [description = "Start specific enthalpy in J/kg"]
        h_start = [h_start[i] for i in 1:n]
    end
    append!(pars, given)
    vars = @variables begin
        (p(t))[1:n], [description = "Pressure"]
        (h(t))[1:n], [description = "Specific enthalpy"]
        (T(t))[1:n], [description = "Temperature"]
        (rho(t))[1:n], [description = "Density"]
        (mu(t))[1:n], [description = "Viscosity"]
        (m_flow(t))[1:(n + 1)], [description = "Mass flow rate through each face, one pipe"]
        (H_flow(t))[1:(n + 1)], [description = "Enthalpy flow rate through each face, one pipe"]
        (Q_flow(t))[1:n], [description = "Heat flow rate into each volume, one pipe"]
        (m_b(t))[1:n], [description = "Net mass flow rate into each volume"]
        (E_b(t))[1:n], [description = "Net energy flow rate into each volume, less h times m_b"]
    end

    # The fluid that would come in at each end
    h_a, h_b = instream(port_a.h_outflow), instream(port_b.h_outflow)
    inside(i) = (; medium, p = p[i], rho = rho[i], mu = mu[i], T_wall = heat === nothing ? T[i] : heat_port.T[i])
    outside(port, h, i) = (; medium, p = port.p, fluid_state(medium, port.p, h)..., inside(i).T_wall)
    fluid = [fluid_state(medium, p[i], h[i]) for i in 1:n]

    eqs = Equation[
        port_a.m_flow ~ n_parallel * m_flow[1]
        port_b.m_flow ~ -n_parallel * m_flow[n + 1]
        port_a.h_outflow ~ h[1]
        port_b.h_outflow ~ h[n]
        H_flow[1] ~ semi_linear(m_flow[1], h_a, h[1])
        H_flow[n + 1] ~ semi_linear(m_flow[n + 1], h[n], h_b)
    ]
    append!(eqs, [H_flow[i] ~ semi_linear(m_flow[i], h[i - 1], h[i]) for i in 2:n])

    # Momentum. A segment joins the centres of two volumes, or a centre and an end of the pipe. At an end that sets the
    # pressure there is no segment: that volume's pressure is the one at the end, and its whole length lies before the
    # next segment's centre.
    part(i) = ((i == 1 && pressure_at_a) || (i == n && pressure_at_b)) ? 1 : 1 // 2
    function segment(i, left, right, parts)
        over(x) = sum(w * at(x, j) for (j, w) in parts)
        mean(x) = sum(at(x, j) for (j, w) in parts) / length(parts)
        # The one diameter and area that lose as much as the parts in a row, both in laminar flow, with 1 / (D² A), and where the friction factor is the same in all, with 1 / (D A²).
        # TRANSFORM takes the mean of each, and loses the narrow part: 21.5 in place of 40.9 Pa for 1 m of 40 mm and 1 m of 10 mm in laminar flow
        resists(f) = sum(w * at(geometry.dlength, j) * f(at(geometry.diameter, j), at(geometry.area, j)) for (j, w) in parts) / over(geometry.dlength)
        laminar, rough = resists((D, A) -> 1 / (D^2 * A)), resists((D, A) -> 1 / (D * A^2))
        many(x) = x isa AbstractArray || Symbolics.symbolic_type(x) isa Symbolics.ArraySymbolic
        same = length(parts) == 1 || !(many(geometry.area) || many(geometry.diameter))
        diameter, area = same ? (mean(geometry.diameter), mean(geometry.area)) : (cbrt(rough / laminar^2), cbrt(laminar / rough^2))
        g = (; length = over(geometry.dlength), diameter, area, roughness = mean(geometry.roughness), share = over(geometry.dlength) / sum(at(geometry.dlength, j) for j in 1:n))
        # Each part is as heavy as the fluid of the volume it lies in, whichever way the fluid flows. TRANSFORM takes the density
        # upstream, which makes the static head jump where the flow turns around.
        head = g_n * sum(w * at(geometry.dheight, j) * rho[j] for (j, w) in parts)
        push!(eqs, m_flow[i] ~ segment_m_flow(option, friction, left.p - right.p - head, left, right, g))
    end
    pressure_at_a ? push!(eqs, port_a.p ~ p[1]) : segment(1, outside(port_a, h_a, 1), inside(1), [(1, n == 1 && pressure_at_b ? 1 : 1 // 2)])
    for i in 2:n
        segment(i, inside(i - 1), inside(i), [(i - 1, part(i - 1)), (i, part(i))])
    end
    pressure_at_b ? push!(eqs, port_b.p ~ p[n]) : segment(n + 1, inside(n), outside(port_b, h_b, n), [(n, n == 1 && pressure_at_a ? 1 : 1 // 2)])

    # Heat transfer
    if heat === nothing
        append!(eqs, [Q_flow[i] ~ 0 for i in 1:n])
    elseif heat isa IdealHeatTransfer
        append!(eqs, [heat_port.T[i] ~ T[i] for i in 1:n])
        append!(eqs, [heat_port.Q_flow[i] ~ n_parallel * Q_flow[i] for i in 1:n])
    else
        heat_transfer = closure_system(heat; name = :heat_transfer)
        push!(systems, heat_transfer)
        coefficients = @variables begin
            (Re(t))[1:n], [description = "Reynolds number"]
            (alpha(t))[1:n], [description = "Heat transfer coefficient in W/(m²·K)"]
        end
        append!(vars, coefficients)
        from_a(i) = sum(at(geometry.dlength, k) for k in 1:i) - at(geometry.dlength, i) / 2
        # From one end to the other between Reynolds numbers of -1 and 1, where the inlet no longer matters. With a jump the heat flow jumps too, and where it drives the flow back a pipe at rest never got on
        function from_inlet(i)
            share = clamp(0.5 + at(geometry.diameter, i) * (m_flow[i] + m_flow[i + 1]) / 2 / at(geometry.area, i) / mu[i] / 2, 0, 1)
            return from_a(i) + (1 - share^2 * (3 - 2share)) * (from_a(n) + at(geometry.dlength, n) / 2 - 2from_a(i))
        end
        for i in 1:n
            diameter, area = at(geometry.diameter, i), at(geometry.area, i)
            G = abs(m_flow[i] + m_flow[i + 1]) / 2 / area
            f = (;
                medium, m_flow = abs(m_flow[i] + m_flow[i + 1]) / 2, p = p[i], h = h[i], T = T[i], mu = mu[i], x = from_inlet(i), roughness = at(geometry.roughness, i), G, Re = Re[i], Pr = mu[i] * fluid[i].cp / fluid[i].lambda, fluid[i].lambda, diameter,
                T_wall = heat_port.T[i], first = (p[1], h[1]), last = (p[n], h[n]),
            )
            push!(eqs, Re[i] ~ diameter * G / mu[i])
            push!(eqs, alpha[i] ~ heat_transfer_coefficient(heat, heat_transfer, f))
            UA = alpha[i] * at(geometry.perimeter, i) * at(geometry.dlength, i)
            unit = (UA + 1.0e-3) * T[i] # 1 mW/K, for a coefficient of 0
            # The same equation twice. Over T, ModelingToolkit can solve it for neither side and leaves it to the solver. From the first form it leaves the sum of the heat
            # flows at the port, and for thousands of pipes the rounding error of that is above the tolerance of the start: a core found its steady state in 0 of 7 trials with the
            # first and in 225 of 225 with the second. Where the temperature is given, the second leaves one equation more, and ModelingToolkit 11.50 then fails at some starts
            push!(eqs, wall_found ? UA * (heat_port.T[i] - T[i]) / unit ~ Q_flow[i] / unit : Q_flow[i] ~ UA * (heat_port.T[i] - T[i]))
            push!(eqs, heat_port.Q_flow[i] ~ n_parallel * Q_flow[i])
        end
    end

    # Mass and energy balances
    for i in 1:n
        V = at(geometry.area, i) * at(geometry.dlength, i)
        lift = (m_flow[i] + m_flow[i + 1]) / 2 * g_n * at(geometry.dheight, i)
        push!(eqs, rho[i] ~ fluid[i].rho, T[i] ~ fluid[i].T, mu[i] ~ fluid[i].mu)
        push!(eqs, m_b[i] ~ m_flow[i] - m_flow[i + 1])
        push!(eqs, E_b[i] ~ H_flow[i] - H_flow[i + 1] + Q_flow[i] - lift - h[i] * m_b[i])
        append!(eqs, mass_and_energy(fluid[i], p[i], h[i], rho[i], V, m_b[i], E_b[i]))
    end

    # Trace substances
    sizes = trace_sizes(medium)
    traces = eachindex(sizes)
    if !isempty(sizes)
        trace_start = @parameters C_start[1:n, traces] = filled(start_traces(start.C, n, traces), n, length(sizes)) [description = "Start concentrations per kg of fluid"]
        pars = [pars; trace_start]
        trace_vars = @variables begin
            (C(t))[1:n, traces], [description = "Concentration of each trace substance, per kg of fluid"]
            (C_scaled(t))[1:n, traces], [description = "The same over its usual size"]
            (C_flow(t))[1:(n + 1), traces], [description = "Flow rate of each trace substance through each face, one pipe"]
        end
        vars = [vars; trace_vars]
    end
    for k in traces
        C_a, C_b = instream(outflow_traces(port_a, medium)[k]), instream(outflow_traces(port_b, medium)[k])
        push!(eqs, outflow_traces(port_a, medium)[k] ~ C[1, k], outflow_traces(port_b, medium)[k] ~ C[n, k])
        for i in 1:(n + 1)
            push!(eqs, C_flow[i, k] ~ semi_linear(m_flow[i], i == 1 ? C_a : C[i - 1, k], i == n + 1 ? C_b : C[i, k]))
        end
        for i in 1:n
            mass = rho[i] * at(geometry.area, i) * at(geometry.dlength, i)
            append!(eqs, trace_balance(C_scaled[i, k], sizes[k], mass, C[i, k], m_b[i], C_flow[i, k] - C_flow[i + 1, k]))
        end
    end

    # The search for a steady state begins with a little flow. With none nothing ties the temperatures between two fluids to those at the ends, and the first step went astray
    fall = start isa SteadyStart ? 1.0e-5 : 0
    start_values = [p => [p_start[i] * (1 - fall * i) for i in 1:n], h => h_start]
    # In units of 10 g/s and 10 kW, see ADR 5
    balances = [[100 * m_b[i] for i in 1:n]; [E_b[i] / 1.0e4 for i in 1:n]]
    conditions = starting(start, start_values, balances)
    isempty(sizes) || (conditions = with_traces(conditions, [C_scaled => [C_start[i, k] / sizes[k] for i in 1:n, k in traces]]))
    return System(eqs, t, vars, pars; name, systems, conditions...)
end
