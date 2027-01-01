export GenericPipe

"""
    GenericPipe(; name, medium, geometry, start, n = 1, friction = WallFriction(), heat_transfer = nothing,
         pressure_at_a = true, pressure_at_b = false, n_parallel = 1, g_n = 9.80665)

Flow through a pipe, divided along its length into `n` volumes with their own pressure and enthalpy. TRANSFORM:
`Fluid.Pipes.GenericPipe_MultiTransferSurface`, with a steady momentum balance and one heat transfer surface.

- `port_a`, `port_b`: the ends. `m_flow[1]` enters at `a`; `m_flow[n + 1]` leaves at `b`.
- `heat_port`: the inner face of the wall, one element per volume; only with a `heat_transfer`.
- `pressure_at_a`, `pressure_at_b`: whether the pipe sets the pressure at that end (a volume is there), or the flow (a
  resistance is there). Join an end that sets the pressure to something that sets the flow.
- `start`: a [`FixedStart`](@ref) or a [`SteadyStart`](@ref).
- `n_parallel`: the pipe stands for this many identical ones. The flows at the ports are those of all of them; every
  variable inside is that of one.
"""
@component function GenericPipe(;
        name, medium, geometry, start, n = 1, friction = WallFriction(), heat_transfer = nothing,
        pressure_at_a = true, pressure_at_b = false, n_parallel = 1, g_n = 9.80665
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
    inside(i) = (; p = p[i], rho = rho[i], mu = mu[i])
    outside(port, h) = (; p = port.p, fluid_state(medium, port.p, h)...)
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
        g = (; length = over(geometry.dlength), diameter = mean(geometry.diameter), area = mean(geometry.area), roughness = mean(geometry.roughness))
        # Each part is as heavy as the fluid of the volume it lies in, whichever way the fluid flows. TRANSFORM takes the density
        # upstream, which makes the static head jump where the flow turns around.
        head = g_n * sum(w * at(geometry.dheight, j) * rho[j] for (j, w) in parts)
        push!(eqs, m_flow[i] ~ segment_m_flow(option, friction, left.p - right.p - head, left, right, g))
    end
    pressure_at_a ? push!(eqs, port_a.p ~ p[1]) : segment(1, outside(port_a, h_a), inside(1), [(1, n == 1 && pressure_at_b ? 1 : 1 // 2)])
    for i in 2:n
        segment(i, inside(i - 1), inside(i), [(i - 1, part(i - 1)), (i, part(i))])
    end
    pressure_at_b ? push!(eqs, port_b.p ~ p[n]) : segment(n + 1, inside(n), outside(port_b, h_b), [(n, n == 1 && pressure_at_a ? 1 : 1 // 2)])

    # Heat transfer
    if heat === nothing
        append!(eqs, [Q_flow[i] ~ 0 for i in 1:n])
    else
        @named heat_port = HeatPort(; n)
        heat_transfer = closure_system(heat; name = :heat_transfer)
        push!(systems, heat_port, heat_transfer)
        coefficients = @variables begin
            (Re(t))[1:n], [description = "Reynolds number"]
            (alpha(t))[1:n], [description = "Heat transfer coefficient in W/(m²·K)"]
        end
        append!(vars, coefficients)
        for i in 1:n
            diameter, area = at(geometry.diameter, i), at(geometry.area, i)
            G = abs(m_flow[i] + m_flow[i + 1]) / 2 / area
            f = (;
                medium, p = p[i], h = h[i], G, Re = Re[i], Pr = mu[i] * fluid[i].cp / fluid[i].lambda, fluid[i].lambda, diameter,
                T_wall = heat_port.T[i], first = (p[1], h[1]), last = (p[n], h[n]),
            )
            push!(eqs, Re[i] ~ diameter * G / mu[i])
            push!(eqs, alpha[i] ~ heat_transfer_coefficient(heat, heat_transfer, f))
            push!(eqs, Q_flow[i] ~ alpha[i] * at(geometry.perimeter, i) * at(geometry.dlength, i) * (heat_port.T[i] - T[i]))
            push!(eqs, heat_port.Q_flow[i] ~ n_parallel * Q_flow[i])
        end
    end

    # Mass and energy balances, d(rho V)/dt = m_b and d((rho h - p) V)/dt = E, solved for the derivatives of p and h
    for i in 1:n
        V = at(geometry.area, i) * at(geometry.dlength, i)
        (; rho_p, rho_h) = fluid[i]
        lift = (m_flow[i] + m_flow[i + 1]) / 2 * g_n * at(geometry.dheight, i)
        push!(eqs, rho[i] ~ fluid[i].rho, T[i] ~ fluid[i].T, mu[i] ~ fluid[i].mu)
        push!(eqs, m_b[i] ~ m_flow[i] - m_flow[i + 1])
        push!(eqs, E_b[i] ~ H_flow[i] - H_flow[i + 1] + Q_flow[i] - lift - h[i] * m_b[i])
        push!(eqs, D(p[i]) ~ (m_b[i] - rho_h / rho[i] * E_b[i]) / (V * (rho_p + rho_h / rho[i])))
        push!(eqs, D(h[i]) ~ (E_b[i] / V + D(p[i])) / rho[i])
    end

    # Trace substances, d(rho V C)/dt = the net flow, solved for the derivative of C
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
        C_a, C_b = instream(port_a.C_outflow[k]), instream(port_b.C_outflow[k])
        push!(eqs, port_a.C_outflow[k] ~ C[1, k], port_b.C_outflow[k] ~ C[n, k])
        for i in 1:(n + 1)
            push!(eqs, C_flow[i, k] ~ semi_linear(m_flow[i], i == 1 ? C_a : C[i - 1, k], i == n + 1 ? C_b : C[i, k]))
        end
        for i in 1:n
            mass = rho[i] * at(geometry.area, i) * at(geometry.dlength, i)
            push!(eqs, C[i, k] ~ sizes[k] * C_scaled[i, k])
            push!(eqs, D(C_scaled[i, k]) ~ (C_flow[i, k] - C_flow[i + 1, k] - C[i, k] * m_b[i]) / (sizes[k] * mass))
        end
    end

    start_values = [p => [p_start[i] for i in 1:n], h => h_start]
    # In units of 10 g/s and 10 kW, see ADR 5
    balances = [[100 * m_b[i] for i in 1:n]; [E_b[i] / 1.0e4 for i in 1:n]]
    conditions = starting(start, start_values, balances)
    if !isempty(sizes)
        # Also in a steady start: ModelingToolkit 11.50 fails (NaN or BoundsError) when it has to find these as well
        fixed = Any[C_scaled => [C_start[i, k] / sizes[k] for i in 1:n, k in traces]]
        conditions = (; conditions..., initial_conditions = [get(conditions, :initial_conditions, Any[]); fixed])
    end
    return System(eqs, t, vars, pars; name, systems, conditions...)
end
