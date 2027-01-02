export AdsorberBed

"""
    AdsorberBed(; name, medium, nuclides, K, mass, R, n = 1, cp = 1000, start, heat_port = false, m_flow_small = 1.0e-9)

A bed, such as one of charcoal, that holds radioactive gases back until they have decayed, while the gas that carries them passes. TRANSFORM: `TraceDecayAdsorberBed` and its `_sparseMatrix`.

- `medium`: a fluid `WithTraces(gas, nuclides)`, and the [`Nuclides`](@ref) in it. All the heat of their decays stays in the bed.
- `K = (Xe135 = 0.5, ...)`: the volume of gas in m³ that one kg of the bed cleans of each substance (dynamic adsorption coefficient). It is held back for `tau = K * mass / V_flow`. One that you leave out passes at once.
- `mass` of the bed in kg, an expression if you like. For a wanted time it is `V_flow * tau / K`. `cp` is its specific heat capacity.
- `R`: the pressure loss in Pa for each kg/s.
- `n` parts in a row. What a decay makes moves on with the flow and decays in the next part, so with one part it does not decay in the bed.
- `start`: a [`FixedStart`](@ref) or [`SteadyStart`](@ref) with the temperature `T`. `heat_port = true`: a heat port with `n` elements.

The bed has no memory: a change at the inlet is at the outlet at once. Below `m_flow_small` in kg/s the times no longer grow. What flows backward passes as it is, with the temperature of the bed. `C[i, k]` is what comes into part i,
`T[i]` its temperature and `Q_decay[i]` the heat of the decays.
"""
@component function AdsorberBed(; name, medium, nuclides, K, mass, R, n = 1, cp = 1000, start, heat_port = false, m_flow_small = 1.0e-9)
    collect(trace_names(medium)) == nuclides.names || throw(ArgumentError("the medium must carry the nuclides: WithTraces(medium, nuclides)"))
    for substance in keys(K)
        substance in nuclides.names || throw(ArgumentError("$substance is not in the list of nuclides"))
    end
    q = Quantities()
    mass, R, cp = quantity!(q, :mass, mass), quantity!(q, :R, R), quantity!(q, :cp, cp)
    m_flow_small = quantity!(q, :m_flow_small, m_flow_small)
    K = [haskey(K, name) ? quantity!(q, Symbol(:K_, name), K[name]) : 0 for name in nuclides.names]
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    systems = [port_a, port_b]
    heat_port && (@named heat_port = HeatPort(; n); push!(systems, heat_port))
    nN = length(nuclides)
    vars = @variables begin
        m_flow(t), [description = "Mass flow rate from a to b"]
        V_flow(t), [description = "Volume flow rate of the gas that comes in, at least that of m_flow_small"]
        (T(t))[1:n], [description = "Temperature of each part"]
        (H_flow(t))[1:(n + 1)], [description = "Enthalpy flow rate between the parts"]
        (Q_decay(t))[1:n], [description = "Heat of the decays"]
        (C(t))[1:(n + 1), 1:nN], [description = "Concentration of each nuclide before each part, and behind the last"]
    end
    p(i) = port_a.p - (i - 1 // 2) / n * R * m_flow
    h = [enthalpy(medium, p(i), T[i]) for i in 1:n]
    heat(i) = Q_decay[i] + (heat_port isa System ? heat_port.Q_flow[i] : 0)
    eqs = Equation[
        m_flow ~ port_a.m_flow
        port_a.m_flow + port_b.m_flow ~ 0
        port_a.p - port_b.p ~ R * m_flow
        V_flow ~ max(m_flow, m_flow_small) / fluid_state(medium, port_a.p, instream(port_a.h_outflow)).rho
        port_a.h_outflow ~ h[1]
        port_b.h_outflow ~ h[n]
        H_flow[1] ~ semi_linear(m_flow, instream(port_a.h_outflow), h[1])
        H_flow[n + 1] ~ semi_linear(m_flow, h[n], instream(port_b.h_outflow))
    ]
    append!(eqs, [H_flow[i] ~ semi_linear(m_flow, h[i - 1], h[i]) for i in 2:n])
    append!(eqs, [C[1, k] ~ instream(c) for (k, c) in enumerate(outflow_traces(port_a, medium))])
    append!(eqs, [b ~ C[n + 1, k] for (k, b) in enumerate(outflow_traces(port_b, medium))])
    append!(eqs, [a ~ instream(b) for (a, b) in zip(outflow_traces(port_a, medium), outflow_traces(port_b, medium))])
    for i in 1:n
        stays = [exp(-entry.lambda * K[k] * mass / V_flow / n) for (k, entry) in enumerate(nuclides.data)]
        decayed = [C[i, k] * (1 - stays[k]) for k in 1:nN]
        for (k, name) in enumerate(nuclides.names)
            push!(eqs, C[i + 1, k] ~ C[i, k] * stays[k] + sum((entry.decays_to[name] * decayed[j] for (j, entry) in enumerate(nuclides.data) if haskey(entry.decays_to, name)); init = 0))
        end
        push!(eqs, Q_decay[i] ~ max(m_flow, 0) * sum((entry.w_near + entry.w_far) * decayed[k] for (k, entry) in enumerate(nuclides.data)))
        push!(eqs, D(T[i]) ~ (H_flow[i] - H_flow[i + 1] + heat(i)) / (mass / n * cp))
        heat_port isa System && push!(eqs, heat_port.T[i] ~ T[i])
    end
    start.T === nothing && throw(ArgumentError("a bed starts from its temperature T"))
    balances = [(H_flow[i] - H_flow[i + 1] + heat(i)) / 1.0e3 for i in 1:n]
    return System([q.equations; eqs], t, [vars; q.variables], q.parameters; name, systems, starting(start, [T => filled(start.T, n)], balances)...)
end
