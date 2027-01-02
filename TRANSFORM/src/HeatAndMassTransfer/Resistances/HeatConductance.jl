export HeatConductance

"""
    HeatConductance(; name, UA, n = 1, counter_flow = false)

Heat flows from `port_a` to `port_b` in proportion to the difference of their temperatures. `UA` in W/K is that of all `n` elements together: a
number, an expression in time, or a vector with one value for each element, for that element alone; with `Inf` both sides are equally warm. With `counter_flow`, element 1 of `port_a` faces element
`n` of `port_b`. TRANSFORM: `Resistances.Heat.Specified_Resistance`, with `BoundaryConditions.Heat.CounterFlow`.
"""
@component function HeatConductance(; name, UA, n = 1, counter_flow = false)
    @named port_a = HeatPort(; n)
    @named port_b = HeatPort(; n)
    q = Quantities()
    ideal = UA isa Real && !(UA isa Num) && isinf(UA)
    each = UA isa AbstractArray
    ideal || (UA = quantity!(q, :UA, each ? filled(UA, n) : UA))
    eqs = Equation[]
    for i in 1:n
        k = counter_flow ? n + 1 - i : i
        push!(eqs, port_b.Q_flow[k] ~ -port_a.Q_flow[i])
        push!(eqs, ideal ? port_a.T[i] ~ port_b.T[k] : port_a.Q_flow[i] ~ (each ? UA[i] : UA / n) * (port_a.T[i] - port_b.T[k]))
    end
    return System([q.equations; eqs], t, q.variables, q.parameters; name, systems = [port_a, port_b])
end
