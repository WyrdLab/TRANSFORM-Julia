export FixedTemperature, FixedHeatFlow, FixedConcentration, FixedMoleFlow, Collector, SharedArea

"""
    FixedTemperature(; name, T, n = 1)

Holds the `n` elements of its `port` at `T` in K: a number, a vector of `n`, or an expression in time.
"""
@component function FixedTemperature(; name, T, n = 1)
    q = Quantities()
    T = quantity!(q, :T, T isa AbstractArray ? filled(T, n) : T)
    @named port = HeatPort(; n)
    return System([q.equations; [port.T[i] ~ at(T, i) for i in 1:n]], t, q.variables, q.parameters; name, systems = [port])
end

"""
    FixedHeatFlow(; name, Q_flow, n = 1)

Gives the heat flow rate `Q_flow` in W to what is connected to each of the `n` elements of its `port`: a number, a
vector of `n` (zeros for elements without heat), or an expression in time.
"""
@component function FixedHeatFlow(; name, Q_flow, n = 1)
    q = Quantities()
    Q_flow = quantity!(q, :Q_flow, Q_flow isa AbstractArray ? filled(Q_flow, n) : Q_flow)
    @named port = HeatPort(; n)
    return System([q.equations; [port.Q_flow[i] ~ -at(Q_flow, i) for i in 1:n]], t, q.variables, q.parameters; name, systems = [port])
end

"    FixedConcentration(; name, C, n = 1)\n\nHolds the `n` elements of its `port`, a [`MolePort`](@ref), at `C` in mol/m³: a number, a vector of `n`, or an expression in time."
@component function FixedConcentration(; name, C, n = 1)
    q = Quantities()
    C = quantity!(q, :C, C isa AbstractArray ? filled(C, n) : C)
    @named port = MolePort(; n)
    return System([q.equations; [port.C[i] ~ at(C, i) for i in 1:n]], t, q.variables, q.parameters; name, systems = [port])
end

"    FixedMoleFlow(; name, n_flow, n = 1)\n\nGives the molar flow rate `n_flow` in mol/s to what is connected to each of the `n` elements of its `port`, a [`MolePort`](@ref)."
@component function FixedMoleFlow(; name, n_flow, n = 1)
    q = Quantities()
    n_flow = quantity!(q, :n_flow, n_flow isa AbstractArray ? filled(n_flow, n) : n_flow)
    @named port = MolePort(; n)
    return System([q.equations; [port.n_flow[i] ~ -at(n_flow, i) for i in 1:n]], t, q.variables, q.parameters; name, systems = [port])
end

"""
    Collector(; name, n, Port = HeatPort)

Joins the `n` elements of `port_a` to the single one of `port_b`: all have one temperature, and the heat flow rates add up. With `Port = MolePort` the same for a substance.
TRANSFORM: `BoundaryConditions.Heat.Collector`.
"""
@component function Collector(; name, n, Port = HeatPort)
    @named port_a = Port(; n)
    @named port_b = Port()
    level, flow = Port === HeatPort ? (:T, :Q_flow) : (:C, :n_flow)
    a, b = getproperty(port_a, level), getproperty(port_b, level)
    eqs = [[a[i] ~ b[1] for i in 1:n]; getproperty(port_b, flow)[1] ~ -sum(getproperty(port_a, flow)[i] for i in 1:n)]
    return System(eqs, t, [], []; name, systems = [port_a, port_b])
end

"""
    SharedArea(; name, zones, areas)

Lays zones whose size changes along the fixed areas of a wall, such as the liquid and the steam in a tank. `zones` and `areas` in m² are vectors with the same sum, in order from
the same end; those of `zones` may be expressions or `Input(n)`. A zone at `port_a` sees the mean temperature of the wall that it covers at `port_b`, and its heat spreads over that evenly. A
zone without area sees the place where it would be. TRANSFORM: `DiscretizedModels.ClassicalMethod.Interfaces.VariableArea`.
"""
@component function SharedArea(; name, zones, areas)
    q = Quantities()
    zones, areas = quantity!(q, :zones, zones), quantity!(q, :areas, areas)
    n, m = length(zones), length(areas)
    @named port_a = HeatPort(; n)
    @named port_b = HeatPort(; n = m)
    ends(x, k) = sum(x[i] for i in 1:k; init = 0)
    wall = ends(areas, m)
    # An empty zone lies on the area where it begins: each zone is at least a billionth of the wall wide
    from(i) = min(ends(zones, i - 1), (1 - 1.0e-9) * wall)
    common(i, j) = max(0, min(max(ends(zones, i), from(i) + 1.0e-9 * wall), ends(areas, j)) - max(from(i), ends(areas, j - 1)))
    @variables (share(t))[1:n, 1:m] [description = "Part of each zone on each area"]
    eqs = [share[i, j] ~ common(i, j) / sum(common(i, k) for k in 1:m) for i in 1:n for j in 1:m]
    append!(eqs, [port_a.T[i] ~ total_of([[share[i, j] for j in 1:m]; [port_b.T[j] for j in 1:m]]) for i in 1:n])
    append!(eqs, [port_b.Q_flow[j] ~ -total_of([[share[i, j] for i in 1:n]; [port_a.Q_flow[i] for i in 1:n]]) for j in 1:m])
    return System([q.equations; eqs], t, [q.variables; [share]], q.parameters; name, systems = [port_a, port_b])
end
# Shares times values. A function of its own: ModelingToolkit would else solve such a sum for one of the values and divide by its share, which may be 0
total_of(x) = (n = length(x) ÷ 2; sum(x[i] * x[n + i] for i in 1:n))
@register_symbolic total_of(x::AbstractVector)
