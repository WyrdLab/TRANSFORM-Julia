export FixedTemperature, FixedHeatFlow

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
