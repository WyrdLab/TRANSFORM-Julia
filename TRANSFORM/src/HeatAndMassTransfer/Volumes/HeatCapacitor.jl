export HeatCapacitor

"""
    HeatCapacitor(; name, C, start, n = 1)

`n` separate bodies, each of one temperature `T[i]`, that store heat: `C` in J/K, a number for all, an array, or an expression. In place of
`Modelica.Thermal.HeatTransfer.Components.HeatCapacitor`. `start` is a [`FixedStart`](@ref) or a [`SteadyStart`](@ref).
"""
@component function HeatCapacitor(; name, C, start, n = 1)
    start.T === nothing && throw(ArgumentError("a body starts from its temperature T"))
    @named port = HeatPort(; n)
    q = Quantities()
    C = quantity!(q, :C, C isa AbstractArray ? filled(C, n) : C)
    pars = @parameters begin
        T_start[1:n] = filled(start.T, n), [description = "Start temperature in K"]
    end
    @variables (T(t))[1:n] [description = "Temperature"]
    eqs = Equation[[port.T[i] ~ T[i] for i in 1:n]; [D(T[i]) ~ port.Q_flow[i] / at(C, i) for i in 1:n]; q.equations]
    # In units of 10 W, see ADR 5
    balances = [port.Q_flow[i] / 10 for i in 1:n]
    return System(eqs, t, [T; q.variables], [pars; q.parameters]; name, systems = [port], starting(start, [T => [T_start[i] for i in 1:n]], balances)...)
end
