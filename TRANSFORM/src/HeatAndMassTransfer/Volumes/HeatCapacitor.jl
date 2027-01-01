export HeatCapacitor

"""
    HeatCapacitor(; name, C, start, n = 1)

`n` separate bodies, each of one temperature `T[i]`, that store heat: `C` in J/K, a number for all or an array. In place of
`Modelica.Thermal.HeatTransfer.Components.HeatCapacitor`. `start` is a [`FixedStart`](@ref) or a [`SteadyStart`](@ref).
"""
@component function HeatCapacitor(; name, C, start, n = 1)
    start.T === nothing && throw(ArgumentError("a body starts from its temperature T"))
    @named port = HeatPort(; n)
    pars = @parameters begin
        C[1:n] = filled(C, n), [description = "Heat capacity of each body in J/K"]
        T_start[1:n] = filled(start.T, n), [description = "Start temperature in K"]
    end
    @variables (T(t))[1:n] [description = "Temperature"]
    eqs = Equation[[port.T[i] ~ T[i] for i in 1:n]; [C[i] * D(T[i]) ~ port.Q_flow[i] for i in 1:n]]
    # In units of 10 W, see ADR 5
    balances = [port.Q_flow[i] / 10 for i in 1:n]
    return System(eqs, t, [T], pars; name, systems = [port], starting(start, [T => [T_start[i] for i in 1:n]], balances)...)
end
