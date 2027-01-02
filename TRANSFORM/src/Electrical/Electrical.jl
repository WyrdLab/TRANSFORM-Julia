"Electrical power at a frequency, as far as a power plant needs it: generator, grid, load and battery."
module Electrical

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using ModelingToolkitStandardLibrary.Mechanical.Rotational: Flange
using ..Utilities

export ElectricalPort, Generator, Grid, PowerSource, Battery

"    ElectricalPort(; name)\n\nFrequency `f` in Hz and power `W` in W, positive into the component. TRANSFORM: `ElectricalPowerPort`."
@connector function ElectricalPort(; name)
    vars = @variables begin
        f(t), [description = "Frequency", guess = 50.0]
        W(t), [connect = Flow, description = "Power into the component", guess = 0.0]
    end
    return System(Equation[], t, vars, []; name)
end

"""
    Generator(; name, efficiency = 1, pole_pairs = 1, n_parallel = 1)

A synchronous machine: its shaft turns with the frequency of `port` over `pole_pairs`. It gives the part `efficiency` of the power of the shaft
to `port`; driven by the grid, it gives that part of the electrical power to the shaft. With an `efficiency` of 0 it has no electrical power. Its inertia is an
`Inertia(; J)` of ModelingToolkitStandardLibrary on the `shaft`, without a `phi`; with a start speed `w` if no grid sets the frequency.
`n_parallel` equal machines, each with a shaft like this one, give their power to `port`.
TRANSFORM: `Electrical.PowerConverters.Generator`, there with 2 pairs and a grid of 60 Hz if nothing else is given.
"""
@component function Generator(; name, efficiency = 1, pole_pairs = 1, n_parallel = 1)
    q = Quantities()
    efficiency = quantity!(q, :efficiency, efficiency)
    pole_pairs = quantity!(q, :pole_pairs, pole_pairs)
    n_parallel = quantity!(q, :n_parallel, n_parallel)
    @named shaft = Flange()
    @named port = ElectricalPort()
    vars = @variables begin
        w(t), [description = "Speed of the shaft, rad/s"]
        W_mech(t), [description = "Power from the shaft"]
        W_electric(t), [description = "Electrical power of one machine"]
        # What the solver looks for where the electrical side sets the power: in W it would ask for more digits than there are when the power crosses 0
        MW(t), [irreducible = true, description = "Power from the shaft in MW"]
    end
    eqs = [
        q.equations
        w ~ D(shaft.phi)
        port.f ~ pole_pairs * w / 2π
        1.0e6 * MW ~ shaft.tau * w
        W_mech ~ 1.0e6 * MW
        W_electric ~ 1.0e6 * MW * ifelse(MW >= 0, efficiency, ifelse(efficiency > 0, 1 / efficiency, 0))
        port.W ~ -n_parallel * W_electric
    ]
    # Nothing depends on the angle, but it must start somewhere. So an `Inertia` on this shaft needs no `phi`
    return System(eqs, t, [q.variables; vars], q.parameters; name, systems = [shaft, port], initial_conditions = [shaft.phi => 0.0])
end

"""
    Grid(; name, f = 50, droop = 0, W_nominal = 1)

A large grid, which takes any power. With a `droop` above 0 its frequency rises by that part when it gets the power `W_nominal`.
Whether there is a droop is decided here, not by changing the parameter later. `f` is a number or an expression in time.
TRANSFORM: `Electrical.Grid`, `Sources.FrequencySource`; with a [`Generator`](@ref) `PowerConverters.Generator_Basic`.
"""
@component function Grid(; name, f = 50, droop = 0, W_nominal = 1)
    q = Quantities()
    f = quantity!(q, :f, f)
    @named port = ElectricalPort()
    if droop != 0 # else the power would be looked for as 0 / 0
        droop = quantity!(q, :droop, droop)
        f *= 1 + droop * port.W / quantity!(q, :W_nominal, W_nominal)
    end
    return System([q.equations; port.f ~ f], t, q.variables, q.parameters; name, systems = [port])
end

"    PowerSource(; name, W)\n\nGives the power `W` at any frequency; below 0 it is a load. A number or an expression. TRANSFORM: `Electrical.Sources.PowerSource`."
@component function PowerSource(; name, W)
    q = Quantities()
    W = quantity!(q, :W, W)
    @named port = ElectricalPort()
    return System([q.equations; port.W ~ -W], t, q.variables, q.parameters; name, systems = [port])
end

"""
    Battery(; name, E_max, W, E_start = nothing, W_charge_max = Inf, W_discharge_max = Inf, tau = 1)

Stores energy without losses, up to `E_max` in J. It starts full, or with `E_start`. It takes the power `W` from `port`, or gives it below 0; a number or an expression in time. Its limits
in W are `W_charge_max` and `W_discharge_max`. `E_max` is what can be used, without a reserve that stays in the battery. Full or empty it stops, with the time constant `tau` in s. TRANSFORM: `Electrical.Batteries.SimpleBattery`, which stops at once.
"""
@component function Battery(; name, E_max, W, E_start = nothing, W_charge_max = Inf, W_discharge_max = Inf, tau = 1)
    q = Quantities()
    W_wanted = quantity!(q, :W_wanted, W)
    E_start === nothing || (E_start = quantity!(q, :E_start, E_start))
    pars = @parameters E_max = E_max W_charge_max = W_charge_max W_discharge_max = W_discharge_max tau = tau
    @named port = ElectricalPort()
    vars = @variables begin
        part(t), [description = "Stored energy over E_max"]
        E(t), [description = "Stored energy, J"]
    end
    eqs = [
        q.equations
        E ~ E_max * part
        port.W ~ max(-W_discharge_max, -E / tau, min(W_charge_max, (E_max - E) / tau, W_wanted))
        D(part) ~ port.W / E_max
    ]
    return System(eqs, t, [q.variables; vars], [q.parameters; pars]; name, systems = [port], initial_conditions = [part => E_start === nothing ? 1.0 : E_start / E_max])
end

end
