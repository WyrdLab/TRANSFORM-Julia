export HeatConductance, MassConductance, Radiation, SolubilityInterface, conductance

"""
    HeatConductance(; name, UA, n = 1, counter_flow = false)
    HeatConductance(; name, R, n = 1, counter_flow = false)

Heat flows from `port_a` to `port_b` in proportion to the difference of their temperatures. `UA` in W/K is that of all `n` elements together: a
number, an expression in time, or a vector with one value for each element, for that element alone; with `Inf` both sides are equally warm. Or a function of the two temperatures, as in
`UA = (T_a, T_b) -> A * free_convection(air, 1.0e5, T_a, T_b, 0.5)`. Or give `R = 1 / UA` in K/W, which may fall to 0 during a run; with `Inf` nothing passes. With `counter_flow`, element 1 of `port_a` faces element
`n` of `port_b`. TRANSFORM: `Resistances.Heat.Specified_Resistance`, with `BoundaryConditions.Heat.CounterFlow`.

`UA` is `alpha * A` at a surface, [`conductance`](@ref)`(geometry, lambda)` through a wall that stores no heat, `alpha *`
[`fin_efficiency`](@ref)`(...) * A` for fins, and `lambda * A / sqrt(π * a * (t + 0.001))` for a solid without end, with the thermal diffusivity `a`, whose surface temperature changed at 0 s. `R` is
`r / A` at a contact with the resistance `r` in m²·K/W.
"""
@component HeatConductance(; name, UA = nothing, R = nothing, n = 1, counter_flow = false) = in_proportion(name, HeatPort, :T, :Q_flow, :UA, UA, R, n, counter_flow)
function in_proportion(name, Port, level, flow, symbol, UA, R, n, counter_flow)
    R === nothing || UA === nothing || throw(ArgumentError("give either $symbol or R"))
    @named port_a = Port(; n)
    @named port_b = Port(; n)
    q = Quantities()
    given = R === nothing ? UA : R # neither: a parent gives UA, as in HeatExchanger
    infinite(x) = x isa Real && !(x isa Num) && isinf(x)
    limit = [infinite(at(given, i)) for i in 1:n] # no resistance at all, or nothing passes
    each = given isa AbstractArray
    law = given
    if law isa Function
        each = true
        given = only(@variables (UA(t))[1:n])
        push!(q.variables, given)
    elseif !all(limit)
        given = quantity!(q, R === nothing ? symbol : :R, each ? [limit[i] ? 0.0 : x for (i, x) in enumerate(filled(given, n))] : given)
    end
    eqs = Equation[]
    for i in 1:n
        k = counter_flow ? n + 1 - i : i
        through, a, b = getproperty(port_a, flow)[i], getproperty(port_a, level)[i], getproperty(port_b, level)[k]
        push!(eqs, getproperty(port_b, flow)[k] ~ -through)
        law isa Function && push!(eqs, given[i] ~ (R === nothing ? law(a, b) / n : law(a, b) * n))
        push!(eqs, limit[i] ? (R === nothing ? a ~ b : through ~ 0) : R !== nothing ? (each ? given[i] : n * given) * through ~ a - b : through ~ (each ? given[i] : given / n) * (a - b))
    end
    return System([q.equations; eqs], t, q.variables, q.parameters; name, systems = [port_a, port_b])
end

"""
    conductance(geometry, lambda)

Conductance in W/K of a wall along its first direction, for heat that passes through a [`Box`](@ref), [`Cylinder`](@ref) or [`Sphere`](@ref). In a cylinder or sphere without a hole, between
the middle and the surface for heat made uniformly inside. With a diffusion coefficient in place of `lambda`, in m³/s for a [`MassConductance`](@ref).
"""
function conductance(g::Solid3D, lambda)
    a, b = limits(g)[1]
    factor = line_factor(g, 1, limits(g)...)
    along = g isa Box ? 1 / max(b - a, 0) : g isa Cylinder ? (a > 0 ? 1 / log(max(b / a, 1)) : 2) : (a > 0 ? 1 / max(1 / a - 1 / b, 0) : 2b)
    return lambda * factor * along
end

"""
    MassConductance(; name, KA, n = 1, counter_flow = false)
    MassConductance(; name, R, n = 1, counter_flow = false)

A substance flows from `port_a` to `port_b`, see [`MolePort`](@ref), in proportion to the difference of its concentrations. `KA` in m³/s and `R` as `UA` and `R` of a [`HeatConductance`](@ref): `alpha * A`
with a mass transfer coefficient in m/s, or [`conductance`](@ref)`(geometry, diffusion_coefficient)`. TRANSFORM: `Resistances.Mass`.
"""
@component MassConductance(; name, KA = nothing, R = nothing, n = 1, counter_flow = false) = in_proportion(name, MolePort, :C, :n_flow, :KA, KA, R, n, counter_flow)

"""
    Radiation(; name, epsilon, A, n = 1)

Heat that two surfaces exchange by radiation: `A * σ * epsilon * (port_a.T^4 - port_b.T^4)`, for `n` elements with the area `A` in m² together. `epsilon` is the emissivity of a small
surface in large surroundings, and `1 / (1 / e1 + 1 / e2 - 1)` between two parallel plates. TRANSFORM: `Resistances.Heat.Radiation`.
"""
@component function Radiation(; name, epsilon, A, n = 1)
    @named port_a = HeatPort(; n)
    @named port_b = HeatPort(; n)
    q = Quantities()
    epsilon, A = quantity!(q, :epsilon, epsilon), quantity!(q, :A, A)
    eqs = [
        [port_a.Q_flow[i] ~ 5.670374419e-8 * epsilon * A / n * (port_a.T[i]^2 + port_b.T[i]^2) * (port_a.T[i] + port_b.T[i]) * (port_a.T[i] - port_b.T[i]) for i in 1:n]
        [port_b.Q_flow[i] ~ -port_a.Q_flow[i] for i in 1:n]
    ]
    return System([q.equations; eqs], t, q.variables, q.parameters; name, systems = [port_a, port_b])
end

"""
    SolubilityInterface(; name, K_a = 1, K_b = 1, exponent = 1, kA = nothing, n = 1)

The surface between two phases, such as a gas and a metal, where a dissolved substance has another concentration on each side: `port_a.C / K_a = (port_b.C / K_b)^exponent`. Both sides are the
partial pressure of the substance, in Pa. `K_a` of an ideal gas is `1 / (R * T)`. A metal goes to `port_b`, with the coefficient of Sieverts' law, [`SIEVERTS`](@ref), and the exponent 2; for
Henry's law, [`HENRY`](@ref), the exponent is 1. With `kA` in mol/(s·Pa) the substance passes at a limited speed, `kA` times the difference of the two pressures; `n` elements have `kA` together. Give a large one where
there is a resistance on both sides and the concentration rises from 0: without it the slope at 0 is almost infinite, and the solver stops.
TRANSFORM: `Resistances.Mass.SolubilityInterface` and `SolubilityInterface_finiteRate`.
"""
@component function SolubilityInterface(; name, K_a = 1, K_b = 1, exponent = 1, kA = nothing, n = 1)
    1 <= exponent || throw(ArgumentError("take the other side as port_a: an exponent below 1 has an infinite slope at 0"))
    @named port_a = MolePort(; n)
    @named port_b = MolePort(; n)
    q = Quantities()
    K_a, K_b = quantity!(q, :K_a, K_a), quantity!(q, :K_b, K_b)
    limited = kA !== nothing
    limited && (kA = quantity!(q, :kA, kA))
    # Both signs: the solver may try a concentration a little below 0
    pressure(x) = exponent == 1 ? x : x * abs(x)^(exponent - 1)
    a = [port_a.C[i] / K_a for i in 1:n]
    b = [port_b.C[i] / K_b for i in 1:n]
    # Without a limit the other way round, and straight where the other side is below 1e-10 of its unit, as in TRANSFORM: the power is flat at 0, where nothing would tell the concentration
    root(p) = exponent == 1 ? p : p / (p^2 + 1.0e-20^exponent)^((1 - 1 / exponent) / 2)
    eqs = [
        [limited ? port_a.n_flow[i] ~ kA / n * (a[i] - pressure(b[i])) : b[i] ~ root(a[i]) for i in 1:n]
        [port_b.n_flow[i] ~ -port_a.n_flow[i] for i in 1:n]
    ]
    return System([q.equations; eqs], t, q.variables, q.parameters; name, systems = [port_a, port_b])
end
