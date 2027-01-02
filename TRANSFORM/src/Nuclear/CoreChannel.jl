export CoreChannel

"""
    CoreChannel(; name, coolant, fuel, kinetics, n = 10, n_rods = 1, n_parallel = 1, shares = ones(n), alpha_fuel = 0, alpha_coolant = 0, T_fuel_ref = nothing, T_coolant_ref = nothing, absorbers = nothing)

A reactor core: fuel rods, the coolant that flows along them, and the power, each divided into `n` pieces along the flow. TRANSFORM: `Nuclear.CoreSubchannels.Regions_1` to `Regions_3`.

- `coolant = (; medium, geometry, start, ...)`: the keywords of a [`GenericPipe`](@ref) for one channel, with a [`RodLattice`](@ref), a [`RodDuct`](@ref), or a [`Shell`](@ref) with the
  `area` and the `hydraulic_diameter` between the rods. The heat transfer is `TwoRegionNusselt()` unless you give another; for water that may boil, as when the flow is lost, give
  `BoilingTube()` and a [`FixedStart`](@ref). With `absorbers`, `trace_gen` is set here. For rods that lose no heat, a coefficient of 0, add `wall_found = false`.
- `fuel = (; layers, start, ...)`: the keywords of a [`FuelRod`](@ref). Its length and number come from here.
- `kinetics = (; Q_nominal, ...)`: the keywords of [`PointKinetics`](@ref), for all channels together. Here `critical = true` unless you change it: the fission power is steady at the start. With
  `Q_fission` you give the power yourself.
- `n_rods` in one channel, and `n_parallel` equal channels. The flows at `port_a` and `port_b` are those of all channels. To change them after compiling, set `fuel.n_parallel`, which is the
  number of all rods, and `coolant.n_parallel`.
- `shares`: the heat of each piece in relation to the others.
- `alpha_fuel`, `alpha_coolant`: what one kelvin more adds to the reactivity, for the mean temperature of the fuel and that of the coolant by mass. A number or an expression. A core that
  holds its power by itself has negative ones.
- `T_fuel_ref`, `T_coolant_ref`: where these add nothing. Needed with `critical = false`, and where `alpha_fuel` or `alpha_coolant` change during the run. Otherwise only the change of
  the temperatures since the start counts.
- `absorbers`: [`Nuclides`](@ref) in the coolant that catch neutrons, such as `Nuclides(B10 = (sigma = 3840barn,))`. The medium is `WithTraces(coolant, absorbers)`, in atoms per kg. What they catch and how they decay changes their amount. `kinetics` then needs `fissile`, for the flux. With
  `critical = true` only their change since the start counts.

All heat, decay heat too, is made in the fuel, and the coolant gets it from the rods only. Nuclides in the fuel need the volume of all
the fuel as `fissile.V`, which does not follow the rods. The parts are `core.coolant`, `core.fuel` and `core.kinetics`. `T_coolant` is the mean temperature of the coolant.
"""
@component function CoreChannel(;
        name, coolant, fuel, kinetics, n = 10, n_rods = 1, n_parallel = 1, shares = ones(n), alpha_fuel = 0, alpha_coolant = 0, T_fuel_ref = nothing, T_coolant_ref = nothing, absorbers = nothing
    )
    medium = coolant.medium
    power_given = get(kinetics, :Q_fission, nothing) !== nothing
    get(kinetics, :critical, true) || power_given || (T_fuel_ref !== nothing && T_coolant_ref !== nothing) ||
        throw(ArgumentError("with critical = false, give T_fuel_ref and T_coolant_ref"))
    if absorbers !== nothing
        collect(trace_names(medium)) == absorbers.names || throw(ArgumentError("the coolant must carry the absorbers in their order: WithTraces(medium, absorbers)"))
        haskey(coolant, :trace_gen) && throw(ArgumentError("with absorbers, trace_gen of the coolant is set here, their decay included"))
        coolant = (; coolant..., trace_gen = Input())
    end
    coolant = GenericPipe(; name = :coolant, heat_transfer = TwoRegionNusselt(), wall_found = true, coolant..., n, n_parallel)
    fuel = FuelRod(; name = :fuel, fuel..., n, length = nothing, n_parallel = n_rods * n_parallel)
    kinetics = PointKinetics(; name = :kinetics, critical = !power_given, kinetics..., feedback = true)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    q = Quantities()
    shares = quantity!(q, :shares, filled(shares, n))
    alpha_fuel, alpha_coolant = quantity!(q, :alpha_fuel, alpha_fuel), quantity!(q, :alpha_coolant, alpha_coolant)
    T_fuel_ref = quantity!(q, :T_fuel_ref, something(T_fuel_ref, 0.0))
    T_coolant_ref = quantity!(q, :T_coolant_ref, something(T_coolant_ref, 0.0))
    @variables T_coolant(t) [description = "Mean temperature of the coolant, by mass"] rho_absorbers(t) [description = "Reactivity of the absorbers in the coolant"]
    mass(i) = coolant.rho[i] * at(coolant.geometry.area, i) * at(coolant.geometry.dlength, i)
    eqs = [
        connect(port_a, coolant.port_a), connect(coolant.port_b, port_b), connect(fuel.outer, coolant.heat_port),
        T_coolant ~ sum(mass(i) * coolant.T[i] for i in 1:n) / sum(mass(i) for i in 1:n),
        kinetics.rho_feedback ~ alpha_fuel * (fuel.T_fuel - T_fuel_ref) + alpha_coolant * (T_coolant - T_coolant_ref) + rho_absorbers,
        [fuel.heat[i] ~ kinetics.Q_total * shares[i] / sum(shares[j] for j in 1:n) for i in 1:n]...,
    ]
    atoms(i) = [coolant.C[i, k] * mass(i) for k in eachindex(trace_sizes(medium))]
    share(i) = shares[i] * n / sum(shares[j] for j in 1:n) # the flux there over the mean
    if absorbers === nothing
        push!(eqs, rho_absorbers ~ 0)
    else
        push!(eqs, rho_absorbers ~ -coolant.n_parallel * sum(per_flux(absorbers, atoms(i), 0, 0, 0).caught * share(i) for i in 1:n) / kinetics.neutrons)
        append!(eqs, [coolant.trace_gen[i, k] ~ rate for i in 1:n for (k, rate) in enumerate(balances(absorbers, atoms(i); flux = kinetics.flux * share(i)))])
    end
    # One size for each thing: the channel takes those of the rods, and the rods the length of the channel
    bindings = [
        fuel.length => coolant.geometry.length,
        coolant.geometry.tube_diameter => 2 * (fuel.r_inner + sum(collect(fuel.thickness))),
        coolant.geometry.tube_length => coolant.geometry.length,
        coolant.geometry.n_tubes => fuel.n_parallel / coolant.n_parallel,
    ]
    return System([q.equations; eqs], t, [q.variables; T_coolant; rho_absorbers], q.parameters; name, systems = [port_a, port_b, coolant, fuel, kinetics], bindings)
end
