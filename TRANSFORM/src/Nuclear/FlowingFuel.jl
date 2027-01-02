export FlowingFuel

"""
    FlowingFuel(; name, Q_nominal, nuclides, n = 1, V = nothing, fissile = (;), shares = ones(n), importance = ones(n), rho = 0, feedback = false, critical = false, Q_start = Q_nominal,
                Lambda = 1.0e-5, neutron_source = 0, Q_fission = nothing)

The power of a reactor whose fuel flows, such as a molten salt: precursors of the delayed neutrons and fission products leave the core with the fuel and come back. For a channel of salt take a
[`FuelSaltChannel`](@ref), which joins this to a pipe. TRANSFORM: `PointKinetics_L1_atomBased_external` and its `_sparseMatrix`.

- `nuclides`: all that the fuel carries, as [`Nuclides`](@ref), such as `merge(Nuclides(FLIBE_PRECURSORS), iodine_and_xenon())`. Those with a `beta` give the delayed neutrons.
- `n` volumes, and two equations for you to give: `atoms[i, k]` of each nuclide in each volume, and what becomes of `made[i, k]`, the atoms per second that fissions, captures and decays make there.
- `fissile = (; Sigma_f, nu = 2.4, w_f)` and the volumes `V` in m³: the fuel where it is not in the list of nuclides, as for [`PointKinetics`](@ref). `V` is a number for each volume, or `Input(n)`.
- `shares`: the fission power of each volume in relation to the others. `importance`: what a neutron born in it is worth in relation to the others, for instance the adjoint flux. Both matter only by their ratios.
- `rho`, `feedback`, `Q_start`, `Lambda` and `Q_fission` as for [`PointKinetics`](@ref), but the nuclides count with all of their reactivity, and `Q_nominal` is fission power alone.
  `critical = true` adds the reactivity that makes the power steady at the start with the precursors that are there.
- `neutron_source`: neutrons per second from elsewhere.

`Q_fission` is the fission power, `heat[i]` the heat in W that stays in a volume: fissions, and the electrons of the decays. The gamma rays are in `heat_far[i]`, for you to send where they go. `rho_total` is the reactivity, with
`rho_nuclides` in it, and `flux[i]` the neutron flux.
"""
@component function FlowingFuel(;
        name, Q_nominal, nuclides, n = 1, V = nothing, fissile = (;), shares = ones(n), importance = ones(n), rho = 0, feedback = false, critical = false, Q_start = Q_nominal, Lambda = 1.0e-5,
        neutron_source = 0, Q_fission = nothing
    )
    given, nN = Q_fission, length(nuclides)
    q = Quantities()
    rho, neutron_source = quantity!(q, :rho, rho), quantity!(q, :neutron_source, neutron_source)
    shares, importance = quantity!(q, :shares, filled(shares, n)), quantity!(q, :importance, filled(importance, n))
    V = V === nothing ? zeros(n) : quantity!(q, :V, V isa Input ? V : filled(V, n))
    fissile = (; Sigma_f = 0, nu = 2.4, w_f = 200MeV, fissile...)
    fuel = [only(@parameters $name = value) for (name, value) in pairs(fissile)]
    Sigma_f, nu, w_f = fuel
    pars = @parameters begin
        Q_nominal = Q_nominal, [description = "Nominal fission power in W"]
        Q_start = Q_start, [description = "Fission power at the start in W"]
        Lambda = Lambda, [description = "Generation time of the prompt neutrons in s"]
    end
    vars = @variables begin
        (atoms(t))[1:n, 1:nN], [description = "Atoms of each nuclide in each volume"]
        (made(t))[1:n, 1:nN], [description = "Atoms of each nuclide that are made in each volume, per second"]
        (heat(t))[1:n], [description = "Heat that stays in each volume"]
        (heat_far(t))[1:n], [description = "Heat of the gamma rays from the decays in each volume"]
        (flux(t))[1:n], [description = "Neutron flux in 1/(m²·s)"]
        Q_fission(t), [description = "Fission power"]
        power(t), [description = "Fission power over the nominal power"]
        rho_feedback(t), [description = "Reactivity from the temperatures"]
        rho_nuclides(t), [description = "Reactivity of the nuclides that catch neutrons"]
        rho_critical(t), [description = "Reactivity that makes the start steady"]
        rho_total(t), [description = "Reactivity"]
    end
    in_volume(i) = [atoms[i, k] for k in 1:nN]
    unit = [per_flux(nuclides, in_volume(i), V[i] * Sigma_f, nu, w_f) for i in 1:n]
    share(i) = shares[i] / sum(shares[j] for j in 1:n)
    # Neutrons of fission for 1 J of the whole core, and the worth of one born in a volume over that of the mean
    neutrons(i) = share(i) * unit[i].neutrons / unit[i].energy
    per_joule = sum(neutrons(i) for i in 1:n)
    weight(i) = importance[i] * per_joule / sum(importance[j] * neutrons(j) for j in 1:n)
    beta = sum(property(nuclides, :beta))
    delayed(i) = sum((entry.beta > 0 ? entry.lambda * atoms[i, k] : 0 for (k, entry) in enumerate(nuclides.data)); init = 0)
    # Over the nominal power, as 1/s times Lambda
    others = (sum(weight(i) * delayed(i) for i in 1:n) + neutron_source) / (per_joule * Q_nominal)
    eqs = Equation[
        Q_fission ~ Q_nominal * power
        rho_nuclides ~ -sum(weight(i) * unit[i].caught * share(i) / unit[i].energy for i in 1:n) / per_joule
        rho_total ~ rho + rho_feedback + rho_nuclides + rho_critical
    ]
    for i in 1:n
        balance = balances(nuclides, in_volume(i); fissions = unit[i].fissions * flux[i], flux = flux[i], neutrons = unit[i].neutrons * flux[i])
        rates = decay_rates(nuclides, in_volume(i))
        push!(eqs, flux[i] ~ Q_fission * share(i) / unit[i].energy, heat[i] ~ Q_fission * share(i) + sum(property(nuclides, :w_near) .* rates), heat_far[i] ~ sum(property(nuclides, :w_far) .* rates))
        append!(eqs, [made[i, k] ~ balance[k] for k in 1:nN])
    end
    starts = Any[]
    if given === nothing
        push!(eqs, D(power) ~ ((rho_total - beta) * power + others) / Lambda)
        push!(starts, power => Q_start / Q_nominal)
    else
        push!(eqs, Q_fission ~ quantity!(q, :Q_given, given))
    end
    feedback || push!(eqs, rho_feedback ~ 0)
    if critical
        push!(eqs, D(rho_critical) ~ 0)
        push!(starts, rho_critical => beta - others / power - rho - rho_feedback - rho_nuclides)
    else
        push!(eqs, rho_critical ~ 0)
    end
    return System([q.equations; eqs], t, [q.variables; vars], [q.parameters; fuel; pars]; name, initial_conditions = starts)
end
