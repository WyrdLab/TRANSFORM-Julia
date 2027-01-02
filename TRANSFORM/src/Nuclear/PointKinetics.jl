export PointKinetics

"""
    PointKinetics(; name, Q_nominal, rho = 0, feedback = false, critical = false, Q_start = Q_nominal, precursors = TRACE_PRECURSORS, Lambda = 1.0e-5,
                  decay_heat = nothing, nuclides = nothing, fissile = (;), atoms = (;), held = (), Q_external = 0, Q_fission = nothing, history = nothing)

The power of a reactor whose fuel stays in place. TRANSFORM: `Nuclear.ReactorKinetics.PointKinetics_L1_powerBased`.

- `Q_nominal`: the power in W, with the decay heat. `Q_start`: that at the start.
- `rho`: the reactivity from outside, for example of control rods: a number, or an expression in time. 0.001 is 100 pcm.
- `feedback = true`: adds a variable `rho_feedback`, for which the model around gives an equation, for example with the temperature of the fuel. A [`CoreChannel`](@ref) does this.
- `critical = true`: adds the reactivity `rho_critical`, which stays as it is and makes the fission power steady at the start, if it is above 0 and not given by `Q_fission`. The decay heat after a `history` still changes. `rho` and the feedback then count from there.
- `precursors`: [`PrecursorGroups`](@ref). `Lambda`: the generation time of the prompt neutrons in s.
- `decay_heat`: a [`DecayHeat`](@ref), or none: then that of the `nuclides`.
- `nuclides`: the [`Nuclides`](@ref) in the fuel, such as [`iodine_and_xenon`](@ref). Their reactivity counts with the change since the start. `fissile = (; V, Sigma_f, nu = 2.4, w_f)` is the fuel: its volume in m³, its
  macroscopic fission cross-section in 1/m, and the neutrons and the energy in J of a fission, 200 MeV unless you say so; with `ans_decay_heat` take that of the standard. Leave it out where the fuel is in the list, as in
  [`URANIUM_XENON`](@ref). `atoms = (; U235 = 2.0e25, ...)`: how many there are at the start; all others start as after long operation with these. Those in `held = (:U235,)` stay as they are.
- `Q_external`: the power from a source of neutrons, as `Lambda` times the rate at which it alone would raise the power. A reactor that is shut down for long needs one.
- `Q_fission`: gives the fission power, a number or an expression in time, and leaves out the balance of the neutrons. Without `Q_start`, all begins as after long operation at its first value.
- `history`: rows of `[time power]` up to the start, with the decay heat. Precursors, decay heat and nuclides then start as this left them, all from none but those in `atoms`, and the power starts with the last one. Without it all
  start as after long operation at `Q_start`. To change the history, the groups or, with nuclides, the fuel, build the model again.

`Q_total` is the sum of `Q_fission` and `Q_decay`; `rho_total` the reactivity. Inside, all is counted in parts of `Q_nominal`, and each group over its amount at steady nominal power: so the
absolute tolerance of the solver is one of the power, and a reactor far below its power needs a small one.
"""
@component function PointKinetics(;
        name, Q_nominal, rho = 0, feedback = false, critical = false, Q_start = nothing, precursors = TRACE_PRECURSORS, Lambda = 1.0e-5,
        decay_heat = nothing, nuclides = nothing, fissile = (;), atoms = (;), held = (), Q_external = 0, Q_fission = nothing, history = nothing
    )
    groups, heat, given = precursors, decay_heat, Q_fission
    q = Quantities()
    rho, Q_external = quantity!(q, :rho, rho), quantity!(q, :Q_external, Q_external)
    nC = length(groups.lambdas)
    pars = @parameters begin
        Q_nominal = Q_nominal, [description = "Nominal power with the decay heat in W"]
        Lambda = Lambda, [description = "Generation time of the prompt neutrons in s"]
        lambdas[1:nC] = groups.lambdas, [description = "Decay constant of each group of precursors in 1/s"]
        betas[1:nC] = groups.betas, [description = "Fraction of the neutrons from each group of precursors"]
    end
    vars = @variables begin
        Q_fission(t), [description = "Fission power"]
        Q_decay(t), [description = "Decay heat"]
        Q_total(t), [description = "Fission power and decay heat"]
        rho_feedback(t), [description = "Reactivity from the temperatures"]
        rho_products(t), [description = "Change of the reactivity of the fission products since the start"]
        rho_critical(t), [description = "Reactivity that makes the start steady"]
        rho_total(t), [description = "Reactivity"]
        (c(t))[1:nC], [description = "Precursors of each group over those at steady nominal power"]
        power(t), [description = "Fission power over the nominal power"]
    end
    append!(pars, heat === nothing ? [] : @parameters lambdas_decay[1:length(heat.lambdas)] = heat.lambdas fractions_decay[1:length(heat.lambdas)] = heat.fractions)
    l_decay, f_decay = heat === nothing ? ([], []) : (collect(lambdas_decay), collect(fractions_decay))

    knows_flux = nuclides !== nothing || !isempty(fissile)
    if knows_flux
        fissile = (; V = 0, Sigma_f = 0, nu = 2.4, w_f = 200MeV, fissile...)
        fuel = [only(@parameters $name = value) for (name, value) in pairs(fissile)]
        V, Sigma_f, nu, w_f = fuel
        append!(pars, fuel)
        append!(vars, @variables flux(t) [description = "Neutron flux in 1/(m²·s)"] neutrons(t) [description = "Neutrons from fission per second over the flux, in m²"])
    end
    if nuclides !== nothing
        N = only(@variables (N(t))[1:length(nuclides)] [description = "Atoms of each nuclide in the fuel"])
        push!(vars, N)
        start_of = StartOf(nuclides, [get(atoms, name, NaN) for name in nuclides.names])
    end

    # Start
    fission_share = 1 / (1 + sum(f_decay; init = 0))
    if history === nothing && given !== nothing && Q_start === nothing
        power_start = power
        c_start, e_start = fill(power_start, nC), fill(power_start, length(l_decay))
    elseif history === nothing
        append!(pars, @parameters Q_start = Q_start === nothing ? Q_nominal : Q_start [description = "Power at the start in W, with the decay heat"])
        power_start = (heat === nothing && nuclides !== nothing ? start_power(start_of, Q_start, fuel) : Q_start * fission_share) / Q_nominal
        c_start, e_start = fill(power_start, nC), fill(power_start, length(l_decay))
    else
        l, f = [groups.lambdas; heat === nothing ? [] : heat.lambdas], [zeros(nC); heat === nothing ? [] : heat.fractions]
        last_power, amounts = after_history(history, l, f)
        if nuclides !== nothing
            fissions = heat === nothing ? nothing : [after_history(history[1:i, :], l, f)[1] for i in axes(history, 1)]
            fissions, N_start = atoms_after(start_of, history, fissions, held, collect(Float64, values(fissile)))
            last_power, amounts = after_history([history[:, 1] fissions], l, zero(f))
        end
        append!(pars, @parameters Q_fission_start = last_power [description = "Fission power at the end of the history in W"] amounts_start[1:length(amounts)] = amounts [description = "Steady fission power in W that would hold each group where the history left it"])
        power_start = Q_fission_start / Q_nominal
        c_start, e_start = [amounts_start[j] / Q_nominal for j in 1:nC], [amounts_start[j] / Q_nominal for j in (nC + 1):length(amounts)]
    end
    starts = Any[c => collect(c_start)]

    balance = ((rho_total - sum(collect(betas))) * power + sum(betas[j] * c[j] for j in 1:nC) + Q_external / Q_nominal) / Lambda
    eqs = Equation[
        rho_total ~ rho + rho_feedback + rho_products + rho_critical
        Q_fission ~ Q_nominal * power
        Q_total ~ Q_fission + Q_decay
        [D(c[j]) ~ lambdas[j] * (power - c[j]) for j in 1:nC]
    ]
    if given === nothing
        push!(eqs, D(power) ~ balance)
        push!(starts, power => power_start)
    else
        push!(eqs, Q_fission ~ quantity!(q, :Q_given, given))
    end
    feedback || push!(eqs, rho_feedback ~ 0)
    if critical
        push!(eqs, D(rho_critical) ~ 0)
        # Solved for by hand: as an equation of the start, ModelingToolkit 11.50 fails on it together with a steady start of the coolant
        push!(starts, rho_critical => sum(betas[j] * (1 - c[j] / power) for j in 1:nC) - Q_external / Q_nominal / power - rho - rho_feedback - rho_products)
    else
        push!(eqs, rho_critical ~ 0)
    end

    if heat === nothing
        push!(eqs, Q_decay ~ (nuclides === nothing ? 0 : sum((property(nuclides, :w_near) .+ property(nuclides, :w_far)) .* decay_rates(nuclides, N))))
    else
        append!(vars, @variables (e(t))[1:length(l_decay)] [description = "Decay heat of each group over that at steady nominal power"])
        append!(eqs, [D(e[j]) ~ l_decay[j] * (power - e[j]) for j in eachindex(l_decay)])
        push!(eqs, Q_decay ~ Q_nominal * sum(f_decay[j] * e[j] for j in eachindex(l_decay)))
        push!(starts, e => collect(e_start))
    end

    if nuclides === nothing
        push!(eqs, rho_products ~ 0)
        knows_flux && push!(eqs, flux ~ Q_fission / (w_f * Sigma_f * V), neutrons ~ nu * Sigma_f * V)
    else
        nP = length(nuclides)
        append!(vars, @variables (x(t))[1:nP] [description = "The same over the fissions in 1000 s at nominal power"] rho_before(t) [description = "Reactivity that the nuclides took at the start"])
        # Number of atoms at the start, and the unit in which the solver sees them
        if history === nothing
            before = [start_atom(start_of, j, Q_nominal * power_start, fuel) for j in 1:nP]
        else
            append!(pars, @parameters N_start[1:nP] = N_start [description = "Atoms of each nuclide that the history left"])
            before = collect(N_start)
        end
        unit = 1000 * Q_nominal / 200MeV
        now, then = (per_flux(nuclides, n, V * Sigma_f, nu, w_f) for n in (N, before))
        made = balances(nuclides, N; fissions = now.fissions * flux, flux, neutrons = now.neutrons * flux)
        append!(eqs, [N[j] ~ unit * x[j] for j in 1:nP])
        append!(eqs, [D(x[j]) ~ (nuclides.names[j] in held ? 0 : made[j] / unit) for j in 1:nP])
        push!(eqs, flux ~ Q_fission / now.energy, neutrons ~ now.neutrons, rho_products ~ rho_before - now.caught / now.neutrons, D(rho_before) ~ 0)
        push!(starts, x => before / unit, rho_before => then.caught / then.neutrons)
    end
    return System([q.equations; eqs], t, [q.variables; vars], [q.parameters; pars]; name, initial_conditions = starts)
end

"""
    after_history(history, lambdas, fractions)

What a history of the power leaves behind. `history` has a row `[time power]` for each point and two rows with the same time for a jump; the power is that with the heat
`fractions` of the groups. The fission power goes in a straight line from one point to the next. Gives the last fission power, and for each group its amount over that at steady 1 W. All groups start empty, so begin the history early enough.
TRANSFORM: `Initial_powerBased_powerHistory`.
"""
function after_history(history, lambdas, fractions)
    amounts, power = zeros(length(lambdas)), history[1, 2]
    for i in 2:size(history, 1)
        x = lambdas * (history[i, 1] - history[i - 1, 1])
        # Exact for a straight line from P to P + d: amount * exp(-x) + P * (1 - exp(-x)) + d * late
        late = [y < 1.0e-3 ? y / 2 - y^2 / 6 + y^3 / 24 : 1 + expm1(-y) / y for y in x]
        kept = amounts .* exp.(-x) - power * expm1.(-x) - power * late # all but the part with the new power
        power = (history[i, 2] - sum(fractions .* kept)) / (1 + sum(fractions .* late))
        amounts = kept + power * late
    end
    return power, amounts
end
