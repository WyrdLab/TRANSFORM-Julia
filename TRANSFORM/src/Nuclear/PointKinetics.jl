export PointKinetics

"""
    PointKinetics(; name, Q_nominal, rho = 0, feedback = false, critical = false, Q_start = Q_nominal, precursors = TRACE_PRECURSORS, Lambda = 1.0e-5,
                  decay_heat = nothing, fission_products = nothing, Q_external = 0, Q_fission = nothing, history = nothing)

The power of a reactor whose fuel stays in place. TRANSFORM: `Nuclear.ReactorKinetics.PointKinetics_L1_powerBased`.

- `Q_nominal`: the power in W, with the decay heat. `Q_start`: that at the start.
- `rho`: the reactivity from outside, for example of control rods: a number, or an expression in time. 0.001 is 100 pcm.
- `feedback = true`: adds a variable `rho_feedback`, for which the model around gives an equation, for example with the temperature of the fuel. A [`CoreChannel`](@ref) does this.
- `critical = true`: adds the reactivity `rho_critical`, which stays as it is and makes the fission power steady at the start, if it is above 0 and not given by `Q_fission`. The decay heat after a `history` still changes. `rho` and the feedback then count from there.
- `precursors`: [`PrecursorGroups`](@ref). `Lambda`: the generation time of the prompt neutrons in s.
- `decay_heat`: a [`DecayHeat`](@ref), or none. `fission_products`: [`FissionProducts`](@ref), or none; they count with the change since the start. With `ans_decay_heat` give them its energy of a fission, `w_f`.
- `Q_external`: the power from a source of neutrons, as `Lambda` times the rate at which it alone would raise the power. A reactor that is shut down for long needs one.
- `Q_fission`: gives the fission power, a number or an expression in time, and leaves out the balance of the neutrons.
- `history`: rows of `[time power]` up to the start, with the decay heat. Precursors and decay heat then start as this left them, and the power starts with the last one. Without it all
  start as after long operation at `Q_start`. To change the history or the groups, build the model again.

`Q_total` is the sum of `Q_fission` and `Q_decay`; `rho_total` the reactivity. Inside, all is counted in parts of `Q_nominal`, and each group over its amount at steady nominal power: so the
absolute tolerance of the solver is one of the power, and a reactor far below its power needs a small one.
"""
@component function PointKinetics(;
        name, Q_nominal, rho = 0, feedback = false, critical = false, Q_start = nothing, precursors = TRACE_PRECURSORS, Lambda = 1.0e-5,
        decay_heat = nothing, fission_products = nothing, Q_external = 0, Q_fission = nothing, history = nothing
    )
    groups, heat, products, given = precursors, decay_heat, fission_products, Q_fission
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

    # Start
    fission_share = 1 / (1 + sum(f_decay; init = 0))
    if history === nothing
        append!(pars, @parameters Q_start = Q_start === nothing ? Q_nominal : Q_start [description = "Power at the start in W, with the decay heat"])
        power_start = Q_start * fission_share / Q_nominal
        c_start, e_start = fill(power_start, nC), fill(power_start, length(l_decay))
    else
        last_power, amounts = after_history(history, [groups.lambdas; heat === nothing ? [] : heat.lambdas], [zeros(nC); heat === nothing ? [] : heat.fractions])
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
        push!(eqs, Q_decay ~ 0)
    else
        append!(vars, @variables (e(t))[1:length(l_decay)] [description = "Decay heat of each group over that at steady nominal power"])
        append!(eqs, [D(e[j]) ~ l_decay[j] * (power - e[j]) for j in eachindex(l_decay)])
        push!(eqs, Q_decay ~ Q_nominal * sum(f_decay[j] * e[j] for j in eachindex(l_decay)))
        push!(starts, e => collect(e_start))
    end

    if products === nothing
        push!(eqs, rho_products ~ 0)
    else
        nP = length(products.names)
        append!(pars, @parameters V = products.V Sigma_f = products.Sigma_f nu = products.nu w_f = products.w_f sigmas[1:nP] = products.sigmas lambdas_products[1:nP] = products.lambdas yields[1:nP] = products.yields)
        append!(vars, @variables (N(t))[1:nP] [description = "Atoms of each fission product in the fuel"] (x(t))[1:nP] [description = "The same over the fissions in 1000 s at nominal power"] flux(t) [description = "Neutron flux in 1/(m²·s)"])
        fissions(part) = Q_nominal * part / w_f
        flux_at(part) = fissions(part) / (Sigma_f * V)
        unit = 1000 * fissions(1)
        source(j, part, amount) = yields[j] * fissions(part) + (products.parents[j] == 0 ? 0 : lambdas_products[products.parents[j]] * amount[products.parents[j]])
        steady = []
        for j in 1:nP
            products.parents[j] < j || throw(ArgumentError("a fission product comes after its parent"))
            loss = lambdas_products[j] + sigmas[j] * flux_at(power_start)
            push!(steady, ifelse(loss > 0, source(j, power_start, steady) / loss, 0)) # one that stays for ever starts with none
            push!(eqs, N[j] ~ unit * x[j], D(x[j]) ~ (source(j, power, N) - (lambdas_products[j] + sigmas[j] * flux) * N[j]) / unit)
        end
        worth(amount) = -sum(sigmas[j] * amount[j] for j in 1:nP) / (nu * Sigma_f * V)
        push!(eqs, flux ~ flux_at(power), rho_products ~ worth(N) - worth(steady))
        push!(starts, x => [s / unit for s in steady])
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
