export FuelSaltChannel

"""
    FuelSaltChannel(; name, salt, nuclides, kinetics, n = 10, n_parallel = 1, shares = ones(n), alpha_salt = 0, T_ref = nothing, gamma_share = 1)

The core of a reactor whose fuel is dissolved in the salt that flows through it: a pipe joined to [`FlowingFuel`](@ref). The salt is heated in itself, and carries precursors and fission products away and back again.

- `salt = (; medium, geometry, start, ...)`: the keywords of a [`GenericPipe`](@ref) for one channel, such as `heat_transfer` to a moderator at its `heat_port`, but not `Q_gen` and `trace_gen`, which are set here. The medium is
  `WithTraces(FLiBe(), nuclides)`, and so it is in all of the loop. The concentrations at the start are in `start`, in atoms per kg.
- `nuclides`: as in the medium, see [`Nuclides`](@ref).
- `kinetics = (; Q_nominal, ...)`: the keywords of [`FlowingFuel`](@ref), for all channels together. `fissile` needs no volume.
- `n` volumes along the flow, `n_parallel` equal channels. `shares`: the fission power of each volume in relation to the others.
- `alpha_salt`: what one kelvin more adds to the reactivity, for the mean temperature of the salt by mass. `T_ref`: where it adds nothing; needed unless `critical = true`.
- `gamma_share`: the part of the gamma rays from decays that heats the salt. The rest is lost, unless you send `kinetics.heat_far` somewhere.

Outside of the core the nuclides decay in the pipes that say so, with [`decaying`](@ref) and [`decay_heating`](@ref). The parts are `channel.salt` and `channel.kinetics`. `T_salt` is the mean temperature.
"""
@component function FuelSaltChannel(; name, salt, nuclides, kinetics, n = 10, n_parallel = 1, shares = ones(n), alpha_salt = 0, T_ref = nothing, gamma_share = 1)
    medium = salt.medium
    collect(trace_names(medium)) == nuclides.names || throw(ArgumentError("the medium must carry the nuclides: WithTraces(medium, nuclides)"))
    get(kinetics, :critical, false) || haskey(kinetics, :Q_fission) || isequal(alpha_salt, 0) || T_ref !== nothing || throw(ArgumentError("give T_ref, or critical = true"))
    (haskey(salt, :Q_gen) || haskey(salt, :trace_gen)) && throw(ArgumentError("Q_gen and trace_gen of the salt are set here"))
    salt = GenericPipe(; name = :salt, salt..., n, n_parallel, Q_gen = Input(n), trace_gen = Input())
    kinetics = FlowingFuel(; name = :kinetics, kinetics..., nuclides, n, V = Input(n), shares, feedback = true)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    q = Quantities()
    alpha_salt, T_ref = quantity!(q, :alpha_salt, alpha_salt), quantity!(q, :T_ref, something(T_ref, 0.0))
    gamma_share = quantity!(q, :gamma_share, gamma_share)
    @variables T_salt(t) [description = "Mean temperature of the salt, by mass"]
    volume(i) = at(salt.geometry.area, i) * at(salt.geometry.dlength, i)
    eqs = [
        connect(port_a, salt.port_a), connect(salt.port_b, port_b),
        T_salt ~ sum(salt.rho[i] * volume(i) * salt.T[i] for i in 1:n) / sum(salt.rho[i] * volume(i) for i in 1:n),
        kinetics.rho_feedback ~ alpha_salt * (T_salt - T_ref),
    ]
    for i in 1:n
        push!(eqs, kinetics.V[i] ~ salt.n_parallel * volume(i), salt.Q_gen[i] ~ (kinetics.heat[i] + gamma_share * kinetics.heat_far[i]) / salt.n_parallel)
        append!(eqs, [kinetics.atoms[i, k] ~ salt.C[i, k] * salt.rho[i] * kinetics.V[i] for k in 1:length(nuclides)])
        append!(eqs, [salt.trace_gen[i, k] ~ kinetics.made[i, k] / salt.n_parallel for k in 1:length(nuclides)])
    end
    return System([q.equations; eqs], t, [q.variables; T_salt], q.parameters; name, systems = [port_a, port_b, salt, kinetics])
end
