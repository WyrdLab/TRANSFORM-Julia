export Nuclides, barn, decaying, decay_heating, equilibrium, iodine_and_xenon, TRITIUM, FLIBE_ACTIVATION, URANIUM_XENON

"1 barn in m², for cross-sections: `2.6e6barn`."
const barn = 1.0e-28
const MeV = 1.6022e-13 # as TRANSFORM has it

const NUCLIDE = (
    lambda = 0.0, decays_to = (;), sigma = 0.0, captures_to = (;), yield = 0.0, beta = 0.0, w_near = 0.0, w_far = 0.0,
    sigma_fission = 0.0, nu = 0.0, w_fission = 0.0, w_capture = 0.0,
)

"""
    Nuclides(; names...)
    Nuclides(precursors::PrecursorGroups)
    merge(a::Nuclides, b::Nuclides, ...)

A list of nuclides that decay, catch neutrons and turn into each other: fission products, what makes tritium in a salt, precursors of the delayed neutrons, and fuel that burns up. Each has its name and a group
of numbers, all 0 unless you give them:

    Nuclides(
        I135 = (lambda = log(2) / 23760, yield = 0.061, decays_to = (Xe135 = 1,)),
        Xe135 = (lambda = log(2) / 32760, yield = 0.003, sigma = 2.6e6barn),
    )

- `lambda`: the decay constant in 1/s. `decays_to`: what it turns into, with the share of the decays. What is not in the list is not followed.
- `sigma`: the cross-section in m² for all that takes a neutron away, fission too. `captures_to`: what comes of it, with the cross-section for that.
- `yield`: atoms per fission, in a fuel whose own atoms are not in the list. `beta`: the share of all neutrons of fission that come late, from the decay of this one.
- `w_near`, `w_far`: the energy in J of a decay that stays close, from electrons, and that of its gamma rays.
- For a fuel in the list: `sigma_fission`, its part of `sigma`; `nu` neutrons and `w_fission` in J per fission. Its products come by `captures_to`, with the yield times `sigma_fission`. `w_capture`: energy in J for each
  neutron that is caught.

There are [`iodine_and_xenon`](@ref), [`fission_products_91`](@ref), [`fission_products_lumped`](@ref), [`TRITIUM`](@ref), [`FLIBE_ACTIVATION`](@ref) and [`URANIUM_XENON`](@ref). They go to [`PointKinetics`](@ref) for
fuel that stays in place, and to [`FlowingFuel`](@ref) or a [`FuelSaltChannel`](@ref) for fuel that flows. TRANSFORM: the records in `Nuclear.ReactorKinetics.Data` and `SparseMatrix.Data`.
"""
struct Nuclides
    names::Vector{Symbol}
    data::Vector{NamedTuple}
    function Nuclides(names, data)
        allunique(names) || throw(ArgumentError("a nuclide is in the list twice: $names"))
        for entry in data, key in keys(entry)
            haskey(NUCLIDE, key) || throw(ArgumentError("a nuclide has no $key, only $(keys(NUCLIDE))"))
        end
        return new(names, [merge(NUCLIDE, entry) for entry in data])
    end
end
Nuclides(; entries...) = Nuclides(collect(Symbol, keys(entries)), collect(NamedTuple, values(values(entries))))
Nuclides(groups::PrecursorGroups) = Nuclides([Symbol(:delayed_, j) for j in eachindex(groups.lambdas)], [(; lambda, beta) for (lambda, beta) in zip(groups.lambdas, groups.betas)])
Base.merge(a::Nuclides, more::Nuclides...) = Nuclides(reduce(vcat, (b.names for b in more); init = a.names), reduce(vcat, (b.data for b in more); init = a.data))
Base.length(nuclides::Nuclides) = length(nuclides.names)

"    WithTraces(medium, nuclides::Nuclides; size = 1.0e14)\n\nThe fluid with all of the list as traces, in atoms per kg. `size` is their usual amount, see [`WithTraces`](@ref); a smaller one follows them closer to 0."
Media.WithTraces(medium::AbstractMedium, nuclides::Nuclides; size = 1.0e14) = WithTraces(medium; (name => size for name in nuclides.names)...)

property(nuclides, key) = [entry[key] for entry in nuclides.data]
decay_rates(nuclides, N) = [entry.lambda * N[j] for (j, entry) in enumerate(nuclides.data)]

# Atoms of each nuclide that decay and captures of the others make per second. With an empty list of neutrons: outside of the core
function balances(nuclides, N; fissions = 0, flux = 0, neutrons = 0)
    made = Any[entry.yield * fissions + entry.beta * neutrons - (entry.lambda + entry.sigma * flux) * N[j] for (j, entry) in enumerate(nuclides.data)]
    for (j, entry) in enumerate(nuclides.data), (rate, daughters) in ((entry.lambda, entry.decays_to), (flux, entry.captures_to)), (daughter, part) in pairs(daughters)
        k = findfirst(==(daughter), nuclides.names)
        k === nothing || (made[k] += rate * part * N[j])
    end
    return made
end

# What a neutron flux of 1/(m²·s) does in the fuel of one volume: energy in W, neutrons and fissions per second. `Sigma_V` is the fission cross-section of a fuel that is not in the list, in m²
function per_flux(nuclides, N, Sigma_V, nu, w_f)
    sums(f) = sum((f(entry) * N[j] for (j, entry) in enumerate(nuclides.data) if f(entry) != 0); init = 0)
    return (;
        energy = w_f * Sigma_V + sums(e -> e.w_fission * e.sigma_fission + e.w_capture * e.sigma), neutrons = nu * Sigma_V + sums(e -> e.nu * e.sigma_fission),
        fissions = Sigma_V, caught = sums(e -> e.sigma_fission > 0 ? 0.0 : e.sigma),
    )
end

"""
    decaying(nuclides)
    decay_heating(nuclides)

For a pipe or a volume outside of the core, as its `trace_gen` and its `Q_gen`: the nuclides decay there, and all the heat of that stays in the fluid. The traces of the fluid are those of the list, in its order.

    GenericPipe(; medium = WithTraces(salt, nuclides), trace_gen = decaying(nuclides), Q_gen = decay_heating(nuclides), ...)
"""
decaying(nuclides::Nuclides) = v -> balances(nuclides, v.C .* v.mass)
decay_heating(nuclides::Nuclides) = v -> sum((property(nuclides, :w_near) .+ property(nuclides, :w_far)) .* decay_rates(nuclides, v.C .* v.mass))

"""
    equilibrium(nuclides; fissions = 0, flux, atoms = (;), nu = 2.4)

The atoms of each nuclide after long operation with `fissions` per second of a fuel that is not in the list and gives `nu` neutrons in each, in the neutron `flux` in 1/(m²·s). Those in `atoms`, such as `(U235 = 2.0e25,)`, stay at
that amount. One that is made and neither decays nor catches neutrons has no such amount and gets 0. TRANSFORM: `Initial_FissionProducts`.
"""
equilibrium(nuclides::Nuclides; fissions = 0, flux, atoms = (;), nu = 2.4) = equilibrium_atoms(nuclides, [get(atoms, name, NaN) for name in nuclides.names], fissions, flux, nu)
# In a known flux the atoms change by M * N + m * fissions, those of a fuel that is not in the list
function linear_balances(nuclides, flux, nu)
    n = length(nuclides)
    one_of(j) = 1.0 * (1:n .== j)
    M = reduce(hcat, [balances(nuclides, one_of(j); flux, neutrons = flux * per_flux(nuclides, one_of(j), 0, 0, 0).neutrons) for j in 1:n])
    return Float64.(M), Float64.(balances(nuclides, zeros(n); fissions = 1, neutrons = nu))
end
function equilibrium_atoms(nuclides, given, fissions, flux, nu)
    M, m = linear_balances(nuclides, flux, nu)
    constant = m * fissions
    for j in 1:length(nuclides)
        M[j, j] == 0 || !isnan(given[j]) || continue
        M[j, :] = 1.0 * (1:length(nuclides) .== j)
        constant[j] = isnan(given[j]) ? 0 : -given[j]
    end
    return M \ -constant
end
heat_of_decays(nuclides, N) = sum((property(nuclides, :w_near) .+ property(nuclides, :w_far)) .* decay_rates(nuclides, N))

# The same where a fission power in W is given; `fuel` holds V, Sigma_f, nu and w_f of a fuel that is not in the list
struct StartOf
    nuclides::Nuclides
    given::Vector{Float64}
end
function start_atoms(s::StartOf, Q, fuel)
    V, Sigma_f, nu, w_f = fuel
    N = replace(s.given, NaN => 0.0)
    for _ in 1:100 # what they catch gives energy too, and so changes the flux for the same power
        unit = per_flux(s.nuclides, N, V * Sigma_f, nu, w_f)
        before, flux = N, Q / unit.energy
        N = equilibrium_atoms(s.nuclides, s.given, unit.fissions * flux, flux, nu)
        isapprox(N, before; rtol = 1.0e-14) && break
    end
    return N
end
# The fission power that makes `Q` together with the decay heat after long operation
function start_power(s::StartOf, Q, fuel)
    excess(fission) = fission + heat_of_decays(s.nuclides, start_atoms(s, fission, fuel)) - Q
    a, b = 0.0, float(Q)
    y_a, y_b = excess(a), excess(b)
    for _ in 1:50 # secants
        (y_a == y_b || abs(y_b) <= 1.0e-14 * Q) && break
        a, b, y_a = b, b - y_b * (b - a) / (y_b - y_a), y_b
        y_b = excess(b)
    end
    return max(0.0, b)
end

# The fission power at each point of a history of the power, and the atoms at its end. `fissions`: that power where the decay heat does not come from the nuclides. Those that are not given start with none
function atoms_after(s::StartOf, history, fissions, held, fuel)
    (; nuclides) = s
    V, Sigma_f, nu, w_f = fuel
    n, free = length(nuclides), [!(name in held) for name in nuclides.names]
    N = replace(s.given, NaN => 0.0)
    alone, m = linear_balances(nuclides, 0.0, nu)
    per_flux_1 = (linear_balances(nuclides, 1.0e30, nu)[1] - alone) / 1.0e30 # in a flux of 1 the captures are lost in the rounding of the decays
    # The power goes in a straight line. Exact but for two things: the energy for a neutron is that of the middle of the step, and so are the atoms that the change of the flux around its mean finds
    function step(N, P_a, P_b, dt)
        N_end = N
        for _ in 1:3
            unit = per_flux(nuclides, (N + N_end) / 2, V * Sigma_f, nu, w_f)
            M = alone + (P_a + P_b) / 2 / unit.energy * per_flux_1
            caught = per_flux_1 * (N + N_end) / 2 / unit.energy
            per_watt = m * unit.fissions / unit.energy + caught
            size = max(maximum(abs, per_watt), 1.0e-30) / max(maximum(abs, M), 1.0e-30) # the matrix needs numbers of one size
            A = [free .* M * dt free .* per_watt * (dt / size) zeros(n) -free .* caught * (dt / size); zeros(1, n + 1) 1 0; zeros(2, n + 3)]
            N_end = size * (exp(A) * [N / size; P_a; P_b - P_a; (P_a + P_b) / 2])[1:n]
        end
        return N_end
    end
    parts = [range(0, 0.995, 200); 1 .- 0.005 * 0.5 .^ (1:15); 1.0] # finer towards the end of each line
    powers = [fissions === nothing ? history[1, 2] - heat_of_decays(nuclides, N) : fissions[1]]
    for i in 2:size(history, 1)
        dt, P_a = history[i, 1] - history[i - 1, 1], powers[end]
        through(P_b) = dt == 0 ? N : foldl((N, k) -> step(N, P_a + (P_b - P_a) * parts[k], P_a + (P_b - P_a) * parts[k + 1], dt * (parts[k + 1] - parts[k])), 1:(length(parts) - 1); init = N)
        P_b = fissions === nothing ? history[i, 2] - heat_of_decays(nuclides, N) : fissions[i]
        N_b = through(P_b)
        if fissions === nothing
            # The decay heat at the end goes almost in a straight line with the fission power there, so two secants find it
            for _ in 1:2
                P_c = history[i, 2] - heat_of_decays(nuclides, N_b)
                N_c = through(P_c)
                slope = P_c == P_b ? 0.0 : (heat_of_decays(nuclides, N_c) - heat_of_decays(nuclides, N_b)) / (P_c - P_b)
                P_b = P_c + (history[i, 2] - heat_of_decays(nuclides, N_c) - P_c) / (1 + slope)
                N_b = through(P_b)
            end
        end
        N = N_b
        push!(powers, P_b)
    end
    return powers, N
end
start_atom(s::StartOf, k, Q, fuel) = start_atoms(s, Q, fuel)[Int(k)]
@register_symbolic start_atom(s::StartOf, k, Q, fuel::AbstractVector)
@register_symbolic start_power(s::StartOf, Q, fuel::AbstractVector)

"""
    iodine_and_xenon()

[`Nuclides`](@ref) Te-135, I-135 and Xe-135 from the thermal fission of U-235. Data: Stacey, Nuclear Reactor Physics, chapter 6; energies ENDF/B-VIII.0. TRANSFORM: `fissionProducts_TeIXe_U235`, and with [`TRITIUM`](@ref)
`fissionProducts_H3TeIXe_U235`.
"""
iodine_and_xenon() = Nuclides(
    Te135 = (lambda = log(2) / 19, yield = 0.061, decays_to = (I135 = 1,), w_near = 2.408MeV, w_far = 0.384MeV),
    I135 = (lambda = log(2) / 23760, decays_to = (Xe135 = 1,), w_near = 0.339MeV, w_far = 1.578MeV),
    Xe135 = (lambda = log(2) / 32760, yield = 0.003, sigma = 2.6e6barn, w_near = 0.32MeV, w_far = 0.248MeV),
)

"[`Nuclides`](@ref) with H-3 alone: 1.08 of 10 000 fissions of U-235 make one."
const TRITIUM = Nuclides(H3 = (lambda = 1.782833500456991e-9, yield = 1.08e-4, w_near = 5.682e-3MeV))

"""
What turns into tritium in FLiBe, as [`Nuclides`](@ref): Li-6, Li-7, Be-9 and He-6, with cross-sections that are averages over the neutrons and the salt of a pebble-bed reactor (Stempien, 2015): for another reactor give its own. Merge it with [`TRITIUM`](@ref) to follow the tritium. TRANSFORM: `Data.Tritium.FLiBe`.
"""
const FLIBE_ACTIVATION = Nuclides(
    Li6 = (sigma = 148.032barn, captures_to = (H3 = 148.026barn,)),
    Li7 = (sigma = 1.0e-3barn, captures_to = (H3 = 1.0e-3barn,)),
    Be9 = (sigma = 3.63e-3barn, captures_to = (He6 = 3.63e-3barn,)),
    He6 = (lambda = log(2) / 0.8, decays_to = (Li6 = 1,)),
)

"""
U-235 and the xenon that comes of it, as [`Nuclides`](@ref) whose fuel is in the list: Te-135, I-135, Xe-135 and U-235 with the cross-sections at 2200 m/s. For a real core take those averaged over its spectrum, usually lower.
TRANSFORM: `Isotopes_TeIXeU`.
"""
const URANIUM_XENON = Nuclides(
    Te135 = (lambda = log(2) / 19, decays_to = (I135 = 1,), w_near = 2.408MeV, w_far = 0.384MeV),
    I135 = (lambda = log(2) / 23760, decays_to = (Xe135 = 1,), w_near = 0.339MeV, w_far = 1.578MeV),
    Xe135 = (lambda = log(2) / 32760, sigma = 2.6e6barn, w_near = 0.32MeV, w_far = 0.248MeV),
    U235 = (sigma = 686.8barn, sigma_fission = 587.3barn, nu = 2.43, w_fission = 200MeV, captures_to = (Te135 = 0.061 * 587.3barn, Xe135 = 0.003 * 587.3barn)),
)
