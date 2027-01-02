# Fuel that flows, against TRANSFORM's tests, whose references were integrated separately with scipy
include("setup.jl")

# Volumes of fuel, each with its own atoms, joined by what flows from one to the next
function volumes_of_fuel(fuel, start, nuclides; flows = (N, i, k) -> 0)
    n, nN = size(start)
    @variables (N(t))[1:n, 1:nN]
    eqs = [
        [D(N[i, k]) ~ (fuel.made[i, k] + flows(N, i, k)) / 1.0e14 for i in 1:n for k in 1:nN]
        [fuel.atoms[i, k] ~ 1.0e14 * N[i, k] for i in 1:n for k in 1:nN]
    ]
    return System(eqs, t, [N], []; name = :m, systems = [fuel], initial_conditions = [N => start / 1.0e14])
end

@testset "isotopes and precursors after a step of the reactivity, as in Dymola" begin # SparseMatrix_AtomBased
    nuclides = merge(Nuclides(TRACE_PRECURSORS), URANIUM_XENON)
    shares, U, Xe, Q = [0.2, 0.5, 0.3], [2.0e24, 4.0e24, 3.0e24], [4.0e18, 3.0e18, 2.0e18], 5.0e7
    fissions = shares * Q / (200 * 1.6022e-13)
    start = hcat((β * 2.43 * fissions / λ for (β, λ) in zip(TRACE_PRECURSORS.betas, TRACE_PRECURSORS.lambdas))..., 0.061 * fissions * 19 / log(2), fill(1.0e20, 3), Xe, U)
    @named fuel = FlowingFuel(; Q_nominal = Q, nuclides, n = 3, shares, rho = 0.005 - 2.0e-5 * (20 + 5t), Lambda = 2.0e-4, neutron_source = 1.0e16)
    sys, sol = simulate(volumes_of_fuel(fuel, start, nuclides), 20.0)
    f = sys.fuel
    results = [f.Q_fission, sum(f.heat[i] for i in 1:3), f.heat[2], f.rho_total, f.atoms[2, 5], f.made[1, 9], f.made[3, 10]]
    for (time, values) in (
            (0.0, [50000000.0, 50037208.0, 25018522.0, 0.00282371882, 8.25312927e16, 1005765380000000.0, -5.47412652e17]),
            (5.0, [272182560.0, 272238784.0, 136119312.0, 0.00232309336, 1.19996009e17, -7023386610000000.0, -2.97992363e18]),
            (20.0, [417400320.0, 417552768.0, 208776304.0, 0.000841000758, 3.15717308e17, -1.13482807e16, -4.56980425e18]),
        )
        @test all(isapprox.(sol(time; idxs = results), values; rtol = 1.0e-5, atol = 1.0e-3)) # one by one: their units differ
    end
end

@testset "captures that release energy, below critical with a neutron source" begin # SparseMatrix_CaptureEnergy
    (; names, data) = URANIUM_XENON
    w_capture = (Xe135 = 60 * 1.6022e-13, U235 = 20 * 1.6022e-13)
    nuclides = merge(Nuclides(TRACE_PRECURSORS), Nuclides(names, [(; entry..., w_capture = get(w_capture, name, 0.0)) for (name, entry) in zip(names, data)]))
    start = [zeros(2, 8) [6.0e20, 1.0e20] [2.0e25, 3.0e25]]
    @named fuel = FlowingFuel(; Q_nominal = 1.0e8, nuclides, n = 2, shares = [0.3, 0.7], Lambda = 1.0e-3, neutron_source = 2.0e17)
    sys, sol = simulate(volumes_of_fuel(fuel, start, nuclides), 30.0)
    f = sys.fuel
    results = [f.Q_fission, f.atoms[1, 6], f.atoms[2, 6], f.atoms[2, 3], f.made[1, 10]]
    for (time, values) in (
            (0.0, [1.0e8, 0, 0, 0, -9.46437756e17]),
            (1.0, [118342840.0, 553846099000000.0, 1333118250000000.0, 1.23490714e16, -1.12004989e18]),
            (30.0, [142247728.0, 1.6492931e16, 3.9694135e16, 5.68490934e16, -1.34664418e18]),
        )
        @test all(isapprox.(sol(time; idxs = results), values; rtol = 1.0e-5, atol = 1.0e-3)) # one by one: their units differ
    end
end

@testset "fuel that flows through volumes whose neutrons are worth different amounts" begin # PointKinetics_NeutronWorth
    shares, taus, tau_loop, Q = [0.2, 0.5, 0.3], [2.0, 3.0, 1.5], 10.0, 1.0e3
    (; lambdas, betas) = TRACE_PRECURSORS
    xenon = Nuclides(Xe135 = (sigma = 2.6e6barn,))
    # Three volumes of the core and one for the rest of the loop. Xenon stays in place
    flowing = ifelse(t < 5, 0.0, 1.0)
    from(N, i, k) = i == 1 ? N[4, k] / tau_loop : N[i - 1, k] / taus[i - 1]
    precursors(nu, w_f) = [β * nu / w_f * Q * s / λ for s in shares, (β, λ) in zip(betas, lambdas)]
    function run(fuel, start, nX; loop = [fuel.atoms[i, k] ~ nothing for i in 1:0, k in 1:0])
        @variables (N(t))[1:4, 1:6] (X(t))[1:3, 1:nX]
        decay(k) = lambdas[k] * N[4, k]
        eqs = [
            [D(N[i, k]) ~ fuel.made[i, k] / 1.0e10 + flowing * (from(N, i, k) - N[i, k] / taus[i]) for i in 1:3 for k in 1:6]
            [D(N[4, k]) ~ flowing * (N[3, k] / taus[3] - N[4, k] / tau_loop) - decay(k) for k in 1:6]
            [fuel.atoms[i, k] ~ 1.0e10 * N[i, k] for i in 1:3 for k in 1:6]
            [D(X[i, k]) ~ (nX == 1 ? 0 : fuel.made[i, 6 + k] / 1.0e20) for i in 1:3 for k in 1:nX]
            [fuel.atoms[i, 6 + k] ~ 1.0e20 * X[i, k] for i in 1:3 for k in 1:nX]
        ]
        m = System(eqs, t, [N, X], []; name = :m, systems = [fuel], initial_conditions = [N => [start[1]; zeros(1, 6)] / 1.0e10, X => start[2] / 1.0e20])
        sys = mtkcompile(m)
        sol = solve(ODEProblem(sys, [], (0.0, 40.0)), FBDF(); reltol = 1.0e-9, abstol = 1.0e-9, tstops = [5.0])
        @test SciMLBase.successful_retcode(sol)
        return sol(TIMES; idxs = sys.fuel.Q_fission).u / Q
    end
    TIMES = [4.0, 6.0, 10.0, 20.0, 40.0]
    w_f = 200.0e6 * 1.6022e-19
    @named fuel = FlowingFuel(; Q_nominal = Q, nuclides = merge(Nuclides(TRACE_PRECURSORS), xenon), n = 3, V = 1, fissile = (; Sigma_f = 1.0), shares, importance = [0.4, 1.6, 0.7], critical = true, Lambda = 2.0e-4)
    @test run(fuel, (precursors(2.4, w_f), reshape(2.4 * [0.02, 0.005, 0.01] / 2.6e-22, 3, 1)), 1) ≈ [1, 0.849775493, 0.434893847, 0.209733337, 0.112602592] rtol = 1.0e-4
    (; names, data) = URANIUM_XENON
    w_capture = (Xe135 = 60 * 1.6022e-13, U235 = 20 * 1.6022e-13)
    list = Nuclides(names, [(; entry..., w_capture = get(w_capture, name, 0.0)) for (name, entry) in zip(names, data)])
    atoms = [0 0 3.0e21 2.0e25; 0 0 2.0e20 3.0e25; 0 0 1.0e21 4.0e25]
    energy = [(200 * 1.6022e-13 * 587.3e-28 * U + 60 * 1.6022e-13 * 2.6e-22 * Xe + 20 * 1.6022e-13 * 686.8e-28 * U) / (2.43 * 587.3e-28 * U) for (Xe, U) in eachrow(atoms[:, 3:4])]
    start = [β / energy[i] * Q * shares[i] / λ for i in 1:3, (β, λ) in zip(betas, lambdas)]
    @named fuel = FlowingFuel(; Q_nominal = Q, nuclides = merge(Nuclides(TRACE_PRECURSORS), list), n = 3, shares, importance = [3, 8, 2], rho = 0.042266, Lambda = 2.0e-4)
    @test run(fuel, (start, atoms), 4) ≈ [1.00063968, 0.828499794, 0.411332011, 0.206631035, 0.11251948] rtol = 1.0e-4
end

@testset "tritium from $what" for (what, Q, shares, V, Sigma_f, Li6, Li7, Be9, more, t_end, expected) in (
        ("beryllium", 1.0e9, [0.25, 0.75], [1.0, 0.5], 2.0, [0, 0], [0, 0], [2.0e27, 1.5e27], 5.0e-4, 2.0e8, [5.57817888e22, 4.17693949e22, 1.49710286e27, 347.591919e22]), # Tritium_FromBeryllium
        ("lithium", 5.0e8, [0.3, 0.7], [0.4, 0.6], 20.0, [1.0e24, 1.0e24], [1.0e26, 1.0e26], [5.0e25, 5.0e25], 0, 2.0e7, [1.60520007e24, 4.21499779e23]), # Tritium_FromLithium
    )
    (; names, data) = FLIBE_ACTIVATION
    # The first test raises the cross-section of Be-9
    activation = Nuclides(names, [name == :Be9 ? (; entry..., sigma = entry.sigma + more * barn, captures_to = (; He6 = entry.sigma + more * barn)) : entry for (name, entry) in zip(names, data)])
    nuclides = merge(activation, TRITIUM)
    start = [Li6 Li7 Be9 [0, 0] [0, 0]]
    @named fuel = FlowingFuel(; Q_nominal = Q, Q_fission = Q, nuclides, n = 2, shares, V, fissile = (; Sigma_f))
    sys, sol = simulate(volumes_of_fuel(fuel, start, nuclides), t_end)
    N(k) = [final(sol, sys.fuel.atoms[i, k]) for i in 1:2]
    if what == "beryllium"
        @test [N(1); N(3)[2]; sum(N(5))] ≈ expected rtol = 1.0e-5
        @test N(1) ≈ expected[1:2] rtol = 1.0e-5
    else
        @test sum(N(1)) ≈ expected[1] rtol = 1.0e-5
        @test sum(N(5)) ≈ expected[2] rtol = 1.0e-5
        others = (1.0e26 * 1.0e-3 + 5.0e25 * 3.63e-3) * barn / (2.4 * Sigma_f) * sum(shares ./ V) # the result there is for Li-6 alone
        @test final(sol, sys.fuel.rho_nuclides) ≈ -0.000469465333 - others rtol = 1.0e-5
    end
end

@testset "uranium that burns up in fuel that stays" begin # SparseMatrix_DecayChain
    Q = ifelse(t < 20000, 1.0, ifelse(t < 80000, 0.5, 0.0)) * 5.0e7
    at_rest(; options...) = PointKinetics(; name = :core, Q_nominal = 5.0e7, Q_fission = Q, nuclides = URANIUM_XENON, options...)
    function run(core)
        sys = mtkcompile(core)
        sol = solve(ODEProblem(sys, [], (0.0, 200000.0)), FBDF(); reltol = 1.0e-9, abstol = 1.0e-9, tstops = [20000.0, 80000.0])
        @test SciMLBase.successful_retcode(sol)
        return sys, sol
    end
    times = [20000.0, 80000.0, 200000.0]
    sys, sol = run(at_rest(atoms = (; Te135 = 0, I135 = 0, Xe135 = 0, U235 = 2.0e25)))
    @test sol(times; idxs = sys.N[4]).u ≈ [1.99635069e25, 1.99087638e25, 1.99087638e25] rtol = 1.0e-6
    # From equilibrium, with the fuel held
    sys, sol = run(at_rest(atoms = (; U235 = 2.0e25), held = (:U235,)))
    @test sol([0.0; times]; idxs = sys.N[3]).u ≈ [2.7244255e20, 2.7244255e20, 3.07812625e20, 3.64480399e20] rtol = 1.0e-5
    @test sol(times; idxs = sys.rho_products).u .- 0.0248171575 ≈ [-0.0248171575, -0.0280390624, -0.033201009] rtol = 1.0e-5
    near_and_far = sum(λ * sys.N[j] * (near + 2far) for (j, (λ, near, far)) in enumerate(((e.lambda, e.w_near, e.w_far) for e in URANIUM_XENON.data)))
    @test sol([0.0; times[2:3]]; idxs = near_and_far).u ≈ [102486.391, 56350.8086, 1952.82312] rtol = 1.0e-5
end

@testset "amounts after long operation" begin # EquilibriumAmounts_Loop: two nuclides that turn into each other
    for (time, expected) in ((0.0, (8.99999983e20, 1.12499996e19)), (1.0, (1.61999996e22, 3.6449999e21)))
        loop = Nuclides(fuel = (; captures_to = (; a = 0.06 * 500barn)), a = (lambda = 1.0e-6, sigma = 5.0e-24, captures_to = (; b = 5.0e-24)), b = (lambda = 4.0e-5, decays_to = (; a = 1)))
        N = equilibrium(loop; flux = 1.0e17 + 1.7e18 * time, atoms = (; fuel = 3.0e24))
        @test N ≈ [3.0e24, expected...] rtol = 1.0e-6
        @test N[3] ≈ expected[2] rtol = 1.0e-6
    end
end

@testset "precursors after long operation" begin
    (; lambdas, betas) = FLIBE_PRECURSORS
    N = equilibrium(merge(Nuclides(FLIBE_PRECURSORS), URANIUM_XENON); flux = 1.0e18, atoms = (; U235 = 2.0e25))
    @test N[1:6] ≈ betas ./ lambdas * 2.43 * 587.3e-28 * 2.0e25 * 1.0e18
    @test equilibrium(Nuclides(FLIBE_PRECURSORS); fissions = 1.0e15, flux = 1.0, nu = 2.5) ≈ betas ./ lambdas * 2.5e15
end

@testset "data" begin # DataRecords_Sources
    half_life(nuclides, name) = log(2) / nuclides.data[findfirst(==(name), nuclides.names)].lambda
    @test half_life(fission_products_91(), :Sb125) ≈ 87098976.0 rtol = 1.0e-6
    @test half_life(TRITIUM, :H3) ≈ 388789632.0 rtol = 1.0e-6
    @test half_life(FLIBE_ACTIVATION, :He6) ≈ 0.8
    # Decay heat after long operation over the power of 200 MeV per fission
    heat(nuclides) = (N = equilibrium(nuclides; fissions = 1.0, flux = 0.0); sum((e.w_near + e.w_far) * e.lambda * N[j] for (j, e) in enumerate(nuclides.data)) / (200 * 1.6022e-13))
    @test heat(fission_products_lumped()) ≈ sum(ans_decay_heat().fractions) * 189 / 200 rtol = 0.03
    @test heat(fission_products_lumped(U235 = 0)) ≈ sum(ans_decay_heat(fissions = [0, 0, 1, 0]).fractions) * 198.5 / 200 rtol = 0.05
    @test heat(iodine_and_xenon()) * 200000 ≈ 188.049744 + 135.555984 rtol = 1.0e-4
    @test_throws ArgumentError merge(TRITIUM, TRITIUM)
    @test_throws ArgumentError Nuclides(x = (half_life = 1,))
end

@testset "a loop of fuel salt" begin
    # A core, a cooler, a tank that sets the pressure, and a pump
    n, n_loop = 4, 6
    function salt_loop(nuclides; C = (0, 0, 0), T = (900.0, 900.0, 900.0), level = 0.5, m_flow = 50.0, kinetics...)
        salt = WithTraces(FLiBe(), nuclides)
        start(k; p = 2.0e5 + 0.5 * 9.80665 * density(FLiBe(), 2.0e5, enthalpy(FLiBe(), 2.0e5, 900.0))) = FixedStart(; p, T = T[k], C = C[k]) # as at the bottom of the tank; 0.1 bar less, and the salt rushes in within nanoseconds
        outside = (; trace_gen = decaying(nuclides), Q_gen = decay_heating(nuclides))
        @named core = FuelSaltChannel(;
            salt = (; medium = salt, geometry = StraightPipe(diameter = 0.05, length = 2.0), start = start(1)), nuclides, n, n_parallel = 10, shares = [1, 2, 2, 1],
            kinetics = (; Q_nominal = 1.0e6, fissile = (; Sigma_f = 2.0), Lambda = 1.0e-4, kinetics...)
        )
        @named cooler = GenericPipe(; medium = salt, geometry = StraightPipe(diameter = 0.1, length = 6.0), start = start(2), n = n_loop, pressure_at_a = false, pressure_at_b = false, heat_transfer = ConstantCoefficient(1.0e4), outside...)
        @named bowl = Tank(; medium = salt, shape = UprightCylinder(diameter = 0.5, height = 1.0), level_start = level, start = start(3; p = 2.0e5), outside...)
        @named pump = Pump(; medium = salt, head = QuadraticHead(V_flow = 0.03, head = 20.0), efficiency = 0.8, speed = Input())
        @named cold = FixedTemperature(; T = 900.0, n = n_loop)
        eqs = [connect(core.port_b, cooler.port_a), connect(cooler.port_b, bowl.port_a), connect(bowl.port_b, pump.port_a), connect(pump.port_b, core.port_a), connect(cold.port, cooler.heat_port), pump.m_flow ~ m_flow * (1 - exp(-100t))]
        return mtkcompile(System(eqs, t, [], []; name = :m, systems = [core, cooler, bowl, pump, cold]))
    end
    function run(sys, t_end)
        sol = solve(ODEProblem(sys, [], (0.0, t_end)), FBDF(); reltol = 1.0e-7, abstol = 1.0e-7)
        @test SciMLBase.successful_retcode(sol)
        return sol
    end
    masses(sys, sol) = [
        [final(sol, 10 * sys.core.salt.rho[i]) * π * 0.05^2 / 4 * 2 / n for i in 1:n]; [final(sol, sys.cooler.rho[i]) * π * 0.1^2 / 4 * 6 / n_loop for i in 1:n_loop]; final(sol, sys.bowl.rho * sys.bowl.V)
    ]
    everywhere(sys, k) = [[sys.core.salt.C[i, k] for i in 1:n]; [sys.cooler.C[i, k] for i in 1:n_loop]; sys.bowl.C[k]]

    # Given power: precursors settle, and the iodine grows as in one closed volume
    nuclides = merge(Nuclides(FLIBE_PRECURSORS), iodine_and_xenon())
    sys = salt_loop(nuclides; Q_fission = 1.0e6)
    sol = run(sys, 3000.0)
    fissions = 1.0e6 / (200 * 1.6022e-13)
    M = masses(sys, sol)
    amount(k) = sum(M .* final.(Ref(sol), everywhere(sys, k)))
    Te, I = log(2) / 19, log(2) / 23760
    @test amount(7) ≈ 0.061 * fissions / Te rtol = 1.0e-6
    @test amount(8) ≈ 0.061 * fissions * ((1 - exp(-I * 3000)) / I - (exp(-I * 3000) - exp(-Te * 3000)) / (Te - I)) rtol = 1.0e-6
    # By hand: what each volume gets from the one before it, and its decays
    shares = [1, 2, 2, 1] / 6
    (; lambdas, betas) = FLIBE_PRECURSORS
    settled = [
        let A = zeros(length(M), length(M)), b = zeros(length(M))
            for i in eachindex(M)
                A[i, i] = λ + 50 / M[i]
                A[i, mod1(i - 1, length(M))] = -50 / M[mod1(i - 1, length(M))]
                i <= n && (b[i] = β * 2.4 * fissions * shares[i])
            end
            A \ b
        end for (λ, β) in zip(lambdas, betas)
    ]
    for (k, N) in enumerate(settled)
        @test M .* final.(Ref(sol), everywhere(sys, k)) ≈ N rtol = 1.0e-6
    end
    # All heat leaves through the cooler: fissions, decays and the work of the pump
    decays = sum((e.w_near + e.w_far) * e.lambda * amount(k) for (k, e) in enumerate(nuclides.data))
    @test -sum(final(sol, sys.cooler.heat_port.Q_flow[i]) for i in 1:n_loop) ≈ 1.0e6 + decays + final(sol, sys.pump.W) rtol = 1.0e-4

    # The neutrons that come too late because the salt has left: that much reactivity holds the power
    lost = sum(betas) - sum(λ * sum(N[1:n]) for (λ, N) in zip(lambdas, settled)) / (2.4 * fissions)
    @test 0.1 * sum(betas) < lost < 0.9 * sum(betas)
    C = reduce(hcat, [N ./ M for N in settled])
    T = ([final(sol, sys.core.salt.T[i]) for i in 1:n], [final(sol, sys.cooler.T[i]) for i in 1:n_loop], final(sol, sys.bowl.T))
    sys = salt_loop(Nuclides(FLIBE_PRECURSORS); C = (C[1:n, :], C[(n + 1):(n + n_loop), :], C[end, :]), T, level = final(sol, sys.bowl.level), critical = true)
    sol = run(sys, 100.0)
    @test final(sol, sys.core.kinetics.rho_critical) ≈ lost rtol = 1.0e-3
    @test final(sol, sys.core.kinetics.Q_fission) ≈ 1.0e6 rtol = 5.0e-3
end

@testset "a channel of salt with unequal volumes" begin # by hand
    nuclides = Nuclides(a = (lambda = 0.1, decays_to = (b = 0.2,), w_near = 2.0e-13, w_far = 1.0e-13), b = (; lambda = 0.05))
    salt, T = WithTraces(FLiBe(), nuclides), [800.0, 1000.0]
    channel = FuelSaltChannel(;
        name = :channel, nuclides, n = 2, n_parallel = 2, alpha_salt = -2.0e-5, T_ref = 900.0, gamma_share = 0.25, kinetics = (; Q_nominal = 1.0e5, Q_fission = 1.0e5, fissile = (; Sigma_f = 2.0)),
        salt = (; medium = salt, geometry = FlowChannel(area = 0.01, perimeter = 0.4, length = [1.0, 3.0]), start = FixedStart(; p = 1.0e5, T, C = [1.0e15, 0.0]))
    )
    @named inlet = MassFlowSource(; medium = salt, m_flow = 1.0, T = 800.0)
    @named outlet = PressureBoundary(; medium = salt, p = 1.0e5, T = 800.0)
    sys, sol = simulate(System([connect(inlet.port, channel.port_a), connect(channel.port_b, outlet.port)], t, [], []; systems = [inlet, channel, outlet], name = :m), 1.0)
    mass = [density(FLiBe(), 1.0e5, enthalpy(FLiBe(), 1.0e5, T)) for T in T] .* [0.01, 0.03]
    @test sol(0.0; idxs = sys.channel.kinetics.rho_feedback) ≈ -2.0e-5 * (sum(mass .* T) / sum(mass) - 900) rtol = 1.0e-6
    for i in 1:2
        @test sol(0.0; idxs = sys.channel.salt.Q_gen[i]) ≈ 2.5e4 + 0.1 * 1.0e15 * mass[i] * (2.0e-13 + 0.25 * 1.0e-13) rtol = 1.0e-6
        @test sol(0.0; idxs = [sys.channel.salt.trace_gen[i, k] for k in 1:2]) ≈ 1.0e14 * mass[i] * [-1, 0.2] rtol = 1.0e-6
    end
end

@testset "dose, as in Dymola" begin # Dose_ParticleBeam and Dose_TissueAndGamma
    eV = 1.602176634e-19
    dose(rate, t_end) = (@variables D(t) = 0.0; sys = mtkcompile(System([ModelingToolkit.D_nounits(D) ~ rate], t; name = :m)); final(solve(ODEProblem(sys, [], (0.0, t_end)), FBDF(); reltol = 1.0e-9, abstol = 1.0e-12), sys.D))
    @test dose(beam_dose_rate(2.0e12 * exp(-t / 30), 7.4e-10, 1040), 60.0) ≈ 41.9145317 - 5 rtol = 1.0e-6
    @test dose(tissue_dose_rate(4.0e8 * exp(-t / 2000), 49.4e3 * eV), 3600.0) ≈ 5.28516197e-3 rtol = 1.0e-6
    @test dose(gamma_dose_rate(3.7e11, 661.7e3 * 0.851 * eV, 1.5 + 0.002 * t; mu_rho = 0.00326), 3600.0) ≈ 2.3889039e-3 rtol = 1.0e-5
end
