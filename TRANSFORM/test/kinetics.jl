# The power of a reactor: kinetics, decay heat and xenon
include("setup.jl")

# Steps of the reactivity, against TRANSFORMTest.Nuclear.ReactorKinetics.PointKinetics_Inhour in Dymola, which agrees with the roots of the inhour equation
@testset "a step of the reactivity: $rho" for (rho, expected) in ((0.0025, [1.97839642, 3.29295278, 5.64159298]), (-0.005, [0.494811207, 0.369835556, 0.289384604]))
    @named core = PointKinetics(; Q_nominal = 3.0e9, rho)
    sys, sol = simulate(core, 10.0; tol = 1.0e-9)
    @test sol([1.0, 5.0, 10.0]; idxs = sys.Q_total).u / 3.0e9 ≈ expected rtol = 1.0e-5
end

@testset "critical at the start, with a neutron source, and a feedback" begin
    @named core = PointKinetics(; Q_nominal = 1.0e6, rho = 0.003 + 0.001 * (t > 1), feedback = true, critical = true, Q_external = 100.0, decay_heat = TRACE_DECAY_HEAT)
    @named model = System([core.rho_feedback ~ -0.002 * core.Q_total / 1.0e6], t, [], []; systems = [core])
    sys = mtkcompile(model)
    sol = solve(ODEProblem(sys, [], (0.0, 3000.0)), FBDF(); reltol = 1.0e-9, abstol = 1.0e-9, tstops = [1.0])
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.99; idxs = sys.core.Q_total) ≈ 1.0e6 rtol = 1.0e-7
    @test sol(0.0; idxs = sys.core.rho_critical) ≈ -0.001 - 100 / (1.0e6 / (1 + sum(TRACE_DECAY_HEAT.fractions))) rtol = 1.0e-6
    @test final(sol, sys.core.rho_total) ≈ 0 atol = 1.0e-4 # the power has risen until the feedback makes up for the step
    @test 1.3e6 < final(sol, sys.core.Q_total) < 1.5e6
end

@testset "two days below critical, as in Dymola" begin # PointKinetics_LongShutdown
    @named core = PointKinetics(; Q_nominal = 1.0e8, rho = ifelse(t < 100, 0.0, ifelse(t < 172900, -0.05, 0.001)), Q_external = 1.0e-3)
    sys = mtkcompile(core)
    sol = solve(ODEProblem(sys, [], (0.0, 174000.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-18, tstops = [100.0, 172900.0])
    @test log10.(sol([1000.0, 172800.0, 173000.0, 174000.0]; idxs = sys.Q_fission).u / 1.0e8) ≈ [-7.225245, -9.69896984, -7.05177736, 1.21844554] atol = 1.0e-4
end

@testset "the decay heat of the standard, as in Dymola" begin # DecayHeat_Standard
    after_one_fission(heat, time) = sum(@. heat.fractions * heat.lambdas * exp(-heat.lambdas * time))
    for (k, (at_1, at_1e5)) in enumerate(((0.712260664, 0.257935494), (1.31522286, 0.245763943), (0.528645456, 0.249622658), (0.850156069, 0.232211873)))
        heat = ans_decay_heat(; fissions = 1:4 .== k)
        # Energy of a fission without its decay heat, in MeV
        w_f = [202.2, 205.5, 211.2, 213.7][k] / (1 + sum(heat.fractions))
        @test [after_one_fission(heat, 1.0), 1.0e5 * after_one_fission(heat, 1.0e5)] * w_f ≈ [at_1, at_1e5] rtol = 1.0e-6
    end
    mixed = ans_decay_heat(; fissions = [0.2, 0.3, 0.4, 0.1], captures = 0.7)
    after_operation(time) = sum(@. mixed.fractions * (1 - exp(-mixed.lambdas * 3.0e7)) * exp(-mixed.lambdas * time))
    @test after_operation.([1.0, 1.0e2, 1.0e5]) ≈ [0.0642444864, 0.0329584926, 0.0051552658] rtol = 1.0e-6
end

@testset "a history of the power" begin # PowerHistory_DecayHeat: a year at 1 MW, a shutdown, and an hour more; values from scipy
    history = [0 1.0e6; 3.15e7 1069231.63332; 3.15e7 + 100 60311.2290018; 3.15e7 + 3800 22966.5225236]
    @named core = PointKinetics(; Q_nominal = 1.0e6, history, decay_heat = TRACE_DECAY_HEAT, rho = -0.02)
    sys, sol = simulate(core, 1000.0)
    @test sol(0.0; idxs = [sys.Q_decay, sys.Q_total]) ≈ [12966.5225236, 22966.5225236] rtol = 1.0e-9
    (; betas, lambdas) = TRACE_PRECURSORS
    @test sol[sys.c][1] .* betas ./ lambdas * 1.0e6 / 1.0e-5 ≈ [43672.15154, 594401.624343, 8496121.85002, 10633602.0875, 43904204.6834, 19862563.6522] rtol = 1.0e-9
    # The watts of the history stay when the nominal power is changed
    changed = ODEProblem(sys, [sys.Q_nominal => 2.0e6], (0.0, 1.0))
    @test solve(changed, FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)(0.0; idxs = [sys.Q_decay, sys.Q_total]) ≈ [12966.5225236, 22966.5225236] rtol = 1.0e-9
    @test final(sol, sys.Q_decay) ≈ 11436.816 rtol = 1.0e-5 # integrated separately
end

@testset "xenon after a change of the power and a shutdown, as in Dymola" begin # Xenon_PowerChange
    Q = ifelse(t < 4000, 1.0, ifelse(t < 260000, 0.5, 0.0)) * 8.0e8
    @named core = PointKinetics(; Q_nominal = 8.0e8, Q_fission = Q, nuclides = iodine_and_xenon(), fissile = (V = 3.12, Sigma_f = 10.0))
    sys = mtkcompile(core)
    sol = solve(ODEProblem(sys, [], (0.0, 460000.0)), FBDF(); reltol = 1.0e-9, abstol = 1.0e-9, tstops = [4000.0, 260000.0])
    times = [0.0, 20000.0, 260000.0, 300000.0, 460000.0]
    @test sol(times; idxs = sys.N[2]).u ≈ [5.22028311e22, 4.2480807e22, 2.61163315e22, 8.13719838e21, 7.64428598e19] rtol = 1.0e-5
    @test sol(times; idxs = sys.N[3]).u ≈ [6.97104699e21, 1.0367292e22, 6.3864533e21, 1.39336835e22, 1.19673083e21] rtol = 1.0e-5
    @test sol(times; idxs = sys.rho_products).u .- 0.0242050234 ≈ [-0.0242050234, -0.0359975398, -0.0221751835, -0.048380848, -0.00415531546] rtol = 1.0e-5
end

@testset "a fission product that stays for ever starts with none, as in TRANSFORM" begin # FissionProducts_DefaultStart
    @named core = PointKinetics(; Q_nominal = 4.0e8, nuclides = Nuclides(x = (yield = 0.05,)), fissile = (V = 1.0, Sigma_f = 1.0))
    sys, sol = simulate(core, 1000.0)
    @test sol[sys.N[1]][[1, end]] ≈ [0, 6.2414e20] rtol = 1.0e-4
end

@testset "nuclides at the start" begin
    fissile = (V = 1.0, Sigma_f = 1.0)
    at_start(; options...) = simulate(PointKinetics(; name = :core, Q_nominal = 1.0e6, nuclides = iodine_and_xenon(), fissile, options...), 1.0)
    none = (Te135 = 0.0, I135 = 0.0, Xe135 = 0.0)
    # A core that was switched on just now has none, and makes no decay heat
    sys, sol = at_start(history = [0.0 0.0; 10.0 0.0; 10.0 1.0e6])
    @test sol(0.0; idxs = sys.N) ≈ [0, 0, 0] atol = 1.0
    @test sol(0.0; idxs = sys.Q_total) ≈ 1.0e6
    # Full power, a ramp down, a shutdown and some hours: as the same run with the power given from its begin
    fission(s) = s <= 2.0e5 ? 1.0e6 : s <= 2.2e5 ? 1.0e6 - 25 * (s - 2.0e5) : 0.0
    @named long = PointKinetics(; Q_nominal = 1.0e6, nuclides = iodine_and_xenon(), fissile, atoms = none, Q_fission = ifelse(t <= 2.0e5, 1.0e6, ifelse(t <= 2.2e5, 1.0e6 - 25 * (t - 2.0e5), 0.0)))
    sys = mtkcompile(long)
    sol = solve(ODEProblem(sys, [], (0.0, 2.4e5)), FBDF(); reltol = 1.0e-10, abstol = 1.0e-10, tstops = [2.0e5, 2.2e5])
    times = [0.0, 2.0e5, 2.2e5, 2.2e5, 2.4e5]
    history = [times sol(times; idxs = sys.Q_decay).u .+ [1.0e6, 1.0e6, 5.0e5, 0, 0]]
    N = sol(2.4e5; idxs = sys.N)
    sys, sol = at_start(; history, rho = -0.1)
    @test sol(0.0; idxs = sys.N)[2:3] ≈ N[2:3] rtol = 1.0e-5
    @test sol(0.0; idxs = sys.Q_fission) ≈ 0 atol = 1.0
    # A ramp of an hour and one of a day with the fuel in the list: Te-135 against its exact solution, xenon against the run
    for L in (3600.0, 86400.0)
        empty, lambda = (; none..., U235 = 2.0e25), log(2) / 19
        @named ramp = PointKinetics(; Q_nominal = 5.0e7, nuclides = URANIUM_XENON, atoms = empty, held = (:U235,), Q_fission = 5.0e7 * (1 - t / L))
        sys = mtkcompile(ramp)
        sol = solve(ODEProblem(sys, [], (0.0, L)), FBDF(); reltol = 1.0e-11, abstol = 1.0e-11)
        N = sol(L; idxs = sys.N)
        sys, sol = simulate(PointKinetics(; name = :core, Q_nominal = 5.0e7, nuclides = URANIUM_XENON, atoms = (; U235 = 2.0e25), held = (:U235,), rho = -0.1, history = [0 5.0e7; L final(sol, sys.Q_decay)]), 1.0)
        @test sol(0.0; idxs = sys.N[1]) ≈ 0.061 * 5.0e7 / (200 * 1.6022e-13 * L * lambda^2) * (1 - (1 + lambda * L) * exp(-lambda * L)) rtol = 1.0e-4
        @test sol(0.0; idxs = sys.N)[2:3] ≈ N[2:3] rtol = 1.0e-4
        @test sol(0.0; idxs = sys.Q_fission) ≈ 0 atol = 1.0
    end
    # The same where the heat comes from groups of its own. All of it is then in the power of the history
    f = TRACE_DECAY_HEAT.fractions
    sys, sol = at_start(; history = [0 1.0e6; 1.0e12 1.0e6], decay_heat = TRACE_DECAY_HEAT, Q_fission = 1.0e6)
    @test sol(0.0; idxs = sys.N) ≈ equilibrium(iodine_and_xenon(); fissions = 1.0e6 / (1 + sum(f)) / (200 * 1.6022e-13), flux = 1.0e6 / (1 + sum(f)) / (200 * 1.6022e-13)) rtol = 1.0e-6
    # Fission and decay heat together are what was asked for: cold, and where most is decay heat
    sys, sol = at_start(Q_start = 0.0, Q_external = 1.0)
    @test sol(0.0; idxs = [sys.Q_total, sys.N[3]]) ≈ [0, 0] atol = 1.0e-9
    sys, sol = at_start(Q_start = 1000.0, atoms = (Te135 = 0.0, I135 = 0.0, Xe135 = 4.93374812345902e20))
    @test sol(0.0; idxs = [sys.Q_fission, sys.Q_total]) ≈ [50, 1000] rtol = 1.0e-6
    # Captures give energy too, and the start is steady all the same
    (; names, data) = URANIUM_XENON
    nuclides = Nuclides(names, [name == :Xe135 ? (; entry..., w_capture = 6 * 1.6022e-13) : entry for (name, entry) in zip(names, data)])
    sys, sol = simulate(PointKinetics(; name = :core, Q_nominal = 5.0e7, Q_fission = 5.0e7, nuclides, atoms = (; U235 = 2.0e25), held = (:U235,)), 1000.0)
    @test sol(0.0; idxs = sys.N[1]) ≈ 2.604332e18 rtol = 1.0e-6
    @test sol(1000.0; idxs = sys.N) ≈ sol(0.0; idxs = sys.N) rtol = 1.0e-9
end
