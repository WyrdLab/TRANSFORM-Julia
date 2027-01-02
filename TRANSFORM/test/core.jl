# Fuel rods, coolant and kinetics together
include("setup.jl")

# A core between a given flow and a given pressure
function between(core, medium; m_flow, T, p)
    @named inlet = MassFlowSource(; medium, m_flow, T)
    @named outlet = PressureBoundary(; medium, p, T)
    return System([connect(inlet.port, core.port_a), connect(core.port_b, outlet.port)], t, [], []; name = :m, systems = [core, inlet, outlet])
end

# The core of TRANSFORM's example Regions_2_Test and Regions_3_Test, in TRANSFORMTest.Nuclear.CoreSubchannels.Regions_NominalPower: 1 GW in 23,496 rods, a rod worth 0.001 out from 100 to 250 s
fuel_clad = [Layer(UO2(), 0.00409575, 3), Layer(ZrNb(), 0.00065425, 2)]
fuel_gap_clad = [Layer(UO2(), 0.00409575, 3), Layer(HeliumGap(), 8.255e-5), Layer(ZrNb(), 0.0005717, 2)]
function pwr(; layers = fuel_gap_clad, n = 4, rho = 0.001 * (t >= 100) * (t < 250), options...)
    coolant = (; medium = Water(), geometry = Shell(area = 2.726627 / 23496, hydraulic_diameter = 4 * 2.726627 / 767.6466, length = 4.27), start = SteadyStart(p = 156.5e5, T = 545.0))
    fuel = (; layers, start = SteadyStart(T = 650.0))
    return CoreChannel(; name = :core, coolant, fuel, kinetics = (; Q_nominal = 1.0e9, rho), n, n_parallel = 23496, alpha_fuel = -2.5e-5, alpha_coolant = -20.0e-5, options...)
end
function run_pwr(core, t_end = 1000.0; m_flow = 4712.0, changes = [])
    sys = mtkcompile(between(core, Water(); m_flow, T = 520.0, p = 156.491e5))
    sol = solve(ODEProblem(sys, changes, (0.0, t_end)), FBDF(); initializealg = newton_start(), reltol = 1.0e-7, abstol = 1.0e-7, tstops = [100.0, 250.0], dtmax = 20.0) # at rest the solver would step over the whole push
    @test SciMLBase.successful_retcode(sol)
    return sys.core, sol
end

@testset "a control rod moves, as in Dymola: $(length(layers)) layers" for (layers, expected) in (
        (fuel_clad, [1000.0, 1159.54944, 1127.02637, 1103.22485, 1117.7655, 974.398987, 1005.48712, 1000.0]),
        (fuel_gap_clad, [1000.0, 1170.03918, 1133.88269, 1079.37231, 1086.12183, 940.02063, 1002.55627, 1000.0]),
    )
    core, sol = run_pwr(pwr(; layers))
    found = sol([99.0, 101.0, 102.0, 110.0, 250.0, 251.0, 300.0, 1000.0]; idxs = core.kinetics.Q_total).u / 1.0e6
    @test all(isapprox.(found, expected; rtol = 7.0e-3)) # Dymola has the nodes of the fuel elsewhere: with them there all agree within 0.01 %, see docs/transform-findings.md
    @test sol(99.0; idxs = core.coolant.T[4]) ≈ 563.034 atol = 0.001
end

@testset "the heat goes to the water, in $n volumes and $(m_flow > 0 ? "forward" : "backward")" for (n, m_flow) in ((1, 4712.0), (7, 4712.0), (7, -4712.0))
    shares = n == 1 ? 1 : sin.(π * ((1:n) .- 0.5) / n)
    core, sol = run_pwr(pwr(; n, shares, rho = 0), 10.0; m_flow)
    each = shares / sum(shares) * 1.0e9 / abs(m_flow)
    expected = enthalpy(Water(), 156.5e5, 520.0) .+ (m_flow > 0 ? cumsum([each;]) : reverse(cumsum(reverse(each))))
    @test [final(sol, core.coolant.h[k]) for k in 1:n] ≈ expected rtol = 1.0e-4
    rho, T = [final(sol, core.coolant.rho[k]) for k in 1:n], [final(sol, core.coolant.T[k]) for k in 1:n]
    @test final(sol, core.T_coolant) ≈ sum(rho .* T) / sum(rho)
end

@testset "feedback without critical: the power settles where it makes up for the reactivity" begin
    coolant = (; medium = LinearLiquid(), geometry = RodLattice(pitch = 0.0126, length = 2.0), start = FixedStart(p = 1.0e6, T = 300.0))
    fuel = (; layers = [Layer(UO2(), 0.004, 3), Layer(ZrNb(), 0.0006)], start = FixedStart(T = 300.0))
    rods(n_rods, n_parallel) = CoreChannel(;
        name = :core, coolant, fuel, kinetics = (; Q_nominal = 1.0e6, rho = 0.003, critical = false, Q_start = 1.0e3), n = 3, n_rods, n_parallel,
        alpha_coolant = -2.0e-4, T_fuel_ref = 0, T_coolant_ref = 300.0
    )
    s, r = simulate(between(rods(1, 1000), LinearLiquid(); m_flow = 20.0, T = 300.0, p = 1.0e6), 2000.0)
    @test final(r, s.core.T_coolant) ≈ 315 atol = 0.01 # 0.003 / 2e-4
    @test final(r, s.core.kinetics.rho_total) ≈ 0 atol = 1.0e-6
    # The same rods in channels of 4
    s4, r4 = simulate(between(rods(4, 250), LinearLiquid(); m_flow = 20.0, T = 300.0, p = 1.0e6), 2000.0)
    @test r4(20.0; idxs = s4.core.kinetics.Q_total) ≈ r(20.0; idxs = s.core.kinetics.Q_total) rtol = 1.0e-5
    # Rods that lose no heat
    bare = (; coolant..., heat_transfer = ConstantCoefficient(0.0), wall_found = false)
    cut_off = CoreChannel(; name = :core, coolant = bare, fuel = (; fuel..., start = FixedStart(T = 400.0)), kinetics = (; Q_nominal = 1.0e6, Q_fission = nothing), n = 1)
    s0, r0 = simulate(between(cut_off, LinearLiquid(); m_flow = 0.0, T = 300.0, p = 1.0e6), 0.01)
    @test final(r0, s0.core.fuel.outer.Q_flow[1]) == 0 && final(r0, s0.core.kinetics.Q_total) ≈ 1.0e6
    @test_throws ArgumentError pwr(; kinetics = (; Q_nominal = 1.0e9, critical = false))
end

@testset "the flow is lost and the core shut down: it boils, and the decay heat leaves as steam" begin
    gone = max(0.01, min(1.0, 1 - (t - 10) / 10))
    coolant = (; medium = Water(), geometry = RodLattice(pitch = 0.0126, length = 3.66), heat_transfer = BoilingTube(), start = FixedStart(p = 155.0e5, T = 565.0))
    fuel = (; layers = fuel_gap_clad, start = FixedStart(T = 700.0))
    core = CoreChannel(; name = :core, coolant, fuel, kinetics = (; Q_nominal = 3.0e9, rho = -0.05 * (t >= 12), decay_heat = TRACE_DECAY_HEAT), n = 3, n_parallel = 50000, alpha_fuel = -2.5e-5)
    sys = mtkcompile(between(core, Water(); m_flow = 17000.0 * gone, T = 565.0, p = 155.0e5))
    sol = solve(ODEProblem(sys, [], (0.0, 2000.0)), FBDF(); initializealg = newton_start(), reltol = 1.0e-7, abstol = 1.0e-7, tstops = [10.0, 12.0, 20.0])
    @test SciMLBase.successful_retcode(sol)
    @test 1.64e6 < maximum(sol[sys.core.coolant.h[3]]) < 2.6e6 # boiling
    after = final(sol, sys.core.kinetics.Q_decay)
    @test after ≈ 3.0e9 / (1 + sum(TRACE_DECAY_HEAT.fractions)) * sum(@. TRACE_DECAY_HEAT.fractions * exp(-TRACE_DECAY_HEAT.lambdas * 1988)) rtol = 0.02 # and a little from the last neutrons
    heat = -sum(final(sol, sys.core.fuel.outer.Q_flow[k]) for k in 1:3)
    @test heat ≈ final(sol, sys.core.kinetics.Q_total) rtol = 0.01
    @test final(sol, sys.core.coolant.h[3]) ≈ enthalpy(Water(), 155.0e5, 565.0) + heat / 170 rtol = 2.0e-3
end

@testset "absorbers in the coolant" begin # CoolantAbsorber_Channels: 100 channels of 2 m with four pins and 0.1 m³ of water, 1 MW. The first comes with the water, the second from 20 s on
    cold = LinearLiquid(rho_ref = 995.586, cp = 4184.0, mu = 1.0e-3, lambda = 0.598)
    absorbers = Nuclides(B1 = (sigma = 3840barn,), B2 = (sigma = 760barn,))
    medium = WithTraces(cold, absorbers; size = 1.0e22)
    V = 400 * π * 0.0045^2 * 2
    core = CoreChannel(;
        name = :core, n = 2, n_rods = 4, n_parallel = 100, absorbers,
        coolant = (; medium, geometry = Shell(area = 5.0e-4, hydraulic_diameter = 4 * 5.0e-4 / 0.12, length = 2.0), start = FixedStart(p = 2.0e5, T = 300.0)),
        fuel = (; layers = [Layer(ConstantSolid(rho = 7990.0, cp = 500.0, lambda = 10.0), 0.0045, 2)], start = FixedStart(T = 300.0)), kinetics = (; Q_nominal = 1.0e6, Q_fission = ifelse(t < 70, 1.0e6, 0.0), fissile = (; V, Sigma_f = 40.0))
    )
    @named inlet = MassFlowSource(; medium, m_flow = 50, T = 300.0, C = [2.0e21, ifelse(t < 20, 0.0, 4.0e21)])
    @named outlet = PressureBoundary(; medium, p = 1.9e5, T = 300.0)
    sys = mtkcompile(System([connect(inlet.port, core.port_a), connect(core.port_b, outlet.port)], t, [], []; name = :m, systems = [core, inlet, outlet]))
    sol = solve(ODEProblem(sys, [], (0.0, 80.0)), FBDF(); reltol = 1.0e-7, abstol = 1.0e-7, tstops = [20.0, 70.0])
    mass = sum(sol(60.0; idxs = [sys.core.coolant.rho[i] for i in 1:2])) * 0.05
    @test sol(19.0; idxs = sys.core.rho_absorbers) ≈ -0.0156496223 rtol = 1.0e-4
    @test sol(19.0; idxs = sys.core.rho_absorbers) ≈ -3840barn * 2.0e21 * mass / (2.4 * 40 * V) rtol = 1.0e-4
    @test sol(60.0; idxs = sys.core.rho_absorbers) ≈ -0.0156496223 - 0.00619464228 rtol = 1.0e-4
    @test sol(60.0; idxs = sys.core.kinetics.rho_total) ≈ sol(60.0; idxs = sys.core.rho_absorbers)
    # Without power they catch nothing, but take as much of the reactivity
    @test final(sol, sys.core.rho_absorbers) ≈ -0.0156496223 - 0.00619464228 rtol = 1.0e-3
    @test final(sol, sum(sys.core.coolant.trace_gen[i, 2] for i in 1:2)) == 0
    @test 100 * sol(60.0; idxs = sum(sys.core.coolant.trace_gen[i, 2] for i in 1:2)) ≈ -463960252000000.0 rtol = 1.0e-4
end
