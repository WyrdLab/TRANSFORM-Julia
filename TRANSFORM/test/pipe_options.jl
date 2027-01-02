# What a pipe can do besides flow, friction and heat: against results of Dymola and hand calculations
include("setup.jl")
water = Water()
liquid = LinearLiquid(rho_ref = 1000.0, cp = 4000.0, kappa_T = 1.0e-12)
# A pipe between a given flow and a given pressure
function in_a_row(part, medium, t_end; m_flow, T = 300.0, h = nothing, T_back = 300.0, C = 0, C_back = 0, p = 2.0e5, more = [], parts = [], start = [], options...)
    at = h === nothing ? (; T) : (; h)
    @named source = MassFlowSource(; medium, m_flow, at..., C)
    @named sink = PressureBoundary(; medium, p, T = T_back, C = C_back)
    return simulate(System([connect(source.port, part.port_a), connect(part.port_b, sink.port), more...], t, [], []; systems = [source, sink, part, parts...], initial_conditions = start, name = :m), t_end; options...)
end

@testset "steam faster than the water" begin
    # TRANSFORMTest.Fluid.ClosureRelations.VoidFraction_SlipRatio and VoidFraction_SubcooledBoiling, in Dymola
    @test void_fraction(0.17, 739.7, 36.5; slip = 2.5) ≈ 0.624106348 rtol = 1.0e-7
    @test void_fraction(0.32, 739.7, 36.5) ≈ 0.905094743 rtol = 1.0e-7
    slow(x) = subcooled_boiling_quality(x, 5.0e5, 200, 0.01, 0.57, 5400, 1.505e6)
    fast(x) = subcooled_boiling_quality(x, 1.2e6, -1500, 0.012, 0.57, 5400, 1.505e6)
    @test [slow(0.19), fast(0.19), slow(-0.005), fast(-0.005)] ≈ [0.191324845, 0.192377418, 0.0217840094, 0.026136823] rtol = 1.0e-5
    @test subcooled_boiling_quality(0.19, -1.2e6, 1500, 0.012, 0.57, 5400, 1.505e6) ≈ 0.19
    @test drift_flux_void_fraction(fast(0.19), -1500, 739.7, 36.5, 0.0176) ≈ 0.67925477 rtol = 1.0e-5
    @test drift_flux_void_fraction(0.05, 1200, 739.7, 36.5, 0.0176) ≈ 0.410064816 rtol = 1.0e-5
    @test drift_flux_void_fraction(0.05, 0, 739.7, 36.5, 0.0176) == 0

    # SlipRatio_HeldMass: a boiling pipe of 4 volumes with a slip ratio of 2, whose heat doubles in 10 s. TRANSFORM keeps the enthalpy of what moves as the state, this model that of what is held
    h_start = [1.27e6 + 0.08e6 * (i - 1) / 3 for i in 1:4]
    s = TRANSFORM.saturation_state(water, 7.0e6)
    held(h) = TRANSFORM.Fluid.held_enthalpy(2.0, water, 7.0e6, h)
    pipe(slip) = GenericPipe(; name = :pipe, medium = water, geometry = StraightPipe(diameter = 0.05, length = 4.0), n = 4, slip, Q_gen = 4.0e4 * (1 + min(1, t / 10)), start = FixedStart(p = 7.0e6, h = held.(h_start)))
    volume = π / 4 * 0.05^2
    for (slip, records) in ((2, (10.0 => 3.96542168, 60.0 => 3.90742898)), (1 + 0.8 * min(1, t / 20), (60.0 => 3.78728318,)))
        sys, sol = in_a_row(pipe(slip), water, 60.0; m_flow = 2.0, h = 1.25e6, p = 7.0e6, tol = 1.0e-7)
        mass(time) = volume * sum(sol(time; idxs = sys.pipe.rho[i]) for i in 1:4)
        for (time, M) in records
            @test mass(time) ≈ M rtol = 2.0e-3
        end
        # At the end all heat leaves with what moves
        @test final(sol, sys.pipe.port_b.h_outflow) ≈ 1.25e6 + 3.2e5 / 2 rtol = 1.0e-6
        slip isa Int && @test volume * sum(final(sol, sys.pipe.rho[i] * sys.pipe.h[i] - sys.pipe.p[i]) for i in 1:4) ≈ 5.04636908e6 rtol = 2.0e-3
    end
    # A slip ratio from the densities; and what flows back in at the end that has a resistance
    zivi(rho_l, rho_v) = cbrt(rho_l / rho_v)
    for m_flow in (2.0, -2.0)
        sys, sol = in_a_row(GenericPipe(; name = :pipe, medium = water, geometry = StraightPipe(diameter = 0.05, length = 4.0), n = 2, slip = zivi, start = FixedStart(p = 7.0e6, h = 1.5e6)), water, 60.0; m_flow, h = 1.5e6, p = 7.0e6, T_back = 500.0, tol = 1.0e-7)
        m_flow > 0 && @test void_fraction((1.5e6 - s.h_l) / (s.h_v - s.h_l), s.rho_l, s.rho_v; slip = zivi(s.rho_l, s.rho_v)) ≈ (s.rho_l - final(sol, sys.pipe.rho[2])) / (s.rho_l - s.rho_v) rtol = 2.0e-3
        m_flow < 0 && @test final(sol, sys.pipe.port_a.h_outflow) ≈ enthalpy(water, 7.0e6, 500.0) rtol = 1.0e-4
    end
end

@testset "what moves and what is held" begin
    # By hand, with the quality x = (h - h_l) / (h_v - h_l) of what moves: held is x / (x + 2 (1 - x)). Viscosity and the substance at the wall go with what moves, in TRANSFORM's equations too
    s = TRANSFORM.saturation_state(water, 7.0e6)
    x = (1.5e6 - s.h_l) / (s.h_v - s.h_l)
    held = s.h_l + x / (x + 2 * (1 - x)) * (s.h_v - s.h_l)
    @test TRANSFORM.Fluid.held_enthalpy(2.0, water, 7.0e6, 1.5e6) ≈ held rtol = 1.0e-9
    medium = WithTraces(water; tritium = 1.0e-6)
    @named pipe = GenericPipe(; medium, geometry = StraightPipe(diameter = 0.05, length = 4.0), slip = 2.0, mass_transfer = (tritium = MassTransfer(alpha = 1.0e-4),), start = FixedStart(p = 7.0e6, h = held, C = 1.0e-6))
    @named wall = FixedConcentration(; C = 0.00023, n = 1)
    sys, sol = in_a_row(pipe, medium, 1.0e-3; m_flow = 2.0, h = 1.5e6, p = 7.0e6, C = 1.0e-6, more = [connect(wall.port, pipe.mole_tritium)], parts = [wall], tol = 1.0e-6)
    of(i, h) = getproperty(fluid_state(water, 7.0e6, h), i)
    @test final(sol, sys.pipe.rho[1]) ≈ of(:rho, held) rtol = 1.0e-3
    @test final(sol, sys.pipe.mu[1]) ≈ of(:mu, 1.5e6) rtol = 1.0e-3
    @test final(sol, sys.pipe.mole_tritium.n_flow[1]) ≈ 1.0e-4 * π * 0.05 * 4 * (0.00023 - 1.0e-6 * of(:rho, 1.5e6)) rtol = 1.0e-2
end

@testset "heat and substances made in the fluid" begin
    medium = WithTraces(liquid; iodine = 1.0e-6, xenon = 1.0e-6)
    made(v) = [1.0e-6 * v.V * 1000 - 0.01 * v.C[1] * v.mass, (0.01 * v.C[1] - 0.002 * v.C[2]) * v.mass] # a chain
    @named pipe = GenericPipe(; medium, geometry = StraightPipe(diameter = 0.02, length = 3.0), n = 3, Q_gen = [100.0, 0.0, 300.0], trace_gen = made, n_parallel = 2, start = FixedStart(p = 2.0e5, T = 300.0))
    for sign in (1, -1)
        sys, sol = in_a_row(pipe, medium, 2000.0; m_flow = sign * 0.02)
        through = sign == 1 ? (1:3) : (3:-1:1)
        T, C, X = 300.0, 0.0, 0.0
        tau = 1000 * π / 4 * 0.02^2 / 0.01
        for i in through
            T += (100.0, 0.0, 300.0)[i] / (0.01 * 4000)
            C = (C + 1.0e-6 * tau) / (1 + 0.01tau)
            X = (X + 0.01 * C * tau) / (1 + 0.002tau)
            @test final(sol, sys.pipe.T[i]) ≈ T rtol = 1.0e-5
            @test final(sol, sys.pipe.C[i, 1]) ≈ C rtol = 1.0e-5
            @test final(sol, sys.pipe.C[i, 2]) ≈ X rtol = 1.0e-5
        end
    end
end

@testset "substances through the wall" begin
    # The concentration falls towards that of the wall, here held at 2 mol/m³, as with any plug of fluid: by 1 / (1 + NTU / n) in each volume
    medium = WithTraces(liquid; salt = 1.0e-3, tritium = 1.0e-3)
    geometry = StraightPipe(diameter = 0.02, length = 3.0)
    f_alpha = MassTransfer(sherwood = f -> laminar_turbulent(f.Re, 4.36, nusselt_dittus_boelter(f.Re, f.Sc)), diffusion = T -> 1.0e-9 * T / 300)
    for (law, m_flow, n_parallel, per_mole) in ((MassTransfer(alpha = 1.0e-4), 0.02, 2, 1.0), (MassTransfer(alpha = 1.0e-4, per_mole = 0.003), -0.01, 1, 0.003), (f_alpha, 0.5, 1, 1.0), (MassTransfer(alpha = 1.0e4), 0.02, 1, 1.0))
        @named pipe = GenericPipe(; medium, geometry, n = 4, mass_transfer = (tritium = law,), n_parallel, start = FixedStart(p = 2.0e5, T = 300.0))
        @named wall = FixedConcentration(; C = 2.0, n = 4)
        C_in = 10.0e-3 * per_mole
        sys, sol = in_a_row(pipe, medium, 2000.0; m_flow, C = [1.0e-3, C_in], C_back = [1.0e-3, C_in], more = [connect(wall.port, pipe.mole_tritium)], parts = [wall])
        one = abs(m_flow) / n_parallel
        alpha = law === f_alpha ? (mu = final(sol, sys.pipe.mu[1]); 0.023 * (4one / (π * 0.02 * mu))^0.8 * (mu / 1000 / 1.0e-9)^0.4 * 1.0e-9 / 0.02) : law.coefficient(nothing)
        ntu = alpha * π * 0.02 * 3 / (one / 1000)
        C_out = 2.0e-3 * per_mole + 8.0e-3 * per_mole * (1 + ntu / 4)^-4
        @test final(sol, sys.pipe.C[m_flow > 0 ? 4 : 1, 2]) ≈ C_out rtol = 1.0e-4
        @test final(sol, sys.pipe.C[2, 1]) ≈ 1.0e-3 rtol = 1.0e-6
        @test final(sol, sum(sys.pipe.mole_tritium.n_flow[i] for i in 1:4)) ≈ abs(m_flow) * (C_out - C_in) / per_mole rtol = 1.0e-4
    end
end

@testset "heat along the fluid" begin
    # Sodium at rest, hot in the first volume: the slowest wave between 5 volumes of closed ends
    sodium = LinearLiquid(rho_ref = 850.0, cp = 1270.0, lambda = 65.0, kappa_T = 1.0e-10, beta_T = 1.0e-9)
    for added in (0, 35.0)
        T = [600 + 10 * cos(π * (i - 0.5) / 5) for i in 1:5]
        @named pipe = GenericPipe(; medium = sodium, geometry = StraightPipe(diameter = 0.05, length = 0.5), n = 5, axial_conduction = added, start = FixedStart(; p = 2.0e5, T))
        sys, sol = in_a_row(pipe, sodium, 100.0; m_flow = 0.0)
        rate = (65 + added) / (850 * 1270) * 2 * (1 - cos(π / 5)) / 0.1^2
        @test final(sol, sys.pipe.T[1]) - 600 ≈ (T[1] - 600) * exp(-100rate) rtol = 2.0e-3
    end
    # One value for each volume: two halves in a row
    still = LinearLiquid(rho_ref = 1000.0, cp = 4000.0, lambda = 0.6)
    @named pipe = GenericPipe(; medium = still, geometry = StraightPipe(diameter = 0.05, length = 0.2), n = 2, axial_conduction = [0.0, 35.0], start = FixedStart(; p = 2.0e5, T = [320.0, 300.0]))
    sys, sol = in_a_row(pipe, still, 1.0e-3; m_flow = 0.0)
    @test sol(0.0; idxs = sys.pipe.E_b[2]) ≈ 20 / (0.05 / 0.6 + 0.05 / 35.6) * π / 4 * 0.05^2 rtol = 1.0e-3
end

@testset "a wall of several layers" begin
    # By hand: film, steel and insulation in a row
    steel, wool = ConstantSolid(rho = 8000.0, cp = 500.0, lambda = 20.0), ConstantSolid(rho = 100.0, cp = 800.0, lambda = 0.05)
    @named pipe = PipeWithWall(;
        medium = liquid, geometry = StraightPipe(diameter = 0.05, length = 2.0), material = (steel, wool), thickness = (0.003, 0.04), n_r = (1, 30), n = 2, n_parallel = 3, heat_transfer = ConstantCoefficient(500.0),
        start = FixedStart(p = 2.0e5, T = 400.0), start_wall = (FixedStart(T = 400.0), FixedStart(T = 300.0))
    )
    @named outside = FixedTemperature(; T = 290.0, n = 2)
    sys, sol = in_a_row(pipe, liquid, 2.0e5; m_flow = 3.0, T = 400.0, more = [connect(outside.port, pipe.heat_port)], parts = [outside])
    R = 1 / (500 * π * 0.05) + log(0.028 / 0.025) / (2π * 20) + log(0.068 / 0.028) / (2π * 0.05)
    @test final(sol, sum(sys.pipe.heat_port.Q_flow[i] for i in 1:2)) ≈ -3 * 110 * 2 / R rtol = 2.0e-3
    @test final(sol, sys.pipe.wall_2.r_inner) ≈ 0.028
    # At rest and heated, in a steady state from the start: all volumes as warm as one alone, by hand. From one number for the pressure the search failed for 3 and more
    still = LinearLiquid(rho_ref = 850.0, cp = 1270.0, lambda = 65.0, kappa_T = 1.0e-10)
    @named pipe = PipeWithWall(;
        medium = still, geometry = StraightPipe(diameter = 0.05, length = 2.0), material = (steel, wool), thickness = (0.003, 0.04), n_r = (2, 6), n = 4, n_parallel = 3, heat_transfer = ConstantCoefficient(500.0),
        Q_gen = 50.0, start = SteadyStart(p = fill(2.0e5, 4), T = 500.0), start_wall = (SteadyStart(T = 500.0), SteadyStart(T = 400.0))
    )
    @named outside = FixedTemperature(; T = 300.0, n = 4)
    sys, sol = in_a_row(pipe, still, 1.0; m_flow = 0.0, T = 500.0, more = [connect(outside.port, pipe.heat_port)], parts = [outside])
    @test sol(0.0; idxs = sys.pipe.pipe.T) .- 300 ≈ fill(100 * R, 4) rtol = 0.03 # 6 layers of wool
    @test sol(0.0; idxs = sum(sys.pipe.heat_port.Q_flow[i] for i in 1:4)) ≈ -600 rtol = 1.0e-8
end

@testset "plug flow, as in Dymola" begin
    # TRANSFORMTest.Fluid.Pipes.TransportDelay_Reversal: the flow turns round four times; fluid from the start, fluid that has turned on its way and fluid that has passed through
    medium = WithTraces(LinearLiquid(rho_ref = 995.586, kappa_T = 1.0e-15); tracer = 1.0)
    @named pipe = PlugFlowPipe(; medium, V = 0.14)
    @named left = MassFlowSource(; medium, m_flow = 8 * cos(2π * t / 80), h = 1.0e5 + 400t, C = 2 + t / 100)
    @named right = PressureBoundary(; medium, p = 1.0e5, h = 2.4e5 - 700t, C = 5.0)
    sys = mtkcompile(System([connect(left.port, pipe.port_a), connect(pipe.port_b, right.port)], t, [], []; systems = [pipe, left, right], name = :m))
    prob = ODEProblem(sys, [], (0.0, 160.0))
    for run in 1:2 # the second run must not remember the first
        sol = solve(prob, FBDF(); reltol = 1.0e-6, abstol = 1.0e-6, dtmax = 1.0)
        @test SciMLBase.successful_retcode(sol)
        for (time, h_a, h_b, C_a, C_b) in (
                (10.0, 104000.0, 167655.359, 2.0999999, 3.44975781), (20.0, 108000.0, 137689.234, 2.20000005, 2.80762649), (30.0, 104000.0, 219000.0, 2.0999999, 5.0), (60.0, 215362.453, 198000.0, 5.0, 5.0),
                (70.0, 128000.0, 205000.0, 2.70000005, 5.0), (90.0, 136000.0, 128320.258, 2.9000001, 2.70800662), (100.0, 140000.0, 130078.602, 3.0, 2.75196505), (140.0, 159362.453, 142000.0, 5.0, 5.0),
            )
            @test sol(time; idxs = sys.pipe.port_a.h_outflow) ≈ h_a atol = 20
            @test sol(time; idxs = sys.pipe.port_b.h_outflow) ≈ h_b atol = 20
            @test sol(time; idxs = outflow_traces(sys.pipe.port_a, medium)[1]) ≈ C_a atol = 1.0e-3
            @test sol(time; idxs = outflow_traces(sys.pipe.port_b, medium)[1]) ≈ C_b atol = 1.0e-3
        end
    end
end

@testset "plug flow, one way and at rest" begin
    # 10 kg, 1 kg/s: what comes in at 1.5 s leaves at 11.5 s, also when a solution is asked for a time that it has stored
    medium = LinearLiquid(rho_ref = 1000.0, kappa_T = 1.0e-15)
    @parameters h_new = 1.0e5
    @named pipe = PlugFlowPipe(; medium, V = 0.01)
    @named left = MassFlowSource(; medium, m_flow = 1.0, h = ifelse(t < 1.5, 1.0e5, h_new))
    @named right = PressureBoundary(; medium, p = 1.0e5, h = 1.0e5)
    sys = mtkcompile(System([connect(left.port, pipe.port_a), connect(pipe.port_b, right.port)], t, [], [h_new]; systems = [pipe, left, right], name = :m))
    prob = ODEProblem(sys, [], (0.0, 25.0))
    run(prob) = solve(prob, FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, dtmax = 1.0, tstops = [1.0, 2.0])
    leaves(sol, time) = sol(time; idxs = sys.pipe.port_b.h_outflow)
    first_run = run(prob)
    second = run(remake(prob; p = [h_new => 2.0e5]))
    for time in [13.0; 13.01; 20.0; 25.0; second.t[second.t .> 12.1]]
        @test leaves(second, time) ≈ 2.0e5
        @test leaves(first_run, time) ≈ 1.0e5 # the second run does not change the first
    end
    @test leaves(second, 10.9) ≈ 1.0e5
    # Flow, a stop and flow again: what stands at the outlet stays there, though the solver lets the fluid drift by rounding. The fluid of the start goes from 100 to 300 kJ/kg
    @named left = MassFlowSource(; medium, m_flow = ifelse(t < 1, 3.0, ifelse(t < 3, 0.0, 4.25)), h = 1.0e5)
    @named right = PressureBoundary(; medium, p = 1.0e5, h = 3.0e5)
    sys = mtkcompile(System([connect(left.port, pipe.port_a), connect(pipe.port_b, right.port)], t, [], []; systems = [pipe, left, right], name = :m))
    stopped = solve(ODEProblem(sys, [], (0.0, 5.0)), FBDF(); reltol = 1.0e-7, abstol = 1.0e-7, tstops = [1.0, 3.0])
    for time in [1.5, 2.0, 2.5, 2.9]
        @test leaves(stopped, time) ≈ 2.4e5 rtol = 1.0e-5
    end
    @test leaves(stopped, 4.0) ≈ 1.0e5 + 2.0e5 * (1 - 0.3 - 0.425) rtol = 1.0e-5
    # The same with a drift given by hand, and a second stop just one filling behind the first: what leaves came in where the solver drifted
    at_outlet(points, now) = TRANSFORM.Fluid.leaving(TRANSFORM.Fluid.PlugPath(points), 1, true, now)
    @test at_outlet([[0.0, 0.0, 1.0e5, 3.0e5], [1.0, 0.3, 1.0e5, 3.0e5], [2.0, 0.3 - 1.0e-9, 1.0e5, 3.0e5]], [2.5, 0.3 - 2.0e-9, 1.0e5, 3.0e5]) ≈ 2.4e5 rtol = 1.0e-6
    first_stop = [[0.0, 0.0, 1.0e5, 3.0e5], [100.0, 0.1, 2.0e5, 3.0e5], [200.0, 0.2 - 1.4e-8, 2.0e5, 3.0e5], [200.1, 0.2 - 1.1e-8, 2.0e5, 3.0e5], [400.0, 0.2, 2.0e5, 3.0e5]]
    @test at_outlet([first_stop; [[1399.0, 1.199, 2.0e5, 3.0e5]]], [1400.0, 1.2 - 1.2e-8, 2.0e5, 3.0e5]) ≈ 2.0e5
    # Stopped from 1 to 3 s, while what stands outside changes: what leaves at 5 s came in before
    path = TRANSFORM.Fluid.PlugPath([[0.0, 0.0, 1.0e5, 7.0], [1.0, 0.3, 1.0e5, 7.0], [3.0, 0.3, 2.0e5, 7.0], [5.0, 1.15, 2.0e5, 7.0]])
    leaving(at_b, now) = TRANSFORM.Fluid.leaving(path, 1, at_b, now)
    @test leaving(true, [5.0, 1.15, 2.0e5, 7.0]) ≈ 1.0e5
    @test leaving(false, [2.0, 0.3, 1.5e5, 7.0]) ≈ 1.0e5 # at rest, just behind the entry
end

@testset "one of several equal flows" begin
    @named apart = FlowDivider(; medium = liquid, n = 5)
    @named together = FlowDivider(; medium = liquid, n = 5)
    @named pipe = GenericPipe(; medium = liquid, geometry = StraightPipe(diameter = 0.02, length = 3.0), Q_gen = 400.0, start = FixedStart(p = 2.0e5, T = 300.0))
    @named source = MassFlowSource(; medium = liquid, m_flow = 0.5, T = 300.0)
    @named sink = PressureBoundary(; medium = liquid, p = 2.0e5, T = 300.0)
    eqs = [connect(source.port, apart.port_all), connect(apart.port_one, pipe.port_a), connect(pipe.port_b, together.port_one), connect(together.port_all, sink.port)]
    sys, sol = simulate(System(eqs, t, [], []; systems = [source, sink, apart, together, pipe], name = :m), 200.0)
    @test final(sol, sys.pipe.m_flow[1]) ≈ 0.1
    @test final(sol, sys.pipe.T[1]) ≈ 301 atol = 1.0e-3
    @test final(sol, sys.sink.port.m_flow) ≈ 0.5
end
