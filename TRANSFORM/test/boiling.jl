# Water that boils and steam that condenses in a pipe: against Dymola, and against balances by hand.
include("setup.jl")
water = Water()

"A vertical pipe with a wall of uniform temperature in each volume, which takes up `Q_flow` W in total from outside"
@component function VerticalPipe(; name, n, m_flow, T_in, Q_flow, start, p = 7.0e6, diameter = 0.01, L = 8.0, start_wall = FixedStart(T = T_in), friction = WallFriction())
    @named bottom = MassFlowSource(; medium = water, m_flow, T = T_in)
    @named top = PressureBoundary(; medium = water, p, T = T_in)
    @named pipe = GenericPipe(; medium = water, geometry = StraightPipe(; diameter, length = L, height = L), heat_transfer = ConstantCoefficient(2000.0), start, n, friction)
    @named wall = HeatCapacitor(; C = 140 * L / n, start = start_wall, n)
    @named heat = FixedHeatFlow(; Q_flow = [Q_flow / n for i in 1:n], n)
    eqs = [connect(bottom.port, pipe.port_a), connect(pipe.port_b, top.port), connect(pipe.heat_port, wall.port, heat.port)]
    return System(eqs, t, [], []; name, systems = [bottom, top, pipe, wall, heat])
end
const flow_300 = 300 * pi * 0.01^2 / 4 # kg/s at 300 kg/(m² s)

@testset "steam condenses to water, as in Dymola" begin
    # TRANSFORMTest.Fluid.Pipes.Condensing_BoilingLine, results recorded in TRANSFORM-UnitTests (commit 3d13a6a7, tolerance 1e-4)
    times = [40.0, 60.0, 80.0, 100.0, 120.0, 150.0, 200.0, 300.0]
    given_up = [199746.5, 716576.375, 1194601.12, 1631266.75, 2025446.62, 2133341.5, 2133410.25, 2133411.75]
    flow = [0.993025661, 0.988128424, 0.983472705, 0.95724684, 0.874261677, 0.999979258, 0.999998748, 1.0]
    T_wall_5 = [639.895813, 551.173462, 501.346008, 481.29538, 461.321472, 459.115448, 459.11554, 459.11554]
    T_wall_10 = [622.304932, 521.477478, 501.208252, 481.209839, 455.213989, 425.213928, 425.183807, 425.183167]
    n, Q_end = 10, -2.0e5 * pi * 0.01 * 8.0
    @named m = VerticalPipe(; n, m_flow = flow_300, T_in = 700.0, Q_flow = Q_end * clamp((t - 20) / 100, 0, 1), start = FixedStart(p = collect(range(7.07e6, 7.0e6, n)), T = 700.0), friction = WallFriction(properties = :mean))
    sys, sol = simulate(m, 300.0; tol = 1.0e-6)
    at(x) = [sol(time, idxs = x) for time in times]
    largest(x) = maximum(abs, x)
    h_in = enthalpy.(Ref(water), at(sys.pipe.p[1]), 700.0)
    @test h_in - at(sys.pipe.h[n]) ≈ given_up atol = 1000 norm = largest # of 2,133,000
    @test at(sys.pipe.m_flow[n + 1]) / flow_300 ≈ flow atol = 1.0e-3 norm = largest
    @test at(sys.wall.T[5]) ≈ T_wall_5 atol = 0.15 norm = largest # the steepest fall is 5 K/s
    @test at(sys.wall.T[n]) ≈ T_wall_10 atol = 0.25 norm = largest
    # By hand: in the end the steam has given up the cooling and the lifting
    @test h_in[end] - final(sol, sys.pipe.h[n]) ≈ -Q_end / flow_300 + 9.80665 * 8 rtol = 1.0e-5

    # The pressure loss. In each segment the friction is that of the mean density and viscosity of both sides, in both models.
    # The weight is not: TRANSFORM takes it from the mean density too, with the steam at the top as one of the sides; here it
    # is that of what is in the pipe. Either rule, applied to this result, gives the number of its model.
    s = [fluid_state(water, final(sol, sys.pipe.p[i]), final(sol, sys.pipe.h[i])) for i in 1:n]
    push!(s, fluid_state(water, 7.0e6, enthalpy(water, 7.0e6, 700.0)))
    lengths = [1.2; fill(0.8, n - 2); 0.4]
    function friction(a, b, L)
        rho, mu = (a.rho + b.rho) / 2, (a.mu + b.mu) / 2
        low, high = 0.0, 1.0e6 # the loss that lets the flow through, by halving
        for _ in 1:60
            dp = (low + high) / 2
            TRANSFORM.Fluid.friction_m_flow(dp, rho, rho, mu, mu, L, 0.01, pi * 0.01^2 / 4, 2.5e-5) < flow_300 ? (low = dp) : (high = dp)
        end
        return low
    end
    rubbing = sum(friction(s[i], s[i + 1], lengths[i]) for i in 1:n)
    @test rubbing + 9.80665 * sum(lengths[i] * (s[i].rho + s[i + 1].rho) / 2 for i in 1:n) ≈ 27383.05 atol = 5
    @test rubbing + 9.80665 * 0.8 * sum(s[i].rho for i in 1:n) ≈ final(sol, sys.pipe.p[1]) - 7.0e6 rtol = 1.0e-4
end

@testset "friction of a boiling mixture, as in Dymola" begin
    # TRANSFORMTest.Fluid.ClosureRelations.TwoPhaseFriction_Homogeneous: the flow at 10 kPa per metre, from liquid to steam with
    # fixed properties, and the loss of a pipe of 1 m with boiling water that flows backward
    for (x, m_flow) in ((0.0, 0.306595027), (0.2, 0.138798282), (0.5, 0.0938870981), (1.0, 0.0681329519))
        rho, mu = 1 / (x / 36.5 + (1 - x) / 740), 1 / (x / 1.9e-5 + (1 - x) / 9.1e-5)
        @test TRANSFORM.Fluid.friction_m_flow(1.0e4, rho, rho, mu, mu, 1.0, 0.012, pi * 0.012^2 / 4, 2.5e-5) ≈ m_flow rtol = 1.0e-5
    end
    @named a = MassFlowSource(; medium = water, m_flow = -1000 * pi * 0.012^2 / 4, h = 1.85e6)
    @named b = PressureBoundary(; medium = water, p = 7.0e6, h = 1.85e6)
    @named pipe = GenericPipe(; medium = water, geometry = StraightPipe(diameter = 0.012, length = 1.0), n = 3, start = FixedStart(p = 7.0e6, h = 1.85e6))
    @named m = System([connect(a.port, pipe.port_a), connect(pipe.port_b, b.port)], t, [], []; systems = [a, b, pipe])
    sys, sol = simulate(m, 20.0; tol = 1.0e-6)
    @test final(sol, sys.pipe.p[1]) - 7.0e6 ≈ -11535.16 rtol = 1.0e-3
end

@testset "every volume has its own start and heat capacity" begin
    h = [1.85e6, 2.0e6, 2.25e6]
    @named closed = PressureBoundary(; medium = water, p = 7.0e6, h = 2.0e6)
    @named pipe = GenericPipe(; medium = water, geometry = StraightPipe(diameter = 0.012, length = 1.0), n = 3, start = FixedStart(; p = [7.2e6, 7.1e6, 7.0e6], h))
    @named bodies = HeatCapacitor(; C = [100.0, 200.0], start = FixedStart(T = [300.0, 310.0]), n = 2)
    @named heat = FixedHeatFlow(; Q_flow = 100.0, n = 2)
    @named m = System([connect(pipe.port_b, closed.port), connect(bodies.port, heat.port)], t, [], []; systems = [closed, pipe, bodies, heat])
    sys, sol = simulate(m, 10.0; tol = 1.0e-6)
    @test [sol[sys.pipe.h[i]][1] for i in 1:3] == h
    @test [final(sol, sys.bodies.T[i]) for i in 1:2] ≈ [310, 315]
end

@testset "friction from liquid to steam, as in Dymola" begin
    # TRANSFORMTest.Fluid.ClosureRelations.TwoPhaseFriction_StartOfBoiling: the flow between two states for a given pressure
    # loss, forward at 1 bar with the properties upstream, and backward at 70 bar with the mean of both sides
    function state(p, x)
        T = saturation_temperature(p)
        return fluid_state(water, p, (1 - x) * TRANSFORM.Media.region1_pT(p, T).h + x * TRANSFORM.Media.region2_pT(p, T).h)
    end
    flow(friction, p, dp, x_a, x_b, diameter, length, roughness) = TRANSFORM.Fluid.segment_m_flow(
        friction, nothing, dp, state(p + dp, x_a), state(p, x_b), (; length, diameter, area = pi * diameter^2 / 4, roughness)
    )
    for (time, forward, backward) in (
            (0.0, 0.0849860162, -0.057991568), (0.2, 0.0851632506, -0.0276709087), (0.5, 0.0252643898, -0.0169434138),
            (0.8, 0.0149987508, -0.0133466404), (1.0, 0.012491243, -0.0113374712),
        )
        low, high = -0.01 + 0.03time, -0.1 + 1.2time
        @test flow(WallFriction(), 1.0e5, 500.0, low, low + 0.01, 0.012, 0.8, 1.0e-5) ≈ forward rtol = 3.0e-4
        @test flow(WallFriction(properties = :mean), 7.0e6, -2000.0, high + 0.05, high, 0.009, 1.3, 2.0e-5) ≈ backward rtol = 3.0e-4
    end
end

@testset "boiling while the flow stops and turns around, $n volumes" for n in (2, 5)
    # Not with one volume: heavy water over boiling, lighter water is unstable there, and the flow surges for ever
    # Water at 540 K, 1000 kg/(m² s) upward, falls to rest at 110 s and then flows down with half of that
    up, Q_flow = 1000 * pi * 0.01^2 / 4, 27.0e3 * pi * 0.01 * 8
    @named m = VerticalPipe(; n, m_flow = up * clamp((110 - t) / 50, -0.5, 1), T_in = 540.0, Q_flow, start = FixedStart(p = 7.0e6, T = 540.0))
    sys, sol = simulate(m, 400.0; tol = 1.0e-6)
    h_in(p) = enthalpy(water, p, 540.0)
    # By hand: the water takes up the heat, less the work of lifting it; on the way down that work comes back
    @test sol(59.0, idxs = sys.pipe.h[n]) - h_in(sol(59.0, idxs = sys.pipe.p[1])) ≈ Q_flow / up - 9.80665 * 8 rtol = 2.0e-3
    @test final(sol, sys.pipe.h[1]) - h_in(7.0e6) ≈ Q_flow / (up / 2) + 9.80665 * 8 rtol = 2.0e-3
    boils(time) = isnan(fluid_state(water, sol(time, idxs = sys.pipe.p[1]), sol(time, idxs = sys.pipe.h[1])).cp)
    @test boils(110.0) && boils(400.0)
end

@testset "steam condenses with hardly any flow, $n volumes, $p Pa" for (n, p) in ((2, 1.0e6), (5, 1.0e5))
    # The cold pipe sucks steam in from both ends, fills with water, and then lets through what comes in
    boils = saturation_temperature(p)
    m_flow, T_in, T_wall = 1.0e-3, boils + 47, boils - 23
    @named a = MassFlowSource(; medium = water, m_flow, T = T_in)
    @named b = PressureBoundary(; medium = water, p, T = T_in)
    @named pipe = GenericPipe(; medium = water, geometry = StraightPipe(diameter = 0.02, length = 3.0), n, friction = WallFriction(properties = :mean), heat_transfer = ConstantCoefficient(3000.0), start = FixedStart(; p, T = T_in))
    @named cold = FixedTemperature(; T = T_wall, n)
    @named m = System([connect(a.port, pipe.port_a), connect(pipe.port_b, b.port), connect(cold.port, pipe.heat_port)], t, [], []; systems = [a, b, pipe, cold])
    sys, sol = simulate(m, 2000.0)
    @test minimum(sol[sys.pipe.m_flow[n + 1]]) < -0.01
    @test final(sol, sys.pipe.m_flow[n + 1]) ≈ m_flow rtol = 1.0e-4
    # By hand: the heat that the first volume has taken from the steam goes through its wall
    Q_1 = m_flow * (enthalpy(water, p, T_in) - final(sol, sys.pipe.h[1]))
    @test Q_1 ≈ 3000 * pi * 0.02 * 3.0 / n * (final(sol, sys.pipe.T[1]) - T_wall) rtol = 1.0e-3
end
@test_throws ArgumentError WallFriction(properties = :downstream)

@testset "steady start of a boiling pipe that flows down, $n volumes" for n in (1, 5)
    Q_flow, h_in = 6800.0, enthalpy(water, 7.0e6, 540.0)
    @named m = VerticalPipe(; n, m_flow = -flow_300, T_in = 540.0, Q_flow, start = SteadyStart(p = 7.0e6, h = 1.35e6), start_wall = SteadyStart(T = 570.0))
    sys, sol = simulate(m, 0.01; tol = 1.0e-6)
    @test first(sol[sys.pipe.h[1]]) ≈ h_in + Q_flow / flow_300 + 9.80665 * 8 rtol = 1.0e-4
    @test first(sol[sys.pipe.m_flow[n + 1]]) ≈ -flow_300 rtol = 1.0e-4
end
@test_throws ArgumentError FixedStart(p = 1.0e5)
@test_throws ArgumentError SteadyStart(p = 1.0e5, T = 300.0, h = 1.0e5)
