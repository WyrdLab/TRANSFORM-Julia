include("setup.jl")
using TRANSFORM.Media: Media
using TRANSFORM.Math: signed_root

# Modelica.Media.Air.SimpleAir
struct SimpleAir <: AbstractMedium end
Media.enthalpy(::SimpleAir, p::PlainReal, T::PlainReal) = 1005.45 * (T - 298.15)
function Media.fluid_state(::SimpleAir, p::PlainReal, h::PlainReal)
    R = 8.31446261815324 / 0.0289651159
    T = 298.15 + h / 1005.45
    rho = p / (R * T)
    return FluidState(promote(T, rho, 1 / (R * T), -rho / (T * 1005.45), 1005.45, 1.82e-5, 0.026)...)
end

# A valve between two boundaries
function between(valve, medium, p_a, p_b; T_a = 300.0, T_b = 300.0, options...)
    @named a = PressureBoundary(; medium, p = p_a, T = T_a, options...)
    @named b = PressureBoundary(; medium, p = p_b, T = T_b)
    @named m = System([connect(a.port, valve.port_a), connect(valve.port_b, b.port)], t, [], []; systems = [a, b, valve])
    return m
end

@testset "a root that is smooth at zero" begin
    for (a, b) in ((1.0, 1.0), (1.0, 1000.0), (700.0, 0.5), (5.0, 0.0))
        xs = range(-3, 3, 6001)
        ys = signed_root.(xs, a, b, 1.0)
        @test all(>=(0), diff(ys))
        @test maximum(abs, diff(ys)) < 0.01 * sqrt(max(a, b)) # no jump
        @test signed_root(0, a, b, 1.0) == 0
        @test signed_root(2.0, a, b, 1.0) ≈ sqrt(2a) && signed_root(-2.0, a, b, 1.0) ≈ -sqrt(2b)
    end
end

@testset "gas that chokes, stops and turns, as in Dymola" begin
    # TRANSFORMTest.Fluid.Valves.ValveCompressible_Choking: three valves from 6 bar into a pressure that rises from 1 to 8 bar
    p_b = 1.0e5 + 7.0e5 * t
    A = flow_area(m_flow = 0.3, dp = 3.0e5, rho = 4.0, p = 5.0e5) / quadratic_opening(0.9)
    valves = (
        Valve(; name = :valve, medium = SimpleAir(), flow = GasFlow(1.5e-4; choked = 0.6), opening = 0.8),
        Valve(; name = :valve, medium = SimpleAir(), flow = GasFlow(flow_area_Kv(6); choked = 0.5 * 0.75), opening = 0.75, check = true),
        Valve(; name = :valve, medium = SimpleAir(), flow = GasFlow(A), opening = 0.5, characteristic = quadratic_opening),
    )
    records = (
        (0.115660787, 0.115236759, 0.096434176, -0.0499794334, -0.14085114), (0.0949811041, 0.0949811041, 0.0904770344, 0, 0),
        (0.122202978, 0.122202978, 0.10801319, -0.0575836301, -0.157763362),
    )
    for (valve, record) in zip(valves, records)
        sys, sol = simulate(between(valve, SimpleAir(), 6.0e5, p_b; T_a = 360.0), 1.0)
        for (time, expected) in zip((0.0, 0.25, 0.5, 0.75, 1.0), record)
            @test sol(time; idxs = sys.valve.m_flow) ≈ expected rtol = 1.0e-4
        end
    end
end

@testset "liquid through a valve that closes and opens, as in Dymola" begin
    # TRANSFORMTest.Fluid.Valves.Valves_Closing: closed from 0.5 to 1 s
    A = flow_area(m_flow = 1.3, dp = 2.0e5, rho = 950.0) / 0.4
    valve = Valve(; name = :valve, medium = Water(), flow = LiquidFlow(A), opening = max(0, abs(1.5 - 2t) - 0.5))
    sys, sol = simulate(between(valve, Water(), 5.0e5, 3.5e5; T_a = 330.0), 1.5)
    for (time, expected) in ((0.0, 2.86592031), (0.15, 2.00614405), (0.375, 0.716480076), (0.75, 0.0), (1.35, 2.00614405))
        @test sol(time; idxs = sys.valve.m_flow) ≈ expected rtol = 1.0e-4
    end
end

@testset "a linear check valve and a square loss in a row, by hand" begin
    # CheckStopValve_Reversal: 1e4 m + 1e4 m^2 = 1e5 sin(2 pi t) forward, nothing backward; open both ways without `check`
    rho = density(Water(), 2.0e5, enthalpy(Water(), 2.0e5, 298.15))
    for (check, back) in ((true, 0.0), (false, -2.7016))
        medium = Water()
        @named source = PressureBoundary(; medium, p = 2.0e5, T = 298.15)
        @named valve = Valve(; medium, flow = LinearFlow(1.0e4), check)
        @named loss = Valve(; medium, flow = LiquidFlow(flow_area(; m_flow = 1.0, dp = 1.0e4, rho); dp_small = 1.0))
        @named sink = PressureBoundary(; medium, p = 2.0e5 + 1.0e5 * sin(2pi * t), T = 298.15)
        @named m = System([connect(source.port, valve.port_a), connect(valve.port_b, loss.port_a), connect(loss.port_b, sink.port)], t, [], []; systems = [source, valve, loss, sink])
        sys, sol = simulate(m, 1.0)
        @test sol(0.25; idxs = sys.valve.m_flow) ≈ back atol = 2.0e-4
        @test sol(0.75; idxs = sys.valve.m_flow) ≈ (sqrt(1 + 4 * 10) - 1) / 2 rtol = 1.0e-4
    end
end

@testset "a tank of gas empties through a valve, by hand" begin
    # Choked flow is in proportion to sqrt(p rho), and what stays in the tank expands isentropically: an exact answer
    medium = WithTraces(SimpleAir(); smoke = 1.0e-3)
    R = 8.31446261815324 / 0.0289651159
    gamma = 1005.45 / (1005.45 - R)
    @named tank = MixingVolume(; medium, V = 1.0, n = 1, start = FixedStart(p = 10.0e5, T = 300.0, C = 2.0e-3))
    @named valve = Valve(; medium, flow = GasFlow(1.0e-3), opening = ifelse(t < 2, 1.0, 0.0))
    @named room = PressureBoundary(; medium, p = 1.0e5, T = 300.0)
    @named m = System([connect(tank.port_1, valve.port_a), connect(valve.port_b, room.port)], t, [], []; systems = [tank, valve, room])
    sys, sol = simulate(m, 4.0)
    rate = 1.0e-3 * (1 - 1 / 3) * sqrt(0.5) * sqrt(R * 300)
    for time in (0.5, 1.9)
        left = (1 + (gamma - 1) / 2 * rate * time)^(-2 / (gamma - 1))
        @test sol(time; idxs = sys.tank.rho) ≈ left * 1.0e6 / (R * 300) rtol = 1.0e-4
        @test sol(time; idxs = sys.tank.p) ≈ left^gamma * 1.0e6 rtol = 1.0e-4
    end
    @test sol(4.0; idxs = sys.tank.p) ≈ sol(2.1; idxs = sys.tank.p) rtol = 1.0e-7 # closed
    @test sol(1.0; idxs = sys.valve.port_b.C_outflow[1]) ≈ 2.0e-3 rtol = 1.0e-6 # the smoke leaves with the air
end

@testset "sizes and characteristics" begin
    @test flow_area_Cv(1) / flow_area_Kv(1) ≈ 0.8665 rtol = 1.0e-3 # 1 Cv is 0.8650 Kv; the two factors are rounded
    @test flow_area(m_flow = 1.0, dp = 1.0e4, rho = 1000.0) ≈ 1 / sqrt(1.0e7)
    @test equal_percentage(1) == 1 && equal_percentage(0) == 0
    @test equal_percentage(0.8) / equal_percentage(0.7) ≈ 20^0.1
end
