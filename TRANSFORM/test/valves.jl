include("setup.jl")
using TRANSFORM.Media: Media
using TRANSFORM.Math: signed_root, one_way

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
    slope(x, a, b) = Media.ForwardDiff.derivative(x -> signed_root(x, a, b, 1.0), x)
    for (a, b) in ((1.0, 1.0), (1.0, 1000.0), (700.0, 0.5), (5.0, 0.0))
        xs = range(-3, 3, 6001)
        @test all(>=(0), diff(signed_root.(xs, a, b, 1.0)))
        for x in (-1.0, 0.0, 1.0) # no kink where the formula changes
            @test all(d -> isapprox(slope(x + d, a, b), slope(x, a, b); atol = 1.0e-6 * sqrt(max(a, b))), (-1.0e-9, 1.0e-9))
        end
        @test slope(-100.0, a, b) ≈ sqrt(b) / 20
        @test signed_root(0, a, b, 1.0) == 0
        @test isfinite(signed_root(1.0e3, -a, b, 1.0)) # a search for a start may try this
        @test signed_root(1.0e3, a, b, 1.0) ≈ sqrt(1.0e3a) && signed_root(-1.0e3, a, b, 1.0) ≈ -sqrt(1.0e3b)
    end
end

@testset "gas that chokes, stops and turns, as in Dymola" begin
    # TRANSFORMTest.Fluid.Valves.ValveCompressible_Choking: three valves from 6 bar into a pressure that rises from 1 to 8 bar
    p_b = 1.0e5 + 7.0e5 * t
    A = flow_area(m_flow = 0.3, dp = 3.0e5, rho = 4.0, p = 5.0e5) / 0.81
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
        # Air of 360 K passes forward, and of 300 K back
        @test sol(0.0; idxs = sys.valve.port_b.h_outflow) ≈ enthalpy(SimpleAir(), 6.0e5, 360.0)
        @test sol(1.0; idxs = sys.valve.port_a.h_outflow) ≈ enthalpy(SimpleAir(), 8.0e5, 300.0)
    end
    # The same valve the other way round, choked backward
    forward, backward = map(((1.0e6, 1.0e5), (1.0e5, 1.0e6))) do (p_a, p_b)
        sys, sol = simulate(between(Valve(; name = :valve, medium = SimpleAir(), flow = GasFlow(1.0e-4)), SimpleAir(), p_a, p_b), 1.0)
        final(sol, sys.valve.m_flow)
    end
    @test forward == -backward ≈ 1.0e-4 * 2 / 3 * sqrt(0.5e6 * density(SimpleAir(), 1.0e6, enthalpy(SimpleAir(), 1.0e6, 300.0)))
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
    for (check, back) in ((true, 0.0), (false, -2.67476))
        medium = Water()
        @named source = PressureBoundary(; medium, p = 2.0e5, T = 298.15)
        @named valve = Valve(; medium, flow = LinearFlow(1.0e4), check)
        @named loss = Valve(; medium, flow = LiquidFlow(flow_area(; m_flow = 1.0, dp = 1.0e4, rho); dp_small = 0.1))
        @named sink = PressureBoundary(; medium, p = 2.0e5 + 1.0e5 * sin(2pi * t), T = 350.0) # lighter, so less comes back
        @named m = System([connect(source.port, valve.port_a), connect(valve.port_b, loss.port_a), connect(loss.port_b, sink.port)], t, [], []; systems = [source, valve, loss, sink])
        sys, sol = simulate(m, 1.0)
        @test sol(0.25; idxs = sys.valve.m_flow) ≈ back atol = 5.0e-5
        @test sol(0.75; idxs = sys.valve.m_flow) ≈ (sqrt(1 + 4 * 10) - 1) / 2 rtol = 1.0e-4
    end
end

@testset "check valves without resistance, as in Dymola" begin
    # TRANSFORMTest.Fluid.Valves.CheckValve_SmallResistance: one starts closed, the other open, each before a resistance
    for (R, sign, record) in ((4.0e4, 1, (0.0155759146, 0.636618674, 0.954918742)), (5.0e4, -1, (0.254657477, 0.2546601, 0.763945699)))
        @named a = PressureBoundary(; medium = Water(), p = 3.0e5, T = 300.0)
        @named valve = CheckValve(; medium = Water(), dp_open = 1.0)
        @named pipe = Valve(; medium = Water(), flow = LinearFlow(R))
        @named b = PressureBoundary(; medium = Water(), p = 3.0e5 + sign * 8.0e4 * cos(2pi * t), T = 300.0)
        @variables passed(t) = 0
        eqs = [connect(a.port, valve.port_a), connect(valve.port_b, pipe.port_a), connect(pipe.port_b, b.port), D(passed) ~ valve.port_a.m_flow]
        @named m = System(eqs, t, [passed], []; systems = [a, valve, pipe, b])
        sys, sol = simulate(m, 1.5)
        for (time, expected) in zip((0.45, 0.75, 1.5) .- (0.15, 0, 0), record)
            @test sol(time; idxs = sys.passed) ≈ expected atol = 3.0e-5
        end
    end
end

@testset "resistance of check valves, by hand" begin
    # 80,100 Pa over two resistances of 40,000 Pa/(kg/s)
    for (valve, expected) in ((CheckValve(; name = :valve, medium = Water(), R = 4.0e4), 1.0), (Valve(; name = :valve, medium = Water(), flow = LinearFlow(4.0e4), check = true), 1.00125))
        @named a = PressureBoundary(; medium = Water(), p = 3.801e5, T = 300.0)
        @named pipe = Valve(; medium = Water(), flow = LinearFlow(4.0e4))
        @named b = PressureBoundary(; medium = Water(), p = 3.0e5, T = 300.0)
        @named m = System([connect(a.port, valve.port_a), connect(valve.port_b, pipe.port_a), connect(pipe.port_b, b.port)], t, [], []; systems = [a, valve, pipe, b])
        sys, sol = simulate(m, 1.0)
        @test final(sol, sys.pipe.m_flow) ≈ expected rtol = 1.0e-7
    end
    @test one_way(10.0, 10.0) == 10 && one_way(-1.0, 10.0) == 0
    @test all(x -> Media.ForwardDiff.derivative(x -> one_way(x, 10.0), x) >= 0, -1:0.1:12)
end

@testset "flow that stops and turns next to small and large resistances" begin
    # Each runs at 1e-6 and stays closed, or steam comes back where water went
    checks = [Valve(; name = :valve, medium = Water(), flow, check = true) for flow in (LiquidFlow(1.0e-4), GasFlow(1.0e-4), LinearFlow(1.0e4))]
    both_ways = Valve(; name = :valve, medium = Water(), flow = LiquidFlow(1.0e-4))
    for valve in (checks..., CheckValve(; name = :valve, medium = Water()), both_ways), R in (100.0, 1.0e5)
        @named a = PressureBoundary(; medium = Water(), p = 3.0e5, T = 300.0)
        @named pipe = Valve(; medium = Water(), flow = LinearFlow(R))
        @named b = PressureBoundary(; medium = Water(), p = 3.0e5 + 1.0e5 * cos(t), h = 2.9e6)
        @named m = System([connect(a.port, valve.port_a), connect(valve.port_b, pipe.port_a), connect(pipe.port_b, b.port)], t, [], []; systems = [a, valve, pipe, b])
        sys, sol = simulate(m, 10.0; tol = 1.0e-6)
        back = sol(6.28; idxs = sys.pipe.m_flow)
        @test valve === both_ways ? back < -0.01 : abs(back) < 1 / R # 1 Pa, where the pressure is known to 0.4
        @test sol(Float64(pi); idxs = sys.pipe.m_flow) > 0.5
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
    @test sol(1.0; idxs = sys.valve.port_b.C_smoke) ≈ 2.0e-3 rtol = 1.0e-6 # the smoke leaves with the air
end

@testset "sizes and characteristics" begin
    @test flow_area_Cv(1) / flow_area_Kv(1) ≈ 0.8665 rtol = 1.0e-3 # 1 Cv is 0.8650 Kv; the two factors are rounded
    @test flow_area(m_flow = 1.0, dp = 1.0e4, rho = 1000.0) ≈ 1 / sqrt(1.0e7)
    @test equal_percentage(1) == 1 && equal_percentage(0) == 0
    @test equal_percentage(0.8) / equal_percentage(0.7) ≈ 20^0.1
    # Characteristics_OnOff: the part of the full flow at 5 and 10 % opening
    @test equal_percentage(0.1; range = 30, linear = 0.1) ≈ 0.186934844 / 3.9911623 rtol = 1.0e-6
    @test equal_percentage(0.05; range = 30, linear = 0.1) ≈ 0.186934844 / 3.9911623 / 2 rtol = 1.0e-6
end

@testset "hot water that boils in a valve, as in Dymola" begin
    # TRANSFORMTest.Fluid.Valves.ValveVaporizing_Choking: water of 20 bar and 450 K, behind the valve 15 to 2 bar. Dymola takes the temperature from the
    # backward equations of IF97, which here is 0.02 K off and so 0.05 % in the boiling pressure
    for (flow, first, choked) in ((VaporizingFlow(1.2e-4), 1.89964545, 2.60241652), (VaporizingFlow(flow_area_Kv(5); F_L = 0.8), 2.19250751, 2.66988659))
        valve(check) = Valve(; name = :valve, medium = Water(), flow, opening = 0.75, check)
        sys, sol = simulate(between(valve(false), Water(), 2.0e6, 1.5e6 - 1.3e6t; T_a = 450.0, T_b = 300.0), 1.0)
        @test sol(0.0; idxs = sys.valve.m_flow) ≈ first rtol = 3.0e-4
        @test sol(0.5; idxs = sys.valve.m_flow) ≈ choked rtol = 3.0e-4
        @test sol(1.0; idxs = sys.valve.m_flow) ≈ choked rtol = 3.0e-4
        # The same backward, and nothing with a check
        sys, sol = simulate(between(valve(false), Water(), 1.5e6 - 1.3e6t, 2.0e6; T_a = 300.0, T_b = 450.0), 1.0)
        @test sol([0.0, 1.0]; idxs = sys.valve.m_flow).u ≈ [-first, -choked] rtol = 3.0e-4
        sys, sol = simulate(between(valve(true), Water(), 1.5e6, 2.0e6; T_a = 300.0, T_b = 450.0), 1.0)
        @test sol(1.0; idxs = sys.valve.m_flow) == 0
    end
end

@testset "flows from molecules and from a difference of temperature" begin
    # By hand: steam of 300 K, 18.015 g/mol, over 0.1 m² from 3000 to 2000 Pa
    R_gas = 8.31446261815324 / 0.0180153
    steam = IdealGas(M = 0.0180153, cp = 1900.0)
    for (check, back) in ((false, -1), (true, 0))
        valve = Valve(; name = :valve, medium = steam, flow = KineticFlow(0.1; R_gas, share = 0.5), check)
        sys, sol = simulate(between(valve, steam, 3.0e3 - 2.0e3t, 2.0e3; T_a = 300.0, T_b = 400.0), 1.0)
        @test sol(0.0; idxs = sys.valve.m_flow) ≈ 0.05 * 1.0e3 / sqrt(2π * R_gas * 300) rtol = (check ? 0.01 : 1.0e-8)
        @test sol(1.0; idxs = sys.valve.m_flow) ≈ back * 0.05 * 1.0e3 / sqrt(2π * R_gas * 400)
    end
    # TRANSFORMTest.Fluid.FittingsAndResistances.MassTransportCoefficient_Directions: against the pressure, and heat with it
    water = LinearLiquid(rho_ref = 995.586, cp = 4184.0, T_ref = 273.15)
    valve = Valve(; name = :valve, medium = water, flow = TemperatureDrivenFlow(0.002 * 1.5))
    sys, sol = simulate(between(valve, water, 2.0e5, 1.0e5; T_a = 340.0, T_b = 300 + 80t), 1.0)
    @test sol([0.0, 0.5, 1.0]; idxs = sys.valve.m_flow).u ≈ [0.12, 0, -0.12] atol = 1.0e-9
    heat = sys.valve.port_a.m_flow * ifelse(sys.valve.m_flow > 0, sys.valve.port_b.h_outflow, sys.valve.port_a.h_outflow)
    @test sol([0.0, 1.0]; idxs = heat).u ≈ [33564.0469, -53647.2461] rtol = 1.0e-3
end
