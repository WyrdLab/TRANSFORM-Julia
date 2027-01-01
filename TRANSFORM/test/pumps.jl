include("setup.jl")
using TRANSFORM.Fluid: pump_power
using TRANSFORM.Media: ForwardDiff
water = Water()
const g = 9.80665

# A pump between two boundaries
function lifting(pump, medium, p_a, p_b; h = 1.0e5)
    @named a = PressureBoundary(; medium, p = p_a, h)
    @named b = PressureBoundary(; medium, p = p_b, h)
    return System([connect(a.port, pump.port_a), connect(pump.port_b, b.port)], t, [], []; name = :m, systems = [a, pump, b])
end

@testset "head curves, by hand" begin
    parabola = QuadraticHead(V_flow = 0.1, head = 30.0, head_shutoff = 50.0)
    curve = HeadCurve([0.008, 0.01, 0.012], [20.6, 20.0, 18.0])
    from_zero = HeadCurve([0.0, 0.1, 0.15], [60.0, 30.0, 0.0])
    @test pump_head(parabola, 0.1, 1.0) ≈ 30 && pump_head(parabola, 0.0, 1.0) == 50
    @test pump_head(parabola, 0.05, 1.0) ≈ 50 - 20 / 4 rtol = 1.0e-3
    @test pump_head(curve, 0.01, 1.0) == 20
    @test pump_head(from_zero, 0.15, 1.0) ≈ 0 atol = 1.0e-12
    for (c, size) in ((parabola, 0.1), (curve, 0.01), (from_zero, 0.1))
        for speed in (0.0, 1.0e-6, 0.01, 0.5, 1.0, 1.3)
            # A larger flow has a smaller head, with no jump, also backward and at rest
            heads = pump_head.(Ref(c), range(-2size, 3size, 5001), speed)
            @test all(<(0), diff(heads))
            @test maximum(abs, diff(heads)) < 0.01 * (heads[1] - heads[end])
            # Affinity: flow with the speed, head with its square
            speed > 0.1 && @test pump_head(c, 0.9size * speed, speed) ≈ speed^2 * pump_head(c, 0.9size, 1.0) rtol = 1.0e-3
        end
        @test pump_head(c, size, 0.0) < 0 < pump_head(c, -size, 0.0)
        @test pump_head(c, 0.02, 1.0e-9) ≈ pump_head(c, 0.02, 0.0) rtol = 1.0e-5
    end
end

@testset "curves of other shapes, and at rest" begin
    for (V, H) in (([-0.02, 0.01], [40.0, 10.0]), ([-0.01, 0.0, 0.01], [40.0, 30.0, 20.0]), ([0.0, 0.01], [20.0, 20.0]), ([0.0, 0.01, 0.02], [20.0, 25.0, 22.0]))
        curve = HeadCurve(V, H)
        @test pump_head.(Ref(curve), V, 1.0) ≈ H
        @test pump_head(curve, 0.01, 0.0) <= 0 <= pump_head(curve, -0.01, 0.0)
    end
    @test pump_head(HeadCurve([-0.02, 0.01], [40.0, 10.0]), 0.01, 0.0) ≈ -30 / 5.0e-4 * 1.0e-4 rtol = 1.0e-3 # -6 m, as in TRANSFORM
    @test minimum(pump_power.(Ref(PowerCurve([0.0, 0.001, 0.01], [3.0e3, 1.0e3, 1.2e3]; rho = 1000.0)), 0:1.0e-5:0.01, 1.0)) ≈ 1000
    curve = HeadCurve([0.0, 0.01, 0.015], [40.0, 20.0, 0.0])
    power = PowerCurve([0.0, 0.01, 0.015], [2.0e3, 3.0e3, 3.3e3]; rho = 996.0)
    for f in (pump_head, pump_power), x in (-0.01, 0.0, 0.01)
        g(speed) = f(f === pump_head ? curve : power, x, speed)
        @test ForwardDiff.derivative(g, 0.0) ≈ (g(1.0e-8) - g(0.0)) / 1.0e-8 atol = 1.0e-3
    end
    @test ForwardDiff.derivative(V -> pump_head(curve, V, 0.0), 0.0) < 0
    # At rest between equal pressures
    @named pump = Pump(; medium = water, head = curve, efficiency = 0.7, speed = 0)
    sys, sol = simulate(lifting(pump, water, 1.0e5, 1.0e5), 1.0)
    @test abs(final(sol, sys.pump.m_flow)) < 1.0e-6
end

@testset "pumps that fade to rest" begin
    # Between equal pressures, with curves that begin at, above and below 0 flow
    curves = (HeadCurve([0.0, 0.01], [40.0, 20.0]), HeadCurve([0.0, 0.01, 0.015], [40.0, 20.0, 0.0]), HeadCurve([0.008, 0.01, 0.012], [20.6, 20.0, 18.0]), HeadCurve([-0.01, 0.0], [40.0, 20.0]), QuadraticHead(V_flow = 0.01, head = 20.0))
    for head in curves, check in (false, true), tol in (1.0e-6, 1.0e-8)
        @named pump = Pump(; medium = LinearLiquid(), head, efficiency = 0.7, check, speed = max(0, 1 - 2t))
        sys, sol = simulate(lifting(pump, LinearLiquid(), 6.0e5, 6.0e5), 2.0; tol)
        @test sol[sys.pump.V_flow][1] > 0.005
        @test abs(final(sol, sys.pump.V_flow)) < 1.0e-4
    end
    # A check holds back also for a curve with flows below 0 only
    @named pump = Pump(; medium = water, head = HeadCurve([-0.02, -0.01], [40.0, 30.0]), efficiency = 0.7, check = true)
    sys, sol = simulate(lifting(pump, water, 6.0e5, 9.0e5), 1.0)
    @test final(sol, sys.pump.V_flow) == 0
    # Nor does it matter if a curve has no head left at 0 flow
    for head in (HeadCurve([-0.02, -0.01], [40.0, 20.0]), HeadCurve([-0.02, -0.01], [40.0, 10.0]))
        @named pump = Pump(; medium = water, head, efficiency = 0.7, check = true)
        sys, sol = simulate(lifting(pump, water, 6.0e5, 7.0e5), 1.0)
        @test final(sol, sys.pump.V_flow) == 0
    end
    # Nor if it has none at all; a constant head needs a resistance next to the pump
    @named pump = Pump(; medium = water, head = HeadCurve([0.0, 0.01], [0.0, 0.0]), efficiency = 0.7, check = true)
    @named a = PressureBoundary(; medium = water, p = 6.0e5, T = 300.0)
    @named b = PressureBoundary(; medium = water, p = 7.0e5, T = 300.0)
    @named line = Valve(; medium = water, flow = LinearFlow(1.0e4))
    @named m = System([connect(a.port, pump.port_a), connect(pump.port_b, line.port_a), connect(line.port_b, b.port)], t, [], []; systems = [a, b, pump, line])
    sys, sol = simulate(m, 1.0)
    @test final(sol, sys.pump.V_flow) == 0
    # A pump at rest is a resistance, also with a curve that ends as high as it begins: 1 bar are 10.2 m, by hand with its range of 5 m at 0.02 m3/s
    @named pump = Pump(; medium = LinearLiquid(), head = HeadCurve([0.0, 0.01, 0.02], [20.0, 25.0, 20.0]), efficiency = 0.7, speed = 0)
    sys, sol = simulate(lifting(pump, LinearLiquid(), 6.0e5, 7.0e5), 1.0)
    @test final(sol, sys.pump.V_flow) ≈ -0.02 * sqrt(1.0e5 / (998.4 * 9.80665) / 5) rtol = 1.0e-3
    powers = [3.0e3, 1.0e3]
    power = PowerCurve([0.0, 0.01], powers; rho = 1000.0)
    powers .= 100
    @test pump_power(power, 0.0025, 1.0) ≈ 2500
end

@testset "power by the affinity laws, by hand" begin
    power = PowerCurve([0.0, 0.01, 0.015], [2.0e3, 3.0e3, 3.3e3]; rho = 996.0)
    @test pump_power(power, 0.01, 1.0) ≈ 3.0e3
    for V_flow in (-0.004, 0.0, 0.007, 0.02)
        @test pump_power(power, V_flow / 2, 0.5) ≈ pump_power(power, V_flow, 1.0) / 8
    end
end

@testset "a pump curve at 110 % speed, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Pump_CurveForms, the pump with a check valve: the back pressure rises from 22 to 32 m and falls to -28 m
    medium = LinearLiquid()
    head = HeadCurve([0.008, 0.01, 0.012], [20.6, 20.0, 18.0])
    rho = density(medium, 6.0e5, 1.0e5)
    lift = ifelse(t < 20, 22 + 0.5t, 32 - 0.75 * (t - 20))
    @named pump = Pump(; medium, head, efficiency = 0.7, speed = 1.1, check = true)
    sys, sol = simulate(lifting(pump, medium, 6.0e5, 6.0e5 + rho * g * lift), 100.0)
    for (time, expected) in ((0, 13.0054874), (10, 2.5151515), (25, 0), (50, 24.363636), (75, 39.0530205), (90, 45.0517273), (100, 48.4888344))
        @test 1000 * sol(time; idxs = sys.pump.V_flow) ≈ expected rtol = 1.0e-4 atol = 0.004 # 1.15 mm of head, to open, over 330 m s/m³ near no flow
    end
end

@testset "a power curve while the flow turns around, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Pump_Controlled_ZeroFlow: 50 kg/s falls to -25 kg/s between 10 and 110 s
    p_b = 2.0e6
    rho = density(water, p_b - 3.0e5, enthalpy(water, p_b - 3.0e5, 300.0))
    V, W = 50 / rho, 3.0e5 * 50 / rho
    @named pump = Pump(; medium = water, head = QuadraticHead(V_flow = V, head = 3.0e5 / (rho * g)), power = PowerCurve([0, V, 1.5V], [0.6W, 1.25W, 1.5W]; rho))
    @named a = MassFlowSource(; medium = water, m_flow = 50 - 0.75 * min(100, max(t - 10, 0)), T = 300.0)
    @named b = PressureBoundary(; medium = water, p = p_b, T = 300.0)
    @named m = System([connect(a.port, pump.port_a), connect(pump.port_b, b.port)], t, [], []; systems = [a, pump, b])
    sys, sol = simulate(m, 120.0)
    for (time, dh, power) in ((0, 376.026306, 18801.3164), (30, 458.106171, 16033.7158), (60, 921.659729, 11520.7461), (90, 706.781006, 7067.81006), (120, 165.377274, 4134.43164))
        @test sol(time; idxs = sys.pump.W) ≈ power rtol = 1.0e-4
        @test sol(time; idxs = sys.pump.W / abs(sys.pump.m_flow)) ≈ dh rtol = 1.0e-4
        # The source and the boundary have 300 K, each at its pressure
        outflow, h_in = time < 76 ? (sys.pump.port_b.h_outflow, sys.a.port.h_outflow) : (sys.pump.port_a.h_outflow, sys.b.port.h_outflow)
        @test sol(time; idxs = outflow - h_in) ≈ dh rtol = 1.0e-4
    end
end

@testset "energy, parallel pumps and a stop, by hand" begin
    # Two pumps fill a closed loop's worth of work into a volume; then they stop and the water runs back through them
    medium = WithTraces(water; salt = 1.0e-3)
    head = QuadraticHead(V_flow = 0.01, head = 20.0)
    speed = max(0, min(1, 2 - t / 20))
    @named low = PressureBoundary(; medium, p = 2.0e5, T = 300.0, C = 1.0e-3)
    @named pump = Pump(; medium, head, efficiency = 0.6, speed, n_parallel = 2)
    @named tank = MixingVolume(; medium, V = 0.01, start = FixedStart(p = 3.0e5, T = 300.0, C = 1.0e-3))
    @named line = Valve(; medium, flow = LiquidFlow(flow_area(m_flow = 20.0, dp = 1.0e5, rho = 1000.0)))
    @named high = PressureBoundary(; medium, p = 3.0e5, T = 310.0, C = 3.0e-3)
    eqs = [connect(low.port, pump.port_a), connect(pump.port_b, tank.port_1), connect(tank.port_2, line.port_a), connect(line.port_b, high.port)]
    @named m = System(eqs, t, [], []; systems = [low, pump, tank, line, high])
    sys, sol = simulate(m, 60.0)
    at_work(x) = sol(19.0; idxs = x)
    rho = at_work(sys.pump.rho)
    @test at_work(sys.pump.port_a.m_flow) ≈ 2at_work(sys.pump.m_flow)
    @test at_work(sys.pump.dp) ≈ rho * g * (40 - 20 * (at_work(sys.pump.V_flow) / 0.01)^2) rtol = 1.0e-3
    @test at_work(sys.pump.W) ≈ at_work(sys.pump.V_flow) * at_work(sys.pump.dp) / 0.6 rtol = 1.0e-9
    @test at_work(sys.tank.h) - at_work(sys.low.port.h_outflow) ≈ at_work(sys.pump.W) / at_work(sys.pump.m_flow) rtol = 1.0e-3
    # At rest: 1 bar back through the valve and the pumps, no work, and the water of the other side
    @test final(sol, sys.pump.m_flow) < -1
    @test final(sol, sys.pump.W) == 0
    @test final(sol, sys.pump.port_a.h_outflow) ≈ final(sol, sys.high.port.h_outflow) rtol = 1.0e-5
    @test final(sol, sys.pump.port_a.C_salt) ≈ 3.0e-3 rtol = 1.0e-5
    @test_throws ArgumentError Pump(; name = :p, medium, head)
end

@testset "a given flow between two volumes" begin
    @named a = PressureBoundary(; medium = water, p = 2.0e5, h = 1.0e5)
    @named line_a = Valve(; medium = water, flow = LinearFlow(1.0e4))
    @named before = MixingVolume(; medium = water, V = 0.2, start = FixedStart(p = 1.9e5, h = 1.0e5))
    @named pump = MassFlowPump(; medium = water, m_flow = 1.0)
    @named behind = MixingVolume(; medium = water, V = 0.2, start = FixedStart(p = 5.1e5, h = 1.0e5))
    @named line_b = Valve(; medium = water, flow = LinearFlow(1.0e4))
    @named b = PressureBoundary(; medium = water, p = 5.0e5, h = 1.0e5)
    eqs = [
        connect(a.port, line_a.port_a), connect(line_a.port_b, before.port_1), connect(before.port_2, pump.port_a),
        connect(pump.port_b, behind.port_1), connect(behind.port_2, line_b.port_a), connect(line_b.port_b, b.port),
    ]
    @named m = System(eqs, t, [], []; systems = [a, line_a, before, pump, behind, line_b, b])
    sys, sol = simulate(m, 10.0)
    @test final(sol, sys.before.p) ≈ 1.9e5 rtol = 1.0e-5
    @test final(sol, sys.behind.p) ≈ 5.1e5 rtol = 1.0e-5
end

@testset "a given flow" begin
    @named pump = MassFlowPump(; medium = water, m_flow = 3.0, efficiency = 0.5)
    @named plain_pump = MassFlowPump(; medium = water, m_flow = 3.0)
    for (pump, work) in ((pump, 2), (plain_pump, 0))
        @named tank = MixingVolume(; medium = water, V = 0.001, start = FixedStart(p = 5.0e5, h = 1.0e5))
        @named a = PressureBoundary(; medium = water, p = 1.0e5, h = 1.0e5)
        @named line = Valve(; medium = water, flow = LinearFlow(1.0))
        @named b = PressureBoundary(; medium = water, p = 5.0e5, h = 1.0e5)
        @named m = System([connect(a.port, pump.port_a), connect(pump.port_b, tank.port_1), connect(tank.port_2, line.port_a), connect(line.port_b, b.port)], t, [], []; systems = [a, pump, tank, line, b])
        sys, sol = simulate(m, 20.0)
        @test final(sol, sys.b.port.m_flow) ≈ 3 rtol = 1.0e-5
        @test final(sol, sys.tank.h) - 1.0e5 ≈ work * 4.0e5 / density(water, 1.0e5, 1.0e5) atol = 0.1
    end
end

@testset "a pump with a power curve that turns backward, stops and starts" begin
    # No other component holds the flow: a pump between two pressures, without a volume
    head = HeadCurve([0.0, 0.01, 0.015], [40.0, 20.0, 0.0])
    power = PowerCurve([0.0, 0.01, 0.015], [2.0e3, 3.0e3, 3.3e3]; rho = 996.0)
    @named pump = Pump(; medium = water, head, power, speed = max(0, cos(t / 10)))
    sys, sol = simulate(lifting(pump, water, 2.0e5, 3.0e5), 60.0)
    V, W = sol[sys.pump.V_flow], sol[sys.pump.W]
    @test minimum(V) < -0.005 && maximum(V) > 0.01
    @test sol(25.0; idxs = sys.pump.W) == 0 # at rest
    @test sol(25.0; idxs = sys.pump.V_flow) ≈ -0.015 * sqrt(1.0e5 / (sol(25.0; idxs = sys.pump.rho) * g * 40)) rtol = 2.0e-4 # the rounding near no flow: 1e-4
    @test sol(25.0; idxs = sys.pump.port_a.h_outflow) == 1.0e5
    @test all(>=(0), W)
    for time in (5.0, 10.0, 50.0) # at 88, 54 and 28 % speed
        speed, V_flow, rho = cos(time / 10), sol(time; idxs = sys.pump.V_flow), sol(time; idxs = sys.pump.rho)
        @test sol(time; idxs = sys.pump.W) ≈ max(0, rho / 996 * speed^3 * pump_power(power, V_flow / speed, 1.0)) rtol = 1.0e-6
    end
end

@testset "a check valve in the pump" begin
    for head in (QuadraticHead(V_flow = 0.01, head = 20.0), HeadCurve([0.008, 0.01, 0.012], [20.6, 20.0, 18.0]))
        @named pump = Pump(; medium = water, head, efficiency = 0.7, speed = max(0, cos(t / 10)), check = true)
        sys, sol = simulate(lifting(pump, water, 2.0e5, 3.0e5), 60.0; tol = 1.0e-6)
        V = sol[sys.pump.V_flow]
        @test minimum(V) == 0 && maximum(V) > 0.01
        @test sol(25.0; idxs = sys.pump.V_flow) == 0
        @test sol(59.8; idxs = sys.pump.V_flow) > 0.01 # it opens again
    end
end
