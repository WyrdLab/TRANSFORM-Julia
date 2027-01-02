# Pumps turned and driven either way, and the small machines beside them: against a published pump trip, results of Dymola and hand calculations
include("setup.jl")
using ModelingToolkitStandardLibrary.Mechanical.Rotational: Flange, Inertia, Torque
constant = LinearLiquid(rho_ref = 995.586, kappa_T = 1.0e-15) # Modelica.Media.Water.ConstantPropertyLiquidWater
water = Water()
rated(rho; efficiency = 0.8, options...) = PumpMap(:radial; V_flow = 50 / rho, head = 3.0e5 / (rho * 9.80665), rho, efficiency, options...)

"A part without storage; `law` gives its equation from the flow and the pressure loss"
function part(law, medium; name)
    @named port_a = TRANSFORM.Fluid.FluidPort(; medium)
    @named port_b = TRANSFORM.Fluid.FluidPort(; medium)
    return System([law(port_a.m_flow, port_a.p - port_b.p); TRANSFORM.Fluid.passes_through(port_a, port_b, medium)], t, [], []; name, systems = [port_a, port_b])
end

"Holds a shaft at the speed `w`"
@component function Turned(; name, w)
    @named flange = Flange()
    @variables phi(t) = 0.0
    return System([D(phi) ~ w, flange.phi ~ phi], t, [phi], []; name, systems = [flange])
end

@testset "a pump that loses its motor, as printed by Wylie and Streeter" begin
    # Fluid Transients (1978), appendix E: 10 cfs, 72 ft, 720 rpm, a valve that closes and a bypass with a check. TRANSFORMTest.Fluid.Machines.Pump_FourQuadrant_Wylie
    # has the same set-up. Both pipes are one stiff column of water here, and elastic in the book: that is the reason for the distance in the flow
    ft, g, rho = 0.3048, 9.80665, 999.2
    liquid = LinearLiquid(rho_ref = rho, kappa_T = 1.0e-15)
    V, H, w, tau = 10 * ft^3, 72 * ft, 720 * 2π / 60, 800 * 4.4482216 * ft
    map = PumpMap(:mixed; V_flow = V, head = H, rho, efficiency = rho * g * H * V / (tau * w))
    area_s, area_d = π / 4 * (1.75 * ft)^2, π / 4 * (1.5 * ft)^2
    K = 0.02 * 1800 * ft / (2 * 1.75 * ft * rho * area_s^2) + 0.02 * 2000 * ft / (2 * 1.5 * ft * rho * area_d^2)
    opening = Table([0, 0.6, 1.2, 1.8, 2.4, 3.0, 3.6, 4.2, 4.8, 5.4, 6.0, 6.6, 7.2], [1, 0.85, 0.58, 0.46, 0.35, 0.25, 0.16, 0.08, 0.03, 0.02, 0.01, 0.001, 0])
    @named suction = PressureBoundary(; medium = liquid, p = 1.0e5 + rho * g * 50 * ft, T = 288.15)
    @named discharge = PressureBoundary(; medium = liquid, p = 1.0e5 + rho * g * 100 * ft, T = 288.15)
    @named line = FluidInertia(; medium = liquid, length = 1800 * ft / area_s + 2000 * ft / area_d, area = 1.0, m_flow_start = 1.033 * rho * V) # steady with the motor on
    @named friction = part((m, dp) -> dp ~ K * m * abs(m), liquid)
    @named pump = Pump(; medium = liquid, head = map, speed = Shaft(w))
    @named valve = part((m, dp) -> opening(t)^2 * dp ~ 0.25 / (2rho * area_d^2) * m * abs(m), liquid)
    @named bypass = part((m, dp) -> m ~ sqrt((dp + sqrt(dp^2 + 30^2)) / 2 * (2rho * area_d^2) / 2), liquid)
    @named inertia = Inertia(; J = 1000 / 32.2 * 14.593903 * ft^2, phi = 0.0, w)
    eqs = [
        connect(suction.port, line.port_a), connect(line.port_b, friction.port_a), connect(friction.port_b, pump.port_a, bypass.port_a), connect(pump.port_b, valve.port_a),
        connect(valve.port_b, discharge.port, bypass.port_b), connect(inertia.flange_b, pump.shaft), inertia.flange_a.tau ~ 0,
    ]
    sys, sol = simulate(System(eqs, t, [], []; systems = [suction, discharge, line, friction, pump, valve, bypass, inertia], name = :m), 6.6; tol = 1.0e-7)
    for (time, speed, flow) in (
            (0, 1, 1.033), (1, 0.762, 0.994), (2, 0.638, 0.908), (3, 0.558, 0.811), (4, 0.496, 0.71), (4.2, 0.485, 0.656), (5, 0.432, 0.302), (6, 0.379, 0.111), (6.6, 0.347, 0.012),
        )
        @test sol(time; idxs = sys.inertia.w) / w ≈ speed atol = 0.0015
        @test sol(time; idxs = sys.pump.m_flow) / (rho * V) ≈ flow atol = 0.008
    end
end

@testset "a trip through all quadrants, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.TurboPump_Trip: the flow turns at 15.6 s, the pump at 38.4 s, and it ends as a turbine that runs free
    rho, w = fluid_state(water, 5.0e5, enthalpy(water, 5.0e5, 300.0)).rho, 157.0
    map = rated(rho)
    @named pump = Pump(; medium = water, head = map, speed = Shaft(w))
    @named a = PressureBoundary(; medium = water, p = 5.0e5, T = 300.0)
    @named b = PressureBoundary(; medium = water, p = 6.5e5, T = 300.0)
    @named line = FluidInertia(; medium = water, length = 100.0, area = π / 4 * 0.25^2, m_flow_start = 50.0)
    @named loss = Valve(; medium = water, flow = LinearFlow(3000.0))
    @named inertia = Inertia(; J = 5.0, phi = 0.0, w)
    @named motor = Torque()
    @variables energy(t)
    eqs = [
        connect(a.port, line.port_a), connect(line.port_b, loss.port_a), connect(loss.port_b, pump.port_a), connect(pump.port_b, b.port),
        connect(motor.flange, inertia.flange_a), connect(inertia.flange_b, pump.shaft), motor.tau.u ~ ifelse(t < 10, map.torque / w, 0.0), D(energy) ~ pump.W,
    ]
    sys = mtkcompile(System(eqs, t, [energy], []; systems = [a, b, line, loss, pump, inertia, motor], initial_conditions = [energy => 0.0], name = :m))
    sol = solve(ODEProblem(sys, [], (0.0, 200.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops = [10.0])
    @test SciMLBase.successful_retcode(sol)
    for (time, m_flow, speed) in ((10.0, 49.9985924, 157.005646), (20.0, -10.9224329, 82.0953751), (38.4, -28.0048542, 0.0798716694), (60.0, -22.2298737, -90.4743423), (100.0, -18.3944263, -101.679436), (200.0, -18.3741455, -101.728485))
        @test sol(time; idxs = sys.pump.m_flow) ≈ m_flow atol = 0.05
        @test sol(time; idxs = sys.inertia.w) ≈ speed atol = 0.15
    end
    # After the trip only the pump works on the shaft
    spent = sol(200.0; idxs = sys.energy) - sol(10.0; idxs = sys.energy)
    @test spent ≈ 2.5 * (sol(10.0; idxs = sys.inertia.w)^2 - sol(200.0; idxs = sys.inertia.w)^2) rtol = 1.0e-4
end

# A pump between a given flow and a given pressure
function swept(pump, m_flow, t_end; medium = constant, p = 1.0e6, more = [], parts = [], tol = 1.0e-8)
    @named source = MassFlowSource(; medium, m_flow, T = 300.0)
    @named sink = PressureBoundary(; medium, p, T = 300.0)
    return simulate(System([connect(source.port, pump.port_a), connect(pump.port_b, sink.port), more...], t, [], []; systems = [source, sink, pump, parts...], name = :m), t_end; tol)
end
rise(sys) = sys.pump.port_b.p - sys.pump.port_a.p

@testset "a locked rotor, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.TurboPump_LockedRotor, through zero flow. At rest the shaft carries a torque and no power
    rho = fluid_state(water, 1.0e6, enthalpy(water, 1.0e6, 300.0)).rho
    @named pump = Pump(; medium = water, head = rated(rho), speed = Shaft(157.0))
    @named lock = Turned(w = 0)
    sys, sol = swept(pump, 10 - 35 * max(0, min(1, (t - 5) / 5)), 20.0; medium = water, more = [connect(lock.flange, pump.shaft)], parts = [lock])
    for (time, dp, tau) in ((1.0, -6671.97998, -1.78249323), (6.0, -600.479858, -0.160424829), (15.0, 51901.2109, 25.9055309))
        @test sol(time; idxs = rise(sys)) ≈ dp atol = 20 # 0.005 % of the nominal head is the rounding at zero flow
        @test sol(time; idxs = sys.pump.shaft.tau) ≈ tau rtol = 2.0e-3
        @test sol(time; idxs = sys.pump.W) == 0
    end
end

@testset "a curve of one's own, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Pump_FourQuadrant_CurveSweep: from -1.5 to twice the nominal flow
    V, H = 50 / 995.586, 3.0e5 / (995.586 * 9.80665)
    curve = HeadCurve(V .* [-0.5, 0, 1, 1.5], H .* [3.1, 2, 1, 0.3])
    power = PowerCurve(V .* [-0.5, 0, 1, 1.5], 3.0e5 * V / 0.8 .* [0.4191, 0.45, 1.0, 0.9911]; rho = 995.586)
    map = rated(995.586; curve, power)
    for (v, h, W) in zip(curve.V_flows, curve.heads, power.powers)
        @test pump_head(map, v, 1.0) ≈ h rtol = 1.0e-9
        @test pump_torque(map, v, 1.0) ≈ W rtol = 1.0e-9
        # Affinity: at half the speed half the flow, a quarter of the head and of the torque
        @test pump_head(map, v / 2, 0.5) ≈ h / 4 rtol = 1.0e-9
        @test pump_torque(map, v / 2, 0.5) ≈ W / 4 rtol = 1.0e-9
    end
    heads = pump_head.(Ref(map), range(-3V, 3V, 3001), 1.0)
    @test all(<(0), diff(heads)) # no jump and no hump where the curve goes over to the set
    @test maximum(abs, diff(diff(heads))) < 2.0e-3 * H
    # The whole sweep runs, and the power heats the water
    @named pump = Pump(; medium = constant, head = map)
    sys, sol = swept(pump, 50 * (-1.5 + 0.035t), 100.0)
    for time in (10.0, 60.0, 95.0)
        m_flow, W = sol(time; idxs = sys.pump.m_flow), sol(time; idxs = sys.pump.W)
        gained = m_flow > 0 ? sys.pump.port_b.h_outflow - sys.source.port.h_outflow : sys.pump.port_a.h_outflow - sys.sink.port.h_outflow
        @test sol(time; idxs = gained) ≈ W / abs(m_flow) rtol = 1.0e-3
    end
end

@testset "sets" begin
    for set in keys(TRANSFORM.Fluid.PUMP_SETS)
        map = PumpMap(set; V_flow = 0.05, head = 30.0, rho = 1000.0, efficiency = 0.75)
        @test pump_head(map, 0.05, 1.0) ≈ 30 rtol = 1.0e-3
        @test pump_torque(map, 0.05, 1.0) ≈ 1000 * 9.80665 * 30 * 0.05 / 0.75 rtol = 1.0e-3
        # Closed circle: the same just before and just behind backward flow at no speed, and at rest nothing
        @test pump_head(map, 1.0e-9, -1.0) ≈ pump_head(map, -1.0e-9, -1.0) rtol = 1.0e-6
        @test pump_head(map, 0.0, 0.0) == pump_torque(map, 0.0, 0.0) == 0
    end
    @test specific_speed(720 * 2π / 60, 10 * 0.3048^3, 72 * 0.3048) * 51.64 ≈ 720 * sqrt(4488.3) / 72^0.75 rtol = 1.0e-3 # rpm, gallons per minute and feet
    @test suction_head(water, 1.0e5, 300.0) ≈ (1.0e5 - 3536.7) / (996.56 * 9.80665) rtol = 1.0e-3
    curve = HeadCurve([0.0, 0.1], [40.0, 20.0])
    @test pump_head(resized(curve, 1.1), 1.1^3 * 0.05, 1.0) ≈ 1.1^2 * pump_head(curve, 0.05, 1.0)
    @test pump_head(resized(curve, 0.9; trimmed = true), 0.9 * 0.05, 1.0) ≈ 0.9^2 * pump_head(curve, 0.05, 1.0)
    map = rated(1000.0)
    @test pump_torque(resized(map, 1.1), 1.1^3 * 0.03, 0.7) ≈ 1.1^5 * pump_torque(map, 0.03, 0.7)
end

@testset "a speed that follows from a set point, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Pump_FourQuadrant_SetPoints: the pressure rise goes from 1 to 0.3, and the flow with it
    @named pump = Pump(; medium = constant, head = rated(995.586), speed = Input())
    for (share, w) in ((1.0, 157.079633), (0.3, 78.377861), (0.5, 104.001732))
        # A linear resistance takes the whole rise
        sys, sol = swept(pump, 50 * share, 1.0; more = [pump.port_b.p - pump.port_a.p ~ 3.0e5 * share])
        @test final(sol, sys.pump.speed) * 50π ≈ w rtol = 2.0e-3
    end
end

@testset "pressure pump" begin
    for (given, p_b) in ((; dp = 2.0e5) => 3.0e5, (; p_out = 2.5e5 + 1.0e4 * t) => 2.6e5)
        @named a = PressureBoundary(; medium = water, p = 1.0e5, T = 300.0)
        @named b = PressureBoundary(; medium = water, p = 2.0e5, T = 320.0)
        @named pump = PressurePump(; medium = water, given...)
        @named loss = Valve(; medium = water, flow = LinearFlow(1.0e5))
        sys, sol = simulate(System([connect(a.port, pump.port_a), connect(pump.port_b, loss.port_a), connect(loss.port_b, b.port)], t, [], []; systems = [a, b, pump, loss], name = :m), 1.0)
        @test final(sol, sys.loss.m_flow) ≈ (p_b - 2.0e5) / 1.0e5 rtol = 1.0e-6
        @test final(sol, sys.pump.port_b.h_outflow) ≈ enthalpy(water, 1.0e5, 300.0)
    end
end

@testset "dry steam back" begin
    @named part_1 = DrySteamBackflow(; medium = water)
    @named source = MassFlowSource(; medium = water, m_flow = cos(π * t), h = 2.4e6)
    @named sink = PressureBoundary(; medium = water, p = 1.0e4, h = 2.0e5)
    sys, sol = simulate(System([connect(source.port, part_1.port_a), connect(part_1.port_b, sink.port)], t, [], []; systems = [source, sink, part_1], name = :m), 1.0)
    @test final(sol, sys.part_1.port_a.h_outflow) ≈ 2583.9e3 rtol = 1.0e-4 # steam tables, 10 kPa
    @test sol(0.0; idxs = sys.part_1.port_b.h_outflow) ≈ 2.4e6
end

@testset "compressor, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Compressor_EnergyBalance: an ideal gas with cp = 1005.45
    air = IdealGas(M = 0.0289651159, cp = 1005.45)
    gamma = 1005.45 / (1005.45 - 8.314462618 / 0.0289651159)
    for (given, ratio) in ((; m_flow = 2.0) => 1.5, (; p_ratio = 3.0) => 3.0)
        @named a = PressureBoundary(; medium = air, p = 1.0e5, T = 300.0)
        @named machine = Compressor(; medium = air, efficiency = 0.8, efficiency_mech = 0.95, given...)
        b = haskey(given, :m_flow) ? PressureBoundary(; name = :b, medium = air, p = ratio * 1.0e5, T = 300.0) : MassFlowSource(; name = :b, medium = air, m_flow = -2.0, T = 300.0)
        sys, sol = simulate(System([connect(a.port, machine.port_a), connect(machine.port_b, b.port)], t, [], []; systems = [a, b, machine], name = :m), 1.0)
        dh = 1005.45 * 300 * (ratio^((gamma - 1) / gamma) - 1) / 0.8
        @test final(sol, sys.machine.dh) ≈ dh rtol = 1.0e-5
        @test final(sol, sys.machine.W) ≈ 2dh / 0.95 rtol = 1.0e-5
        ratio == 1.5 && @test dh ≈ 46272.4727 rtol = 1.0e-4
    end
    # On a shaft the power is that of the torque; gas that flows back takes none
    @named a = PressureBoundary(; medium = air, p = 1.0e5, T = 300.0)
    @named b = PressureBoundary(; medium = air, p = 1.5e5, T = 300.0)
    @named machine = Compressor(; medium = air, efficiency = 0.8, m_flow = 2 * cos(π * t), shaft = Shaft(1000.0))
    @named turner = Turned(w = 800)
    sys, sol = simulate(System([connect(a.port, machine.port_a), connect(machine.port_b, b.port), connect(turner.flange, machine.shaft)], t, [], []; systems = [a, b, machine, turner], name = :m), 1.0)
    @test sol(0.0; idxs = sys.machine.W) ≈ 800 * sol(0.0; idxs = sys.machine.shaft.tau)
    @test sol(0.0; idxs = sys.machine.W) ≈ 0.8 * 92544.9453 rtol = 1.0e-4
    @test final(sol, sys.machine.W) == 0
end
