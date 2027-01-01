include("setup.jl")
using ModelingToolkitStandardLibrary.Mechanical.Rotational: Inertia, Torque
constant = LinearLiquid(rho_ref = 995.586, kappa_T = 1.0e-15) # Modelica.Media.Water.ConstantPropertyLiquidWater
g = 9.80665

# A pump with a motor and an inertia on its shaft lifts water through a long pipe
function on_a_shaft(pump, medium; p_a, p_b, line, R, J, w_start, torque)
    @named a = PressureBoundary(; medium, p = p_a, T = 300.0)
    @named b = PressureBoundary(; medium, p = p_b, T = 300.0)
    @named loss = Valve(; medium, flow = LinearFlow(R))
    @named inertia = Inertia(; J, phi = 0.0, w = w_start)
    @named motor = Torque()
    @variables energy(t) [description = "What the pump took from the shaft, J"]
    eqs = [
        connect(a.port, line.port_a), connect(line.port_b, loss.port_a), connect(loss.port_b, pump.port_a), connect(pump.port_b, b.port),
        connect(motor.flange, inertia.flange_a), connect(inertia.flange_b, pump.shaft), motor.tau.u ~ torque, D(energy) ~ pump.W,
    ]
    return System(eqs, t, [energy], []; systems = [a, b, line, loss, pump, inertia, motor], initial_conditions = [energy => 0.0], name = :m)
end

@testset "started from rest, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Pump_StartFromRest, the Pump_wShaft with a parabola
    head = QuadraticHead(V_flow = 40 / 995.586, head = 2.5e5 / (995.586 * g))
    @named pump = Pump(; medium = constant, head, efficiency = 0.75, speed = Shaft(1200 * 2π / 60))
    @named line = FluidInertia(; medium = constant, length = 2000.0, area = 1.0)
    sys, sol = simulate(on_a_shaft(pump, constant; p_a = 2.0e5, p_b = 2.0e5, line, R = 2.5e5 / 40, J = 4.0, w_start = 0.0, torque = 70.0), 30.0)
    for (time, w, m_flow, tau) in ((3.0, 49.2388458, 8.81334305, 15.4895487), (7.5, 85.8279495, 23.256588, 53.9705391), (15.0, 97.5117111, 28.2150059, 68.4624863), (30.0, 98.7123795, 28.729023, 69.9869156))
        @test sol(time; idxs = sys.inertia.w) ≈ w rtol = 2.0e-4
        @test sol(time; idxs = sys.pump.m_flow) ≈ m_flow rtol = 2.0e-4
        @test sol(time; idxs = sys.pump.shaft.tau) ≈ tau rtol = 2.0e-4
    end
end

@testset "a motor that trips, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Pump_wShaft_Trip: the pump runs down until it only holds the height, and the flow stops
    water = Water()
    rho = fluid_state(water, 3.5e5, enthalpy(water, 3.5e5, 300.0)).rho
    w_nominal = 1500 * 2π / 60
    V, H = 50 / rho, 3.0e5 / (rho * g)
    @named pump = Pump(; medium = water, head = HeadCurve([0.0, V, 1.5V], [2H, H, 0.0]), efficiency = 0.8, speed = Shaft(w_nominal))
    @named line = FluidInertia(; medium = water, length = 100.0, area = π / 4 * 0.25^2, m_flow_start = 50.0)
    torque = ifelse(t < 10, 50 / rho * 3.0e5 / 0.8 / w_nominal, 0.0)
    model = on_a_shaft(pump, water; p_a = 5.0e5, p_b = 6.5e5, line, R = 1.5e5 / 50, J = 5.0, w_start = w_nominal, torque)
    sys = mtkcompile(model)
    sol = solve(ODEProblem(sys, [], (0.0, 200.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops = [10.0])
    @test SciMLBase.successful_retcode(sol)
    for (time, w, m_flow) in ((10.0, 157.08226, 49.9993401), (11.0, 136.167236, 40.2265511), (12.0, 119.959991, 30.2938976), (15.0, 92.6837387, 10.9580469), (20.0, 80.8914032, 1.73172021), (200.0, 78.5403519, 0))
        @test sol(time; idxs = sys.inertia.w) ≈ w rtol = 3.0e-4
        @test sol(time; idxs = sys.line.m_flow) ≈ m_flow rtol = 1.0e-3 atol = 1.0e-4
    end
    # What the shaft loses after the trip the water takes up
    lost(time) = 5 / 2 * sol(time; idxs = sys.inertia.w)^2
    @test lost(10.0) - lost(15.0) ≈ sol(15.0; idxs = sys.energy) - sol(10.0; idxs = sys.energy) rtol = 1.0e-5
    @test sol(12.0; idxs = sys.pump.m_flow * (sys.pump.port_b.h_outflow - sys.a.port.h_outflow)) ≈ sol(12.0; idxs = sys.pump.W) rtol = 1.0e-3
end

@testset "a pump that trips behind a check, and starts again" begin
    # By hand: without flow the power is P w^3 / w_nominal^3, so that 1 / w grows by P / (J w_nominal^3) each second
    curve = HeadCurve([0.0, 0.01, 0.02], [30.0, 20.0, 0.0])
    power = PowerCurve([0.0, 0.01, 0.02], [1.5e3, 2.8e3, 3.5e3]; rho = 995.586)
    torque = 20 * (1 - max(0, min(1, (t - 20) / 0.1)) + max(0, min(1, (t - 60) / 0.1))) # off for 40 s
    for head in (curve, QuadraticHead(V_flow = 0.01, head = 20.0)), tol in (1.0e-6, 1.0e-8)
        @named pump = Pump(; medium = constant, head, power, speed = Shaft(150.0))
        @named line = FluidInertia(; medium = constant, length = 20.0, area = 0.01, check = true)
        sys, sol = simulate(on_a_shaft(pump, constant; p_a = 2.0e5, p_b = 2.5e5, line, R = 2.0e3, J = 0.2, w_start = 0.0, torque), 90.0; tol)
        w(time) = sol(time; idxs = sys.inertia.w)
        m_flow(time) = sol(time; idxs = sys.pump.m_flow)
        @test w(19.0) > 100 && m_flow(19.0) > 2
        @test 1 / w(59.0) - 1 / w(40.0) ≈ 19 * 1.5e3 / (0.2 * 150.0^3) rtol = 3.0e-4 # the power fades near rest
        @test all(abs.(m_flow.(30:59)) .< 1.0e-5) && minimum(sol[sys.pump.m_flow]) > -1.0e-5
        @test w(89.0) ≈ w(19.0) rtol = 1.0e-3
        @test m_flow(89.0) ≈ m_flow(19.0) rtol = 1.0e-3
    end
    # The check may be in the pump if no inertia is next to it
    @named pump = Pump(; medium = constant, head = curve, power, speed = Shaft(150.0), check = true)
    @named line = Valve(; medium = constant, flow = LinearFlow(10.0))
    sys, sol = simulate(on_a_shaft(pump, constant; p_a = 2.0e5, p_b = 2.5e5, line, R = 2.0e3, J = 0.2, w_start = 0.0, torque), 90.0)
    @test sol(50.0; idxs = sys.pump.m_flow) == 0 && sol(89.0; idxs = sys.pump.m_flow) > 2
end
