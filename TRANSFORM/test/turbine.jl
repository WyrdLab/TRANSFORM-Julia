# Turbines and generators against Dymola's records, the tables of IAPWS-IF97, a textbook and formulas
include("setup.jl")
using ModelingToolkitStandardLibrary.Mechanical.Rotational: Inertia, Torque
using TRANSFORM.Media: region1_entropy, region2_entropy
using TRANSFORM.Fluid: enthalpy_drop

water, helium = Water(), IdealGas()
density_at(medium, p, T) = fluid_state(medium, p, enthalpy(medium, p, T)).rho
const Generic = TRANSFORM.Media.AbstractMedium
by_steps(m, p, h, p_out) = invoke(isentropic_enthalpy, Tuple{Generic, TRANSFORM.PlainReal, TRANSFORM.PlainReal, TRANSFORM.PlainReal}, m, p, h, p_out)

@testset "ideal expansion" begin
    # IAPWS-IF97, tables 5 and 15
    for (p, T, s) in ((3.0e6, 300.0, 0.392294792e3), (80.0e6, 300.0, 0.368563852e3), (3.0e6, 500.0, 0.258041912e4))
        @test region1_entropy(p, T) ≈ s rtol = 2.0e-8
    end
    for (p, T, s) in ((3.5e3, 300.0, 0.852238967e4), (3.5e3, 700.0, 0.101749996e5), (30.0e6, 700.0, 0.517540298e4))
        @test region2_entropy(p, T) ≈ s rtol = 2.0e-8
    end
    # Against dh = dp / rho, which knows no entropy: steam that stays dry, becomes wet, is wet, liquid; and back again
    for (p, h, p_out) in ((6.0e6, 3.4e6, 1.0e6), (6.0e6, 3.2e6, 1.0e4), (1.0e6, 2.5e6, 2.0e4), (1.0e5, 2.6e6, 2.0e6), (1.0e7, 4.0e5, 1.0e5), (1.0e5, 3.0e5, 2.5e7), (2.4e7, 3.3e6, 5.0e6), (5.0e6, 3.3e6, 2.0e7), (5.0e2, 2.8e6, 2.0e2))
        out = isentropic_enthalpy(water, p, h, p_out)
        @test out - h ≈ by_steps(water, p, h, p_out) - h rtol = 3.0e-4 # a step across the boiling line is less exact
        @test isentropic_enthalpy(water, p_out, out, p) ≈ h rtol = 1.0e-9
    end
    # At the ends of the formulas nothing changes at the same pressure
    for (p, h) in ((6.0e6, saturation_state(water, 6.0e6).h_v), (1.0e5, saturation_state(water, 1.0e5).h_v), (2.0e7, enthalpy(water, 2.0e7, 623.15)), (200.0, enthalpy(water, 200.0, 273.15)))
        @test isentropic_enthalpy(water, p, h, p) ≈ h rtol = 1.0e-8
    end
    @test isentropic_enthalpy(helium, 3.0e6, 3.0e6, 1.2e6) ≈ by_steps(helium, 3.0e6, 3.0e6, 1.2e6) rtol = 1.0e-7
    # Smith, Van Ness and Abbott, example 7.6: 59.02 kg/s from 8.6 MPa and 500 °C to 10 kPa at 75 % give 56.4 MW
    @test 59.02 * enthalpy_drop(water, 0.75, nothing, 8.6e6, enthalpy(water, 8.6e6, 773.15), 1.0e4) ≈ 56.4e6 rtol = 2.0e-3
end

@testset "moisture" begin
    # Baumann: the efficiency holds the mean moisture of in- and outlet, for a wet and a dry inlet, and an outlet that stays dry
    moisture(p, h) = (s = saturation_state(water, p); 1 - clamp((h - s.h_l) / (s.h_v - s.h_l), 0, 1))
    for (p, h, p_out) in ((1.0e6, 2.5e6, 2.0e4), (6.0e6, 3.0e6, 1.0e4), (6.0e6, 3.4e6, 3.0e6), (1.0e7, 4.0e5, 1.0e6)), a in (1.0, 0.7), turning in (1.0, 0.75, 0.0, -0.5)
        drop = enthalpy_drop(water, 0.85, a, p, h, p_out, turning)
        @test drop ≈ 0.85 * (1 - a * (moisture(p, h) + moisture(p_out, h - turning * drop)) / 2) * (h - isentropic_enthalpy(water, p, h, p_out)) rtol = 1.0e-10 atol = 1.0e-6
    end
    # Liquid above the highest boiling pressure that `Water` has is no dry steam
    @test enthalpy_drop(water, 0.85, 1.0, 1.7e7, 1.55e6, 1.0e6) ≈ enthalpy_drop(water, 0.85, 1.0, 1.65e7, 1.55e6, 1.0e6) rtol = 0.05
end

# A turbine between two pressures; the eqs join its shaft to something
function between(turbine, medium; p_a, p_b, state_a, T_b, eqs = Equation[], systems = [], name = :m, conditions...)
    @named a = PressureBoundary(; medium, p = p_a, state_a...)
    @named b = PressureBoundary(; medium, p = p_b, T = T_b)
    return System([connect(a.port, turbine.port_a); connect(turbine.port_b, b.port); eqs], t, [], []; name, systems = [a; b; turbine; systems], conditions...)
end
spun_up(turbine, medium, J, w; kw...) = (@named rotor = Inertia(; J, phi = 0.0, w); between(turbine, medium; eqs = [connect(turbine.shaft, rotor.flange_a)], systems = [rotor], kw...))

@testset "from rest and backward, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Turbines_StartFromRest
    gas = (; p_a = 3.0e6, p_b = 1.2e6, state_a = (; T = 900.0), T_b = 600.0)
    flow = Stodola(stodola_area(m_flow = 2.0, p_in = 3.0e6, p_out = 1.2e6, rho = density_at(helium, 3.0e6, 900.0)))
    for (w_nominal, w_start, speeds) in ((250.0, 0.0, (232.143753, 869.513306)), (1.0, 0.0, (279.318542, 883.287048)))
        @named turbine = Turbine(; medium = helium, flow, efficiency = 0.85, efficiency_mech = 0.96, shaft = Shaft(w_nominal))
        sys, sol = simulate(spun_up(turbine, helium, 60.0, w_start; gas...), 10.0)
        @test [sol(time; idxs = sys.rotor.w) for time in (1.0, 10.0)] ≈ collect(speeds) rtol = 3.0e-5
        w_nominal == 250 && w_start == 0 && @test temperature(helium, 1.2e6, sol(1.0; idxs = sys.turbine.h_out)) ≈ 666.447388 rtol = 1.0e-5
        # What the gas gives up is what the rotor gets, over the mechanical efficiency
        @test sol(3.0; idxs = sys.turbine.m_flow * (sys.turbine.h_in - sys.turbine.h_out)) ≈ sol(3.0; idxs = sys.turbine.W) / 0.96 rtol = 1.0e-9
    end
    # Turned backward: in TRANSFORM the brake is 0.96 of what the gas gains, which creates energy, here 1 / 0.96. So all goes faster by 0.96²
    @named turbine = Turbine(; medium = helium, flow, efficiency = 0.85, efficiency_mech = 0.96, shaft = Shaft(250.0))
    sys, sol = simulate(spun_up(turbine, helium, 60.0, -350.0; gas...), 1.0)
    @test sol(0.96^2; idxs = sys.rotor.w) ≈ -210.714539 rtol = 3.0e-5
    @test sol(0.5; idxs = sys.turbine.m_flow * (sys.turbine.h_in - sys.turbine.h_out)) ≈ 0.96 * sol(0.5; idxs = sys.turbine.W) rtol = 1.0e-9
    # A load that is a little more than the torque at rest holds it there
    @named load = Torque()
    @named rotor_held = Inertia(J = 60.0, phi = 0.0, w = 0.0)
    held = between(turbine, helium; gas..., eqs = [connect(turbine.shaft, rotor_held.flange_a), connect(load.flange, rotor_held.flange_b), load.tau.u ~ -19500.0], systems = [rotor_held, load])
    sys, sol = simulate(held, 10.0; tol = 1.0e-6)
    @test 0 < abs(final(sol, sys.turbine.w)) < 0.25
    flow = Stodola(stodola_area(m_flow = 3.0, p_in = 6.0e6, p_out = 8.0e5, rho = density_at(water, 6.0e6, 773.0)))
    @named turbine = Turbine(; medium = water, flow, efficiency = 0.8, efficiency_mech = 0.95, shaft = Shaft(250.0), delay = [0.3 => 3.0, 0.7 => 3.0], W_start = 0.0)
    sys, sol = simulate(spun_up(turbine, water, 80.0, 0.0; p_a = 6.0e6, p_b = 8.0e5, state_a = (; T = 773.0), T_b = 500.0), 10.0)
    @test [sol(time; idxs = sys.rotor.w) for time in (1.0, 10.0)] ≈ [18.476469, 446.611389] rtol = 3.0e-4
    @test [sol(time; idxs = sys.turbine.h_out) for time in (1.0, 10.0)] ≈ [3359733.5, 2981011.0] rtol = 2.0e-5
    # Two delays, with closed nozzles: each part dies away by itself. The shares can be changed in the finished model
    @named turbine = Turbine(; medium = water, flow, efficiency = 0.8, efficiency_mech = 0.8 + 0.1t, admission = 0.0, delay = [0.3 => 1.0, 0.7 => 10.0], W_start = 1000.0)
    sys = mtkcompile(between(turbine, water; p_a = 6.0e6, p_b = 8.0e5, state_a = (; T = 773.0), T_b = 500.0))
    for shares in ([0.3, 0.7], [0.7, 0.3])
        sol = solve(ODEProblem(sys, [sys.turbine.shares => shares], (0.0, 1.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test final(sol, sys.turbine.W) ≈ 1000 * (shares[1] * exp(-1) + shares[2] * exp(-0.1)) rtol = 1.0e-6
    end
end

@testset "flow" begin
    # TRANSFORMTest.Fluid.Machines.StodolaTurbines_Nominal and _PartialArc: 70 kg/s at half arc become 112 at 0.8; here for both laws
    flows = (Stodola(stodola_area(m_flow = 140.0, p_in = 8.0e6, p_out = 1.0e6, rho = density_at(water, 8.0e6, 780.0))), InletPressureFlow(m_flow = 140.0, p = 8.0e6))
    for flow in flows
        @named turbine = Turbine(; medium = water, flow, efficiency = 1.0, admission = 0.5 + 0.03t)
        sys, sol = simulate(between(turbine, water; p_a = 8.0e6, p_b = 1.0e6, state_a = (; T = 780.0), T_b = 500.0), 10.0)
        @test sol[sys.turbine.m_flow][[1, end]] ≈ [70, 112] rtol = 1.0e-8
    end
    @named turbine = Turbine(; medium = water, flow = flows[2], efficiency = 1.0, admission = 0.5)
    sys, sol = simulate(between(turbine, water; p_a = 4.0e6, p_b = 1.0e6, state_a = (; T = 780.0), T_b = 500.0), 1.0)
    @test final(sol, sys.turbine.m_flow) ≈ 35 rtol = 1.0e-8
    # The pressure behind it rises above that before it: the steam is pushed back, and gives no power
    @named turbine = Turbine(; medium = water, flow = flows[1], efficiency = 0.8, shaft = Shaft(300.0), delay = 0.5)
    sys, sol = simulate(spun_up(turbine, water, 1.0e4, 300.0; p_a = 8.0e6, p_b = 7.0e6 + 1.0e6 * min(t, 2), state_a = (; T = 780.0), T_b = 600.0), 10.0)
    @test final(sol, sys.turbine.m_flow) ≈ -flows[1].area * sqrt(9.0e6 * density_at(water, 9.0e6, 600.0) * (1 - (8 / 9)^2)) rtol = 1.0e-8
    @test abs(final(sol, sys.turbine.W)) < 1 && sol(0.0; idxs = sys.turbine.W) > 1.0e6
    @test final(sol, sys.turbine.port_a.h_outflow) ≈ enthalpy(water, 9.0e6, 600.0)
end

@testset "outlet pressure and mechanical efficiency, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.Turbine_MechanicalEfficiency, air
    air = IdealGas(M = 0.0289651159, cp = 1005.45, mu = 1.82e-5, lambda = 0.026)
    area = stodola_area(m_flow = 2.0, p_in = 1.0e6, p_out = 5.0e5, rho = density_at(air, 1.0e6, 580.0))
    ramp(from, to) = from + (to - from) * max(0, min(1, (t - 10) / 80))
    @named turbine = Turbine(medium = air, flow = Stodola(area), efficiency = 0.8, efficiency_mech = ramp(1.0, 0.8))
    sys, sol = simulate(between(turbine, air; p_a = 1.0e6, p_b = ramp(5.0e5, 2.0e5), state_a = (; T = 580.0), T_b = 580.0), 100.0)
    for (time, W, m_flow, T) in ((0.0, 167521.094, 2.0, 496.693481), (100.0, 311115.156, 2.2627809, 409.066101))
        @test sol(time; idxs = sys.turbine.W) ≈ W rtol = 2.0e-5
        @test sol(time; idxs = sys.turbine.m_flow) ≈ m_flow rtol = 2.0e-5
        @test temperature(air, 2.0e5, sol(time; idxs = sys.turbine.h_out)) ≈ T rtol = 1.0e-5
    end
end

@testset "stages with a tap, as in Dymola" begin
    # TRANSFORMTest.Fluid.Machines.MultiStageTurbine_OffDesign: between other pressures than it was designed for
    @named turbine = MultiStageTurbine(medium = water, p = [6.0e6, 1.5e6, 1.0e5], m_flow = [50.0, 42.0], T = 700.0, efficiency = 0.8, V_tap = 0.5, shaft = Shaft(300.0))
    @named a = PressureBoundary(medium = water, p = 4.5e6, T = 680.0)
    @named b = PressureBoundary(medium = water, p = 1.5e5, T = 400.0)
    @named bleed = MassFlowSource(medium = water, m_flow = ifelse(t < 100, -8.0, -3.0), h = 2.9e6)
    @named generator = Generator()
    @named grid = Grid(f = 300 / 2π)
    eqs = [
        connect(a.port, turbine.port_a), connect(turbine.port_b, b.port), connect(bleed.port, turbine.tap_1),
        connect(turbine.shaft, generator.shaft), connect(generator.port, grid.port),
    ]
    @named model = System(eqs, t, [], []; systems = [turbine, a, b, bleed, generator, grid])
    # TRANSFORM sizes the second stage for a temperature that its user gives; here it follows from the first stage
    sys = mtkcompile(model)
    area = stodola_area(m_flow = 42.0, p_in = 1.5e6, p_out = 1.0e5, rho = density_at(water, 1.5e6, 545.0))
    sol = solve(ODEProblem(sys, [sys.turbine.stage_2.flow.area => area], (0.0, 200.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops = [100.0])
    for (x, value) in ((sys.turbine.port_a.m_flow, 37.5575829), (sys.turbine.port_b.m_flow, -34.5575829), (sys.turbine.volume_1.p, 1229891.62), (sys.turbine.volume_1.T, 532.722717), (sys.turbine.port_b.h_outflow, 2633949.25), (sys.grid.port.W, 21119728.0))
        # The power holds small drops. Modelica finds them from the entropy with equations of the standard that are off by up to 25 mK, here exactly
        @test final(sol, x) ≈ value rtol = (x === sys.grid.port.W ? 3.0e-5 : 1.0e-5)
    end
    # At its design point it holds the pressures it was given
    sol = solve(ODEProblem(sys, [sys.a.p => 6.0e6, sys.a.T => 700.0, sys.b.p => 1.0e5], (0.0, 90.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
    @test final(sol, sys.turbine.volume_1.p) ≈ 1.5e6 rtol = 1.0e-6
    @test final(sol, sys.turbine.port_a.m_flow) ≈ 50 rtol = 1.0e-6
end

@testset "generators and grids, as in Dymola" begin
    # TRANSFORMTest.Electrical.Generator_Inertia and Generator_GridDriven
    function run(generator, side; torque, J = 1.0, w = nothing, t_end = 2.0)
        @named motor = Torque()
        @named rotor = Inertia(; J, w)
        @named m = System([connect(motor.flange, rotor.flange_a); connect(rotor.flange_b, generator.shaft); connect(generator.port, side.port); motor.tau.u ~ torque(generator.w)], t, [], []; systems = [generator; side; motor; rotor])
        return simulate(m, t_end)
    end
    @named generator = Generator(efficiency = 0.95, pole_pairs = 3)
    @named stiff = Grid(f = 50)
    sys, sol = run(generator, stiff; torque = w -> 5.0e4 * (1 + t), J = 400.0)
    @test [sol(x; idxs = sys.stiff.port.W) for x in (1.0, 2.0)] ≈ [9948377.0, 14922565.0] rtol = 1.0e-6
    @named generator = Generator(efficiency = 0.9)
    @named soft = Grid(f = 50, droop = 0.04, W_nominal = 5.0e6)
    sys, sol = run(generator, soft; torque = w -> 9000.0, J = 300.0, w = 2π * 49)
    # Its frequency passes 50 Hz, where the power changes its sign. By hand with a fixed step: 51.016472957 and 51.038778038 Hz. Dymola is 1e-4 Hz off at 1 s
    @test [sol(x; idxs = sys.soft.port.f) for x in (1.0, 2.0)] ≈ [51.016472957, 51.038778038] rtol = 1.0e-8
    @test [sol(x; idxs = sys.soft.port.f) for x in (1.0, 2.0)] ≈ [51.0163841, 51.0387764] rtol = 3.0e-6
    @test sol(2.0; idxs = sys.soft.port.W) ≈ 2596938.0 rtol = 1.0e-5
    sys, sol = run(generator, soft; torque = w -> 9000.0, J = 300.0, w = 2π * 50) # without power at the start
    @test sol(2.0; idxs = sys.soft.port.f) ≈ 51.0389 atol = 1.0e-3
    @named generator = Generator(efficiency = 0.85, pole_pairs = 2)
    @named town = PowerSource(W = -3.4e5)
    sys, sol = run(generator, town; torque = w -> 6.0e5 / w, J = 300.0, w = 2π * 45 / 2)
    @test sol(2.0; idxs = sys.town.port.f) ≈ 47.9081383 rtol = 1.0e-6
    # The grid drives the shaft in the second half
    @named generator = Generator(efficiency = 0.0)
    sys, sol = run(generator, stiff; torque = w -> 1000 - 2000t, t_end = 1.0)
    @test sol(1.0; idxs = sys.generator.W_electric) == 0
    @named generator = Generator(efficiency = 0.9, pole_pairs = 3, n_parallel = 3)
    sys, sol = run(generator, stiff; torque = w -> 1000 - 2000t, t_end = 1.0)
    @test sol(1.0; idxs = sys.generator.W_mech) ≈ -104719.758 rtol = 1.0e-6
    @test sol(1.0; idxs = sys.generator.W_electric) ≈ -116355.281 rtol = 1.0e-6
    @test sol(1.0; idxs = sys.stiff.port.W) ≈ -3 * 116355.281 rtol = 1.0e-6
end

@testset "battery" begin
    # Charged with 10 W, limited to 4 W, until its 20 J are full; then emptied
    @named battery = Battery(E_max = 20.0, E_start = 8.0, W = ifelse(t < 10, 10.0, -7.0), W_charge_max = 4.0, W_discharge_max = 5.0, tau = 0.01)
    @named grid = Grid()
    sys, sol = simulate(System([connect(battery.port, grid.port)], t, [], []; systems = [battery, grid], name = :m), 20.0)
    @test [sol(x; idxs = sys.battery.E) for x in (0.0, 1.0, 9.0, 12.0, 20.0)] ≈ [8, 12, 20, 10, 0] atol = 1.0e-2
    @test [sol(x; idxs = sys.grid.port.W) for x in (1.0, 9.0, 12.0, 20.0)] ≈ [-4, 0, 5, 0] atol = 1.0e-5
end
