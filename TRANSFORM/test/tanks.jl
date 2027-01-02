# Tanks with a level, against balances by hand and Dymola's results of TRANSFORMTest.Fluid.Volumes.{Tank_*, DrumCaps_EmptyAndFull, Tanks_SurfaceWork}
include("setup.jl")
using TRANSFORM.Fluid: covered_fraction

simple = LinearLiquid(rho_ref = 995.586, kappa_T = 1.0e-15, cp = 4184.0, mu = 1.0e-3, lambda = 0.598) # ConstantPropertyLiquidWater
# The tank with something at each port, and heat if it has a heat port
function fed(tank, t_end; heat = nothing, tstops = [], parts...)
    eqs = [connect(part.port, getproperty(tank, Symbol(:port_, place))) for (place, part) in pairs(parts)]
    systems = [tank; collect(values(parts))]
    heat === nothing || (push!(systems, heat); push!(eqs, connect(heat.port, tank.heat_port)))
    @named m = System(eqs, t, [], []; systems)
    sys = mtkcompile(m)
    sol = solve(ODEProblem(sys, [], (0.0, t_end)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops)
    return getproperty(sys, nameof(tank)), sol
end
flow(m_flow, T = 293.15; medium = simple, options...) = MassFlowSource(; name = :feed, medium, m_flow, T, options...)

@testset "shapes" begin
    frustum = TankShape(heights = [0, 0.5, 1.5, 3], areas = [0.4, 1, 2, 2])
    lying = LyingCylinder(diameter = 1.4, length = 3)
    # Tank_Shapes: 1 m³ more in each
    for (shape, first, last) in ((Drum(diameter = 2), 0.1841540372, 0.671676815), (Drum(diameter = 1.2, height = 3), 0.248054716, 1.1726135), (lying, 0.1, 0.415104508), (frustum, 0.2, 1.08366656), (frustum, 0.5, 1.23205078))
        @test liquid_level(shape, TRANSFORM.Fluid.at_level(shape, first)[1] + 1) ≈ last rtol = 1.0e-5
    end
    @test wetted_area(frustum, 1.08366656) ≈ 4.40882969 rtol = 1.0e-5
    # DrumCaps_EmptyAndFull, half full and full. The lowest part of the second one belongs to the reactor vessel
    traditional = Drum(parts = [(:bottom, 1.6, 0), (:cylinder, 2.2, 1.5), (:top, 1.8, 0)])
    integral = Drum(parts = [(:cylinder, 1.2, 0.9), (:cylinder, 2.2, 0.4), (:top, 2.6, 0)], no_wall_below = 0.9)
    topcap = Drum(parts = [(:cylinder, 0.1, 0.1), (:top, 0.08, 0)], no_wall_below = 0)
    for (shape, level, surface, wetted, wall) in (
            (traditional, 1.6097796, 7.60265446 / 2, 19.2360668 / 2, 38.9557495 / 2),
            (integral, 1.49576008, 10.377799 / 2, 8.72719479 / 2, 26.7663689 / 2),
            (topcap, 0.058533363, 0.0157079641 / 2, 0.0367775969 / 2, 0.0829380453 / 2),
        )
        h = liquid_level(shape, vessel_volume(shape) / 2)
        @test h ≈ level rtol = 1.0e-5
        @test level_area(shape, h) ≈ surface rtol = 1.0e-5
        @test wetted_area(shape, h) ≈ wetted atol = 2.0e-2 * wetted
        @test vessel_wall_area(shape) ≈ wall rtol = 2.0e-2
    end
    # The surface is the slope of the volume, the level is its inverse, and the wall of a slender frustum is that of a cone
    for shape in (frustum, lying, traditional, integral, UprightCylinder(diameter = 1, height = 2)), part in (0.1, 0.35, 0.8)
        h = part * TRANSFORM.Fluid.vessel_height(shape)
        V(h) = TRANSFORM.Fluid.at_level(shape, h)[1]
        @test liquid_level(shape, V(h)) ≈ h rtol = 1.0e-9
        @test level_area(shape, h) ≈ (V(h + 1.0e-5) - V(h - 1.0e-5)) / 2.0e-5 rtol = 1.0e-6
    end
    @test isnan(liquid_level(lying, -0.1)) && isnan(liquid_level(lying, 5.0))
    @test vessel_volume(lying) ≈ π * 0.49 * 3
    @test vessel_wall_area(lying) ≈ π * 1.4 * 3 + 2π * 0.49
    @test wetted_area(lying, 0.7) ≈ vessel_wall_area(lying) / 2
end

@testset "fed above the level, heated, with a dye" begin
    # Tank_PortHeights. By hand: 1.5 kg/s stay, and with a constant heat capacity heat and dye mix alike
    medium = WithTraces(simple; dye = 1.0e-3)
    @named tank = Tank(;
        medium, shape = UprightCylinder(diameter = 1, height = 5), level_start = 1, start = FixedStart(p = 3.0e5, T = 293.15, C = 1.0e-3),
        ports = (bottom = 0, middle = 1.5, top = 4, out = 0.5), heat_port = true
    )
    nothing_in(name) = MassFlowSource(; name, medium, m_flow = 0, T = 300)
    sys, sol = fed(
        tank, 1000.0; heat = FixedHeatFlow(name = :heat, Q_flow = 5.0e4), bottom = nothing_in(:n_1), middle = nothing_in(:n_2),
        top = flow(2.0, 333.15; medium, C = 5.0e-3), out = MassFlowSource(; name = :drain, medium, m_flow = -0.5, T = 300)
    )
    m_0 = 995.586 * π / 4
    for (time, level, T, C, p_1, p_2, p_3) in ((500.0, 1.95916343, 320.371063, 0.00336832949, 319128.031, 304482.969, 3.0e5), (1000.0, 2.91832685, 328.101013, 0.00404086104, 328492.688, 313847.625, 3.0e5))
        kept = (1 + 1.5 * time / m_0)^(-2 / 1.5)
        @test sol(time; idxs = sys.level) ≈ level rtol = 1.0e-5
        @test sol(time; idxs = sys.C[1]) ≈ 5.0e-3 - 4.0e-3 * kept rtol = 1.0e-5
        @test sol(time; idxs = sys.C[1]) ≈ C rtol = 1.0e-5
        @test sol(time; idxs = sys.T) ≈ 293.15 + (40 + 5.0e4 / 2 / 4184) * (1 - kept) rtol = 1.0e-5
        @test sol(time; idxs = sys.T) ≈ T rtol = 1.0e-5
        @test sol(time; idxs = [sys.port_bottom.p, sys.port_middle.p, sys.port_top.p]) ≈ [p_1, p_2, p_3] rtol = 1.0e-5
    end
end

@testset "gas that is closed in, and a pressure that rises" begin
    # Tank_ClosedGas: a tank fed from 200 bar until the gas is small
    @named filled = Tank(medium = simple, shape = UprightCylinder(diameter = 1, height = 2), level_start = 0.4, start = FixedStart(p = 1.0e5, T = 300.0), n_gas = 1, ports = (a = 0,))
    @named far = PressureBoundary(medium = simple, p = 200.0e5, T = 300.0)
    @named line = Valve(medium = simple, flow = LinearFlow(3.0e6))
    @named m = System([connect(far.port, line.port_a), connect(line.port_b, filled.port_a)], t, [], []; systems = [far, line, filled])
    sys, sol = simulate(m, 600.0)
    @test final(sol, sys.filled.level) ≈ 1.99199224 rtol = 1.0e-6
    @test final(sol, sys.filled.p) ≈ 1.6e5 / (2 - final(sol, sys.filled.level)) rtol = 1.0e-5
    # One that is filled and emptied fast, a ball of water
    @named fast = Tank(medium = Water(), shape = Drum(diameter = 2), level_start = 1, start = FixedStart(p = 30.0e5, T = 300.0), n_gas = 1.4, ports = (a = 0,))
    sys, sol = fed(fast, 600.0; tstops = [300.0], a = flow(ifelse(t < 300, 5, -5), 310.0; medium = Water()))
    @test sol(300.0; idxs = sys.level) ≈ 1.51993048 rtol = 1.0e-4
    @test sol(300.0; idxs = sys.p) ≈ 169.421158e5 rtol = 1.0e-4
    @test sol(600.0; idxs = sys.level) ≈ 1.00081491 rtol = 1.0e-4
    @test sol(600.0; idxs = sys.p) ≈ 30.0514126e5 rtol = 1.0e-4
    # Tank_Content: heat in the water while the gas over it gets to 101 bar
    @named water = Tank(medium = Water(), shape = UprightCylinder(diameter = 1, height = 4), level_start = 1, start = FixedStart(p = 1.0e5, T = 300.0), p_gas = 1.0e5 + 1.0e4 * t, Q_gen = 2.0e5, ports = (a = 0,))
    sys, sol = fed(water, 1000.0; a = flow(1.0, 330.0; medium = Water()))
    @test sol(500.0; idxs = sys.T) ≈ 330.506683 rtol = 2.0e-5
    @test sol(500.0; idxs = sys.level) ≈ 1.65517342 rtol = 2.0e-5
    @test sol(1000.0; idxs = sys.T) ≈ 344.008362 rtol = 5.0e-5
    @test sol(1000.0; idxs = sys.level) ≈ 2.31225824 rtol = 5.0e-5
    # Energy by hand: what stays is what came in, less the work on the gas
    U = sys.rho * sys.V * sys.h - sys.p * sys.V
    steps = range(0, 1000, 2001)
    p, V = sol(steps; idxs = sys.p).u, sol(steps; idxs = sys.V).u
    work = sum((p[i] + p[i + 1]) / 2 * (V[i + 1] - V[i]) for i in 1:2000)
    came = sum(enthalpy(Water(), (p[i] + p[i + 1]) / 2 * 0 + sol(steps[i]; idxs = sys.port_a.p), 330.0) for i in 1:2000) / 2000 * 1000
    @test sol(1000.0; idxs = U) - sol(0.0; idxs = U) ≈ 2.0e8 + came - work rtol = 1.0e-4
end

@testset "a port that runs dry" begin
    @test covered_fraction(0.5, 1.0) ≈ 0.5
    @test covered_fraction(0.25, 1.0) ≈ 1 / 3 - sqrt(3) / 4π rtol = 1.0e-12
    # Tank_RaisedOutlet: drained by its weight, drained by a lower pressure, and filled through an opening above the level. Between 1 and 2 m the level falls as an exponential, and then slower
    for (diameter, level_start, R, p, results) in ((0.4, 1.6, 20, 1.0e5, (1.00999987, 1.00222361)), (0.1, 1.6, 2.0e3, 0.9e5, (1.36528599, 1.00067019)), (0.4, 0.8, 500, 1.05e5, (1.10675669, 1.44982564)))
        @named tank = Tank(medium = simple, shape = UprightCylinder(diameter = 2, height = 3), level_start = level_start, start = FixedStart(p = 1.0e5, T = 293.15), ports = (out = 1,), openings = (out = diameter,))
        @named line = Valve(medium = simple, flow = LinearFlow(R))
        @named sink = PressureBoundary(; medium = simple, p, T = 293.15)
        @named m = System([connect(tank.port_out, line.port_a), connect(line.port_b, sink.port)], t, [], []; systems = [tank, line, sink])
        sys, sol = simulate(m, 400.0)
        @test sol(100.0; idxs = sys.tank.level) ≈ results[1] rtol = 1.0e-3
        @test sol(400.0; idxs = sys.tank.level) ≈ results[2] rtol = 1.0e-3
    end
    # Tank_OutletPipe: through a pipe that falls 1 m
    @named tank = Tank(medium = Water(), shape = UprightCylinder(diameter = 1, height = 3), level_start = 1.6, start = FixedStart(p = 1.0e5, T = 300.0), ports = (out = 1,), openings = (out = 0.05,))
    @named pipe = GenericPipe(medium = Water(), geometry = StraightPipe(diameter = 0.05, length = 10, height = -1), n = 3, pressure_at_a = false, pressure_at_b = false, start = FixedStart(p = 1.0e5, T = 300.0))
    @named sink = PressureBoundary(medium = Water(), p = 1.0e5, T = 300.0)
    @named m = System([connect(tank.port_out, pipe.port_a), connect(pipe.port_b, sink.port)], t, [], []; systems = [tank, pipe, sink])
    sys, sol = simulate(m, 1000.0)
    @test sol(100.0; idxs = sys.tank.level) ≈ 1.00557542 rtol = 1.0e-3
    @test sol(500.0; idxs = sys.tank.level) ≈ 1.00000727 rtol = 1.0e-4
    # A level exactly at the edge of an opening: nothing moves. A closed tank that is heated
    @test TRANSFORM.Fluid.covered_fraction(0.05, 0.1) ≈ 0.5
    @named tank = Tank(medium = simple, shape = UprightCylinder(diameter = 2, height = 3), level_start = 1, start = FixedStart(p = 1.0e5, T = 293.15), ports = (out = 1,), openings = (out = 0.1,))
    @named line = Valve(medium = simple, flow = LinearFlow(2000))
    @named sink = PressureBoundary(medium = simple, p = 0.9e5, T = 293.15)
    sys, sol = simulate(System([connect(tank.port_out, line.port_a), connect(line.port_b, sink.port)], t, [], []; systems = [tank, line, sink], name = :m), 100.0)
    @test final(sol, sys.tank.level) ≈ 1 atol = 1.0e-5
    @test final(sol, sys.tank.port_out.m_flow) ≈ 0 atol = 1.0e-2
    @named tank = Tank(medium = simple, shape = UprightCylinder(diameter = 2, height = 3), level_start = 1, start = FixedStart(p = 1.0e5, T = 293.15), ports = (;), Q_gen = 1.0e5)
    sys, sol = simulate(System(Equation[], t, [], []; systems = [tank], name = :m), 100.0)
    @test final(sol, sys.tank.T) ≈ 293.15 + 1.0e7 / (995.586 * π * 4184) rtol = 1.0e-5
    # Without an opening the run stops when the level is at the port and liquid still leaves, and when the tank is full
    @named tank = Tank(medium = simple, shape = UprightCylinder(diameter = 1, height = 1), level_start = 0.5, start = FixedStart(p = 1.0e5, T = 300.0), ports = (a = 0.2,))
    for (m_flow, level) in ((-1.0, 0.2), (1.0, 1.0))
        sys, sol = fed(tank, 1000.0; a = flow(m_flow))
        @test sol.retcode != ReturnCode.Success
        @test filter(isfinite, sol[sys.level])[end] ≈ level rtol = 1.0e-3
    end
end
