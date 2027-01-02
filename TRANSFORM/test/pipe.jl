# The pipe against balances and hand calculations
include("setup.jl")

water = Water()
liquid = LinearLiquid()
shape = StraightPipe(diameter = 0.05, length = 2.0)

# A flow source at `a`, a pressure boundary at `b`, and the inner face of the wall held at `T_wall`
@component function PipeBetween(; name, medium = water, m_flow = 0.5, T_a = 300.0, T_b = 300.0, p_b = 2.0e5, T_wall = nothing, Q_flow = nothing, n = 1, geometry = shape, pipe...)
    @named source = MassFlowSource(; medium, m_flow, T = T_a)
    @named sink = PressureBoundary(; medium, p = p_b, T = T_b)
    heated = T_wall !== nothing || Q_flow !== nothing
    @named pipe = GenericPipe(; medium, geometry, n, heat_transfer = heated ? ConstantCoefficient(2000.0) : nothing, pipe...)
    eqs = [connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port)]
    systems = [source, sink, pipe]
    if heated
        heat = T_wall === nothing ? FixedHeatFlow(; name = :heat, Q_flow, n) : FixedTemperature(; name = :heat, T = T_wall, n)
        push!(eqs, connect(heat.port, pipe.heat_port))
        push!(systems, heat)
    end
    return System(eqs, t, [], []; name, systems)
end
steady = SteadyStart(p = 2.0e5, T = 300.0)

@testset "hot wall, $n volumes, flow $m_flow" for n in (1, 4, 20), m_flow in (0.5, -0.5)
    # Each volume is stirred, so the temperature difference to the wall falls by the same factor in each
    @named m = PipeBetween(; medium = liquid, m_flow, T_wall = 350.0, n, start = steady)
    sys, sol = simulate(m, 1.0)
    NTU = 2000 * π * 0.05 * 2 / (0.5 * 4184)
    along = m_flow > 0 ? (1:n) : (n:-1:1)
    @test [final(sol, sys.pipe.T[i]) for i in along] ≈ [350 - 50 / (1 + NTU / n)^k for k in 1:n] atol = 1.0e-5
end

@testset "what goes in comes out" begin
    # Water heated while its flow turns around: contents and flows over the whole run, from integrals beside the model
    n, Q = 5, [0.0, 2.0e4, 0.0, 1.0e4, 0.0]
    @named m = PipeBetween(; m_flow = 0.5 * cos(t / 5), T_a = 290.0, T_b = 310.0, Q_flow = Q, n, start = FixedStart(p = 2.0e5, T = 300.0), geometry = StraightPipe(diameter = 0.05, length = 2.0, height = 1.5))
    @variables mass_in(t) = 0.0 energy_in(t) = 0.0
    pipe = m.pipe
    # What the flow carries at each end, from the temperatures of the boundaries and not from the pipe's own energy flows
    carried(m_flow, h_left, h_right) = ifelse(m_flow >= 0, m_flow * h_left, m_flow * h_right)
    carried_a = carried(pipe.m_flow[1], enthalpy(water, pipe.port_a.p, 290.0), pipe.h[1])
    carried_b = carried(pipe.m_flow[n + 1], pipe.h[n], enthalpy(water, 2.0e5, 310.0))
    lift = 9.80665 * 1.5 / n * sum((pipe.m_flow[i] + pipe.m_flow[i + 1]) / 2 for i in 1:n)
    @named audit = System([D(mass_in) ~ pipe.m_flow[1] - pipe.m_flow[n + 1], D(energy_in) ~ carried_a - carried_b + sum(Q) - lift], t, [mass_in, energy_in], [])
    sys, sol = simulate(compose(audit, m), 30.0; tol = 1.0e-9)
    V = π * 0.05^2 / 4 * 2 / n
    content(k) = V * sum(sol[sys.m.pipe.rho[i]][k] for i in 1:n)
    energy(k) = V * sum(sol[sys.m.pipe.rho[i]][k] * sol[sys.m.pipe.h[i]][k] - sol[sys.m.pipe.p[i]][k] for i in 1:n)
    @test minimum(sol[sys.m.pipe.m_flow[3]]) < -0.4
    @test content(length(sol.t)) - content(1) ≈ final(sol, sys.mass_in) atol = 1.0e-5
    @test energy(length(sol.t)) - energy(1) ≈ final(sol, sys.energy_in) rtol = 1.0e-4
end

@testset "lifting water costs enthalpy" begin
    # 100 m up an insulated pipe: each kilogram gives up g times the height
    @named m = PipeBetween(; n = 4, p_b = 2.0e5, start = SteadyStart(p = 7.0e5, T = 300.0), geometry = StraightPipe(diameter = 0.05, length = 100.0, height = 100.0))
    sys, sol = simulate(m, 1.0)
    @test final(sol, sys.pipe.port_b.h_outflow) - final(sol, sys.source.port.h_outflow) ≈ -9.80665 * 100 rtol = 1.0e-4
end

@testset "sealed and heated" begin
    # Nothing flows, so the heat all stays as internal energy, and the pressure rises steeply
    heat, time = 1000.0, 20.0
    @named left = MassFlowSource(; medium = water, m_flow = 0.0, T = 300.0)
    @named right = MassFlowSource(; medium = water, m_flow = 0.0, T = 300.0)
    @named pipe = GenericPipe(; medium = water, geometry = shape, n = 2, pressure_at_b = true, heat_transfer = ConstantCoefficient(2000.0), start = FixedStart(p = 2.0e5, T = 300.0))
    @named hot = FixedHeatFlow(; Q_flow = heat / 2, n = 2)
    @named m = System([connect(left.port, pipe.port_a), connect(pipe.port_b, right.port), connect(hot.port, pipe.heat_port)], t, [], []; systems = [left, right, pipe, hot])
    sys, sol = simulate(m, time)
    u(k) = sol[sys.pipe.h[1]][k] - sol[sys.pipe.p[1]][k] / sol[sys.pipe.rho[1]][k]
    n_steps = length(sol.t)
    @test sol[sys.pipe.p[1]][end] - 2.0e5 > 3.0e5
    @test sol[sys.pipe.rho[1]][end] ≈ sol[sys.pipe.rho[1]][1] rtol = 1.0e-7
    @test sol[sys.pipe.rho[1]][1] * π * 0.05^2 / 4 * 2 * (u(n_steps) - u(1)) ≈ heat * time rtol = 1.0e-4
end

@testset "standing water" begin
    # No flow: hydrostatic pressure, and the water takes the temperature of the wall
    @named m = PipeBetween(; m_flow = 0.0, T_wall = 320.0, n = 4, start = FixedStart(p = 2.0e5, T = 300.0), geometry = StraightPipe(diameter = 0.05, length = 2.0, height = 2.0))
    sys, sol = simulate(m, 2000.0)
    rho = density(water, 2.1e5, enthalpy(water, 2.1e5, 320.0))
    @test final(sol, sys.pipe.port_a.p) - 2.0e5 ≈ rho * 9.80665 * 2.0 rtol = 1.0e-4
    @test final(sol, sys.pipe.T[2]) ≈ 320 atol = 1.0e-3
    @test abs(final(sol, sys.pipe.m_flow[3])) < 1.0e-6
end

@testset "pressure along the pipe, set at a: $at_a, at b: $at_b, $n volumes" for (at_a, at_b) in ((true, false), (false, true), (false, false), (true, true)), n in (1, 2, 5)
    # Friction proportional to the flow, and a slope upwards: the pressure falls on a straight line that is known beforehand
    at_a && at_b && n == 1 && continue
    L, height, m_flow = 4.0, 2.0, 0.3
    fall = 1000.0 * 0.3 / 0.5 * L + 998.2 * 9.80665 * height # Pa from a to b
    option = (; medium = liquid, T = 300.0)
    a = at_a ? MassFlowSource(; name = :a, m_flow, option...) : PressureBoundary(; name = :a, p = 2.0e5 + fall, option...)
    b = at_b ? MassFlowSource(; name = :b, m_flow = -m_flow, option...) : PressureBoundary(; name = :b, p = 2.0e5, option...)
    dx = L / n
    x = [i == 1 && at_a ? 0.0 : i == n && at_b ? L : (i - 0.5) * dx for i in 1:n] # where the pressure of each volume is
    line = 2.0e5 .+ fall .* (1 .- x ./ L)
    # With the flow given at both ends only the start fixes the level, so start on the line
    start = at_a && at_b ? FixedStart(p = line, T = 300.0) : FixedStart(p = 2.0e5, T = 300.0)
    @named pipe = GenericPipe(; medium = liquid, geometry = StraightPipe(; diameter = 0.05, length = L, height), n, start, friction = LinearFriction(m_flow_nominal = 0.5, dp_nominal = 1000.0), pressure_at_a = at_a, pressure_at_b = at_b)
    @named m = System([connect(a.port, pipe.port_a), connect(pipe.port_b, b.port)], t, [], []; systems = [a, b, pipe])
    sys, sol = simulate(m, 1.0)
    @test [final(sol, sys.pipe.p[i]) for i in 1:n] ≈ line rtol = 1.0e-5
    @test final(sol, sys.pipe.m_flow[n + 1]) ≈ m_flow rtol = 1.0e-3
end
@test_throws ArgumentError GenericPipe(; name = :pipe, medium = liquid, geometry = shape, start = steady, pressure_at_b = true)

"A pipe that widens, for the segment between two volumes"
struct TwoDiameters <: TRANSFORM.Fluid.AbstractPipeGeometry end
function TRANSFORM.Fluid.pipe_geometry(::TwoDiameters, n; name)
    @parameters diameter[1:2] = [0.01, 0.02] area[1:2] = [1.0e-4, 3.0e-4] perimeter = 0.05 dlength = 1.0 dheight = 0.0 roughness = 0.0
    return System(Equation[], t, [], [diameter, area, perimeter, dlength, dheight, roughness]; name)
end
@testset "two diameters, flow $m_flow" for m_flow in (1.0e-3, -1.0e-3)
    # Laminar: 32 mu L v / D² of each metre
    thin = LinearLiquid(rho_ref = 1000.0)
    @named a = MassFlowSource(; medium = thin, m_flow, T = 293.15)
    @named b = MassFlowSource(; medium = thin, m_flow = -m_flow, T = 293.15)
    @named pipe = GenericPipe(; medium = thin, geometry = TwoDiameters(), n = 2, pressure_at_b = true, start = FixedStart(p = 1.0e5, T = 293.15))
    @named m = System([connect(a.port, pipe.port_a), connect(pipe.port_b, b.port)], t, [], []; systems = [a, b, pipe])
    sys, sol = simulate(m, 1.0)
    @test final(sol, sys.pipe.p[1]) - final(sol, sys.pipe.p[2]) ≈ 32 * 1.0e-3 * m_flow / 1000 * (1 / (1.0e-4 * 0.01^2) + 1 / (3.0e-4 * 0.02^2)) rtol = 1.0e-3
end

@testset "the fluid that enters comes from the right side" begin
    for (m_flow, T) in ((0.5, 290.0), (-0.5, 310.0))
        @named m = PipeBetween(; medium = liquid, m_flow, T_a = 290.0, T_b = 310.0, n = 3, start = FixedStart(p = 2.0e5, T = 300.0))
        sys, sol = simulate(m, 500.0)
        @test [final(sol, sys.pipe.T[i]) for i in 1:3] ≈ fill(T, 3) atol = 1.0e-3
    end
end

@testset "two streams mix" begin
    # 1 and 3 kg/s at 100 and 200 kJ/kg
    @named s1 = MassFlowSource(; medium = water, m_flow = 1.0, h = 1.0e5)
    @named s2 = MassFlowSource(; medium = water, m_flow = 3.0, h = 2.0e5)
    @named b = PressureBoundary(; medium = water, p = 2.0e5, T = 300.0)
    @named pipe = GenericPipe(; medium = water, geometry = shape, start = FixedStart(p = 2.0e5, T = 300.0))
    @named m = System([connect(s1.port, s2.port, pipe.port_a), connect(pipe.port_b, b.port)], t, [], []; systems = [s1, s2, b, pipe])
    sys, sol = simulate(m, 100.0)
    @test final(sol, sys.pipe.h[1]) ≈ 1.75e5 rtol = 1.0e-6
end

@testset "arrays of the wrong size are refused" begin
    @test_throws DimensionMismatch FixedHeatFlow(; name = :a, Q_flow = [0.0, 0.0, 1000.0], n = 2)
    @test_throws DimensionMismatch FixedTemperature(; name = :a, T = [300.0], n = 2)
    @test_throws DimensionMismatch GenericPipe(; name = :a, medium = water, geometry = shape, n = 3, start = FixedStart(p = 2.0e5, T = [300.0, 310.0]))
    wall(n_r, T) = CylinderWall(; name = :a, material = SS316(), r_inner = 0.01, thickness = 0.01, length = 1.0, n_r, n_z = 2, start = FixedStart(; T))
    @test_throws DimensionMismatch wall(2, [400.0, 300.0])
    @test_throws DimensionMismatch wall(1, [400.0; 300.0;;])
    sys, sol = simulate(wall(1, [400.0, 300.0]), 1.0e-3)
    @test [sol[sys.T[1, k]][1] for k in 1:2] == [400, 300]
end

@component function HeatedPipe(; name, m_flow, n_parallel = 1, T_outside = 400.0, start = FixedStart(p = 2.0e5, T = 300.0), start_wall = FixedStart(T = 300.0))
    n = 3
    @named source = MassFlowSource(; medium = water, m_flow, T = 300.0)
    @named sink = PressureBoundary(; medium = water, p = 2.0e5, T = 300.0)
    @named pipe = PipeWithWall(; medium = water, geometry = shape, material = SS316(), thickness = 0.005, n, n_r = 2, n_parallel, start, start_wall)
    @named outside = FixedTemperature(; T = T_outside, n)
    return System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(outside.port, pipe.heat_port)], t, [], []; name, systems = [source, sink, pipe, outside])
end

@testset "seven pipes are seven times one pipe" begin
    @named one = HeatedPipe(; m_flow = 0.5)
    @named seven = HeatedPipe(; m_flow = 3.5, n_parallel = 7)
    (sys1, sol1), (sys7, sol7) = simulate(one, 50.0), simulate(seven, 50.0)
    for x in (s -> s.pipe.pipe.T[3], s -> s.pipe.pipe.p[1], s -> s.pipe.wall.T[2, 2])
        @test final(sol7, x(sys7)) ≈ final(sol1, x(sys1)) rtol = 1.0e-6
    end
    @test final(sol7, sys7.pipe.heat_port.Q_flow[2]) ≈ 7final(sol1, sys1.pipe.heat_port.Q_flow[2]) rtol = 1.0e-5
end

@testset "steady start with 1 mg/s" begin
    # So little flow that a balance met only roughly would show. At 1e-8 the search promises 1e-10 kg/s and 1e-4 W, which is
    # 0.01 % of this flow and 0.02 K; at 1e-6 it may be 1 % and 2 K off, and how much depends on the processor.
    @named m = PipeBetween(; m_flow = 1.0e-6, T_a = 310.0, start = steady)
    sys, sol = simulate(m, 1.0; tol = 1.0e-8)
    @test sol[sys.pipe.T[1]][1] ≈ 310 atol = 0.05
    @test sol[sys.pipe.m_flow[2]][1] ≈ 1.0e-6 rtol = 1.0e-3
end

@testset "steady start, flow $m_flow" for m_flow in (0.5, -0.5, 0.005)
    # From a guess without any flow. The heat that enters the wall leaves with the water, and nothing changes.
    @named m = HeatedPipe(; m_flow, T_outside = 340.0, start = steady, start_wall = SteadyStart(T = 310.0))
    sys, sol = simulate(m, 10.0)
    outlet = m_flow > 0 ? sys.pipe.port_b : sys.pipe.port_a
    heat = sum(sol[sys.pipe.heat_port.Q_flow[i]][1] for i in 1:3)
    @test heat ≈ abs(m_flow) * (sol[outlet.h_outflow][1] - enthalpy(water, 2.0e5, 300.0)) rtol = 1.0e-4
    @test final(sol, sys.pipe.pipe.T[2]) ≈ sol[sys.pipe.pipe.T[2]][1] atol = 1.0e-4
end

@testset "parameters by their path, without compiling again" begin
    @named m = HeatedPipe(; m_flow = 0.5, start = steady, start_wall = SteadyStart(T = 350.0))
    sys = mtkcompile(m)
    prob = ODEProblem(sys, [], (0.0, 1.0))
    wider = remake(prob; p = [sys.pipe.pipe.geometry.diameter => 0.08, sys.pipe.wall.thickness => 0.01])
    @test wider.ps[sys.pipe.wall.r_inner] ≈ 0.04
    sol = solve(wider, FBDF(); initializealg = newton_start(), reltol = 1.0e-8, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    @test final(sol, sys.pipe.wall.r_inner) ≈ 0.04
    # Steady: the heat through the wall is what the water takes up
    heat = sum(final(sol, sys.pipe.heat_port.Q_flow[i]) for i in 1:3)
    @test heat ≈ 0.5 * (final(sol, sys.pipe.port_b.h_outflow) - enthalpy(water, 2.0e5, 300.0)) rtol = 1.0e-4
    @test sol[sys.pipe.pipe.T[3]][1] ≈ final(sol, sys.pipe.pipe.T[3]) atol = 1.0e-4
end

@testset "the inlet of a slow flow" begin
    oil = LinearLiquid(rho_ref = 1000.0, cp = 1000.0, mu = 0.01, lambda = 0.1) # Pr = 100
    law = Nusselt(f -> nusselt_laminar_pipe(f.Re, f.Pr, f.x / f.diameter))
    m_flow = 25 * 0.01 * π * 0.02 / 4 # Re = 25
    @named m = PipeBetween(; medium = oil, m_flow, T_wall = 350.0, n = 10, heat_transfer = law, start = FixedStart(p = 2.0e5, T = 300.0), geometry = StraightPipe(diameter = 0.02, length = 1.0))
    sys, sol = simulate(m, 1.0)
    @test final(sol, sys.pipe.alpha[1]) ≈ nusselt_laminar_pipe(25, 100, 0.05 / 0.02) * 0.1 / 0.02 rtol = 1.0e-6
end

@testset "a pipe at rest and flow that turns" begin
    # Heat transfer that depends on the distance from the inlet: with a jump at zero flow the pipe at rest never got on
    liquid = LinearLiquid(rho_ref = 1000.0, cp = 4000.0, beta_T = 2.0e-4, kappa_T = 5.0e-10)
    law = Nusselt(f -> nusselt_laminar_pipe(f.Re, f.Pr, f.x / f.diameter))
    for m_flow in (0, 0.001 * (1 - 2t)^3)
        @named pipe = GenericPipe(; medium = liquid, geometry = StraightPipe(diameter = 0.02, length = 1.0), n = 2, pressure_at_b = true, heat_transfer = law, start = FixedStart(p = 1.0e5, T = 293.15))
        @named a = MassFlowSource(; medium = liquid, m_flow, T = 293.15)
        @named b = PressureBoundary(; medium = liquid, p = 1.0e5, T = 293.15)
        @named wall = FixedTemperature(; T = 283.15, n = 2)
        sys, sol = simulate(System([connect(a.port, pipe.port_a), connect(pipe.port_b, b.port), connect(wall.port, pipe.heat_port)], t, [], []; systems = [a, b, pipe, wall], name = :m), 1.0)
        @test length(sol.t) < 1000
        m_flow === 0 && @test final(sol, sys.pipe.heat_port.Q_flow[1]) ≈ final(sol, sys.pipe.heat_port.Q_flow[2]) rtol = 1.0e-3 # both are as far from an end
    end
end
