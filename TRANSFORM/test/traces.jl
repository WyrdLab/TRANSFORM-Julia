include("setup.jl")

@testset "a step through a pipe, by hand and as in Dymola" begin
    # TRANSFORMTest.Fluid.TraceSubstances.Trace_Step_Pipe. Five well mixed volumes in a row have an exact answer. The second
    # substance has the opposite step and another size.
    n, C_in, C_0 = 5, 1.0e-6, 0.25e-6
    medium = WithTraces(Water(); tritium = 1.0e-6, boron = 1.0e3)
    @named source = MassFlowSource(; medium, m_flow = 1.0, T = 320.0, C = [C_in, 0.0])
    @named pipe = GenericPipe(; medium, geometry = StraightPipe(diameter = 0.05, length = 10.0), n, start = FixedStart(p = 1.0e5, T = 320.0, C = [C_0, 2.0e3]))
    @named sink = PressureBoundary(; medium, p = 1.0e5, T = 320.0)
    @named m = System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port)], t, [], []; systems = [source, pipe, sink])
    sys, sol = simulate(m, 60.0)
    left(u) = exp(-u) * sum(u^k / factorial(k) for k in 0:4)
    for (time, dymola) in ((6.0, 0.265551299), (12.0, 0.399853647), (30.0, 0.912434042), (60.0, 0.99953723))
        u = time / (final(sol, sys.pipe.rho[5]) * pi / 4 * 0.05^2 * 2)
        tritium, boron = sol(time; idxs = [sys.pipe.C[5, 1], sys.pipe.C[5, 2]])
        @test tritium / C_in ≈ 1 - 0.75left(u) atol = 1.0e-6
        @test tritium / C_in ≈ dymola atol = 5.0e-6
        @test boron / 2.0e3 ≈ left(u) atol = 1.0e-6
    end
end

@testset "what flows in stays or flows out" begin
    # Water that boils while the flow stops and turns around, with a concentration that varies. The flows into the pipe are
    # summed up beside it and compared with what is in it.
    medium = WithTraces(Water(); boron = 1.0e-3)
    for n in (1, 3)
        geometry = StraightPipe(diameter = 0.03, length = 20.0)
        C = n == 1 ? 1.0e-3 : reshape([1.0e-3, 2.0e-3, 4.0e-3], 3, 1)
        @named source = MassFlowSource(; medium, m_flow = 2cos(t / 20), h = 1.2e6, C = 1.0e-3 * (1 + sin(t / 5)))
        @named pipe = GenericPipe(; medium, geometry, n, heat_transfer = ConstantCoefficient(3000.0), start = FixedStart(; p = 7.0e6, h = 1.2e6, C), n_parallel = 2)
        @named sink = PressureBoundary(; medium, p = 7.0e6, h = 1.2e6, C = 5.0e-3)
        @named heat = FixedHeatFlow(; Q_flow = 1.0e5 / n, n)
        @variables entered(t) = 0
        flow(port, C_outside, C) = port.m_flow * ifelse(port.m_flow > 0, C_outside, C)
        eqs = [
            connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(heat.port, pipe.heat_port),
            D(entered) ~ 1000 * (flow(pipe.port_a, 1.0e-3 * (1 + sin(t / 5)), pipe.C[1, 1]) + flow(pipe.port_b, 5.0e-3, pipe.C[n, 1])),
        ]
        @named m = System(eqs, t, [entered], []; systems = [source, pipe, sink, heat])
        sys, sol = simulate(m, 100.0)
        held = 2 * 1000 * sum(sol[sys.pipe.rho[i]] .* sol[sys.pipe.C[i, 1]] for i in 1:n) * pi / 4 * 0.03^2 * 20 / n
        @test minimum(sol[sys.pipe.m_flow[n + 1]]) < 0 < maximum(sol[sys.pipe.m_flow[n + 1]])
        @test maximum(sol[sys.pipe.h[n]]) > 1.3e6 # it boils
        @test held .- held[1] ≈ sol[sys.entered] atol = 1.0e-4 * maximum(held)
        @test [sol[sys.pipe.C[i, 1]][1] for i in 1:n] == vec(C isa Number ? [C] : C)
        @test all(>(0), reduce(vcat, sol[sys.pipe.C[i, 1]] for i in 1:n))
    end
end

@testset "a tiny amount alone, and substances in another order" begin
    # Without the usual size the solver's tolerance hides 1e-12
    names = (WithTraces(Water(); tritium = 1.0e-12, boron = 1.0e-3), WithTraces(Water(); boron = 1.0e-3, tritium = 1.0e-12))
    @named source = MassFlowSource(; medium = names[1], m_flow = 1.0, h = 1.0e5, C = [1.0e-12, 0.0])
    @named volume = MixingVolume(; medium = names[2], V = 0.001, start = FixedStart(p = 1.0e5, h = 1.0e5))
    @named sink = MassFlowSource(; medium = names[2], m_flow = -1.0, h = 1.0e5)
    @named m = System([connect(source.port, volume.port_1), connect(volume.port_2, sink.port)], t, [], []; systems = [source, volume, sink])
    sys, sol = simulate(m, 20.0)
    @test sol(1.0; idxs = sys.volume.C[2]) ≈ 1.0e-12 * (1 - exp(-1 / (0.001 * sol[sys.volume.rho][1]))) rtol = 1.0e-4
    @test sol[sys.volume.C[1]] == zeros(length(sol.t))
    @named other = MassFlowSource(; medium = WithTraces(Water(); lithium = 1.0e-3, tritium = 1.0e-12), m_flow = -1.0, h = 1.0e5)
    @named wrong = System([connect(volume.port_1, other.port)], t, [], []; systems = [volume, other])
    @test_throws "Different types of connectors" mtkcompile(wrong)
end

@testset "traces in the other starts and components" begin
    medium = WithTraces(Water(); a = 1.0e-6, b = 1.0)
    pipe_with(start; C = [2.0e-6, 3.0]) = begin
        @named source = MassFlowSource(; medium, m_flow = 0.5, T = 320.0, C)
        @named pipe = PipeWithWall(; medium, geometry = StraightPipe(diameter = 0.02, length = 1.0), material = SS316(), thickness = 0.002, n = 2, start, start_wall = SteadyStart(T = 310.0))
        @named sink = PressureBoundary(; medium, p = 1.0e5, T = 300.0)
        @named outside = FixedTemperature(; T = 320.0, n = 2)
        @named m = System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(outside.port, pipe.heat_port)], t, [], []; systems = [source, pipe, sink, outside])
    end
    sys, sol = simulate(pipe_with(SteadyStart(p = 1.0e5, T = 310.0, C = [2.0e-6, 3.0])), 10.0)
    @test sol[sys.pipe.pipe.T[2]] ≈ fill(final(sol, sys.pipe.pipe.T[2]), length(sol.t)) atol = 1.0e-3
    for i in 1:2
        @test sol[sys.pipe.pipe.C[i, 1]] ≈ fill(2.0e-6, length(sol.t)) rtol = 1.0e-6
        @test sol[sys.pipe.pipe.C[i, 2]] ≈ fill(3.0, length(sol.t)) rtol = 1.0e-6
    end
    sys, sol = simulate(pipe_with(SteadyStart(p = 1.0e5, T = 310.0)), 30.0; changes = [mtkcompile(pipe_with(SteadyStart(p = 1.0e5, T = 310.0))).source.C => [0.0, 1.0]])
    @test final(sol, sys.pipe.pipe.C[2, 1]) == 0
    @test final(sol, sys.pipe.pipe.C[2, 2]) ≈ 1 rtol = 1.0e-6

    @test_throws ArgumentError WithTraces(Water())
    @test_throws ArgumentError WithTraces(Water(); a = 0)
    @test_throws DimensionMismatch pipe_with(FixedStart(p = 1.0e5, T = 320.0); C = [1.0, 2.0, 3.0])
end
