# The same two models in TRANSFORM, simulated with Dymola: TRANSFORM.Fluid.Pipes.Examples.GenericPipe_Tests.withWall and
# nParallel_FlowBoundary, results recorded in TRANSFORM-UnitTests (commit 3d13a6a7, tolerance 1e-4).
include("setup.jl")
using TRANSFORM.Media: Media, PlainReal, REGION1_T_PH

# The Modelica Standard Library takes the temperature from the backward equation of IAPWS-IF97, which is up to 25 mK away from
# the temperature that gives the enthalpy back. With this medium the same is done here, so that what is left of the
# difference is not that.
struct WaterBackward <: AbstractMedium end
Media.enthalpy(::WaterBackward, p::PlainReal, T::PlainReal) = enthalpy(Water(), p, T)
function Media.fluid_state(::WaterBackward, p::PlainReal, h::PlainReal)
    s = fluid_state(Water(), p, h)
    T = sum(n * (p / 1.0e6)^i * (h / 2.5e6 + 1)^j for (n, i, j) in REGION1_T_PH)
    return FluidState(T, s.rho, s.rho_p, s.rho_h, s.cp, s.mu, s.lambda)
end

@component function WithWall(; name, medium)
    @named source = MassFlowSource(; medium, m_flow = 0.05, T = 293.15)
    @named sink = PressureBoundary(; medium, p = 1.0e5, T = 323.15)
    @named pipe = PipeWithWall(; medium, geometry = StraightPipe(diameter = 0.1, length = 1.0), material = SS316(), thickness = 0.01, start = FixedStart(p = 1.0e5, T = 323.15))
    @named outside = FixedTemperature(; T = 293.15)
    return System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(outside.port, pipe.heat_port)], t, [], []; name, systems = [source, sink, pipe, outside])
end

@testset "withWall" begin
    times = [0.0, 5.0, 10.0, 20.0, 40.0, 60.0, 80.0, 100.0]
    T_fluid = [323.15979, 322.181519, 321.237244, 319.427887, 316.143463, 313.268768, 310.757843, 308.563995]
    T_wall = [298.149994, 297.310577, 296.633026, 295.579498, 294.366974, 293.829742, 293.599518, 293.494324]
    @named m = WithWall(; medium = WaterBackward())
    sys, sol = simulate(m, 100.0)
    @test sol(times, idxs = sys.pipe.pipe.T[1]).u ≈ T_fluid atol = 0.02 norm = x -> maximum(abs, x)
    @test sol(times, idxs = sys.pipe.wall.T[1, 1]).u ≈ T_wall atol = 0.06 norm = x -> maximum(abs, x)
    # and with the temperature that fits the enthalpy
    @named m = WithWall(; medium = Water())
    sys, sol = simulate(m, 100.0)
    @test sol(times, idxs = sys.pipe.pipe.T[1]).u ≈ T_fluid atol = 0.03 norm = x -> maximum(abs, x)
end

@component function Parallel(; name, n_parallel, medium = WaterBackward())
    n = 10
    @named source = MassFlowSource(; medium, m_flow = 1.0, h = 1.0e5)
    @named sink = PressureBoundary(; medium, p = 1.0e5, h = 1.0e5)
    @named pipe = GenericPipe(; medium, geometry = StraightPipe(diameter = 0.01, length = 1.0), heat_transfer = ConstantCoefficient(1000.0), start = SteadyStart(p = 1.5e5, T = 297.0), n, n_parallel)
    @named heat = FixedHeatFlow(; Q_flow = [i == 4 ? 1000.0 : 0.0 for i in 1:n], n)
    return System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(heat.port, pipe.heat_port)], t, [], []; name, systems = [source, sink, pipe, heat])
end

@testset "nParallel_FlowBoundary, $n_parallel pipes" for (n_parallel, T_wall, loss) in ((1, 615.513123, 210841.562), (10, 329.064484, 2635.312))
    @named m = Parallel(; n_parallel)
    sys, sol = simulate(m, 1.0)
    @test final(sol, sys.pipe.heat_port.T[4]) ≈ T_wall atol = 0.002
    @test final(sol, sys.pipe.port_b.h_outflow) ≈ 101000 atol = 0.01
    @test final(sol, sys.pipe.p[1]) - 1.0e5 ≈ loss rtol = 2.0e-4
end
