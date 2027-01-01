# How long a heated pipe with a wall takes, by number of volumes:
#   julia --project=test benchmark/pipe.jl 10 100
# Start it anew for each number to see what a first run costs; a second run in the same session needs no compiling.
using TRANSFORM, ModelingToolkit, OrdinaryDiffEqBDF, SciMLBase
using ModelingToolkit: t_nounits as t

@component function HeatedPipe(; name, n)
    medium = Water()
    @named source = MassFlowSource(; medium, m_flow = 0.05 + 0.05 * sin(t / 10), T = 293.15)
    @named sink = PressureBoundary(; medium, p = 1.0e5, T = 323.15)
    @named pipe = PipeWithWall(;
        medium, geometry = StraightPipe(diameter = 0.05, length = 0.1n), material = SS316(), thickness = 0.01,
        start = FixedStart(p = 1.0e5, T = 323.15), n
    )
    @named outside = FixedTemperature(; T = 293.15, n)
    return System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(outside.port, pipe.heat_port)], t, [], []; name, systems = [source, sink, pipe, outside])
end

function measure(n)
    build = @elapsed @named model = HeatedPipe(; n)
    compile = @elapsed sys = mtkcompile(model)
    problem = @elapsed prob = ODEProblem(sys, [], (0.0, 100.0); sparse = true, sparsity = true)
    run() = solve(prob, FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
    first_run = @elapsed sol = run()
    second_run = minimum(@elapsed(run()) for _ in 1:3)
    @assert SciMLBase.successful_retcode(sol)
    return (; volumes = n, states = length(unknowns(sys)), model = build + compile, problem, first_run, second_run, steps = length(sol.t))
end

measure(2) # compiles the tools themselves
for n in parse.(Int, ARGS)
    println(map(x -> x isa Float64 ? round(x; sigdigits = 3) : x, measure(n)))
end
