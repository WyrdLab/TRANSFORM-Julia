# All tests, or those named: `julia --project=test test/runtests.jl media pipe`
using Test
files = isempty(ARGS) ? ["media", "friction", "conduction", "pipe", "boiling", "boiling_heat", "traces", "volumes", "valves", "fittings", "sensors", "pumps", "shaft", "loop", "heat_exchangers", "dymola", "guide"] : ARGS
@testset "$f" for f in files
    include("$f.jl")
end
