# All tests, or those named: `julia --project=test test/runtests.jl media pipe`
using Test
<<<<<<< HEAD
files = isempty(ARGS) ? ["media", "friction", "conduction", "pipe", "boiling", "boiling_heat", "traces", "volumes", "valves", "fittings", "sensors", "pumps", "shaft", "turbine", "loop", "heat_exchangers", "heat_exchangers_detailed", "heat_exchangers_steady", "controls", "switches", "signals", "kinetics", "fuel", "core", "dymola", "guide"] : ARGS
=======
files = isempty(ARGS) ? ["media", "liquids", "solids", "friction", "conduction", "pipe", "boiling", "boiling_heat", "traces", "volumes", "valves", "fittings", "sensors", "pumps", "shaft", "turbine", "loop", "heat_exchangers", "heat_exchangers_detailed", "heat_exchangers_steady", "kinetics", "fuel", "core", "dymola", "guide"] : ARGS
>>>>>>> media
@testset "$f" for f in files
    include("$f.jl")
end
