# All tests, or those named: `julia --project=test test/runtests.jl media pipe`
using Test
files = isempty(ARGS) ? ["media", "liquids", "solids", "friction", "conduction", "conduction_cells", "resistances", "correlations", "pipe", "boiling", "boiling_heat", "traces", "volumes", "tanks", "vessels", "valves", "fittings", "pressure_losses", "sensors", "pumps", "pump_maps", "shaft", "turbine", "loop", "heat_exchangers", "heat_exchangers_detailed", "heat_exchangers_steady", "plate_exchangers", "controls", "switches", "signals", "kinetics", "fuel", "core", "dymola", "guide"] : ARGS
@testset "$f" for f in files
    include("$f.jl")
end
