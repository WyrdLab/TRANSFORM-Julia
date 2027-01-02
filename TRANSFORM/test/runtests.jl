# All tests, or those named: `julia --project=test test/runtests.jl media pipe`
using Test
files = isempty(ARGS) ? ["media", "liquids", "solids", "friction", "conduction", "conduction_cells", "resistances", "correlations", "pipe", "pipe_options", "boiling", "boiling_heat", "traces", "separators", "volumes", "tanks", "vessels", "valves", "fittings", "pressure_losses", "sensors", "pumps", "pump_maps", "shaft", "turbine", "loop", "heat_exchangers", "heat_exchangers_detailed", "heat_exchangers_steady", "plate_exchangers", "controls", "switches", "signals", "kinetics", "flowing_fuel", "fuel", "core", "dymola", "guide"] : ARGS
# Each file in a module of its own, so that a name in one does not clash with a name in another
@testset "$f" for f in files
    own = Module(Symbol(:test_, f))
    Core.eval(own, :(include(path) = Base.include($own, joinpath($(@__DIR__), path))))
    Base.include(own, joinpath(@__DIR__, "$f.jl"))
end
