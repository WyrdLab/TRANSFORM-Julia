"""
TRANSFORM in Julia: components for thermal-hydraulic systems, built on ModelingToolkit. See `docs/guide.md`.
"""
module TRANSFORM

using Reexport: @reexport

include("Math/Math.jl")
include("Utilities/Utilities.jl")
include("Media/Media.jl")
include("HeatAndMassTransfer/HeatAndMassTransfer.jl")
include("Fluid/Fluid.jl")
include("HeatExchangers/HeatExchangers.jl")

using .Math: Math
using .Utilities: Utilities, FixedStart, SteadyStart
@reexport using .Media, .HeatAndMassTransfer, .Fluid, .HeatExchangers
export FixedStart, SteadyStart

end
