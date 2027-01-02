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
include("Nuclear/Nuclear.jl")
include("Electrical/Electrical.jl")
include("Controls/Controls.jl")
include("Signals/Signals.jl")

using .Math: Math, ease, ease_sine, ease_power, ease_circle, ease_back, ease_expo, ease_elastic, ease_elastic_slow, smooth_max, smooth_min, Table
using .Utilities: Utilities, FixedStart, SteadyStart, newton_start, Input
@reexport using .Media, .HeatAndMassTransfer, .Fluid, .HeatExchangers, .Nuclear, .Electrical, .Controls, .Signals
export FixedStart, SteadyStart, newton_start, Input
export smooth_max, smooth_min, Table, ease, ease_sine, ease_power, ease_circle, ease_back, ease_expo, ease_elastic, ease_elastic_slow

end
