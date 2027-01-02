"""
Fluids and solids.

A medium is a plain Julia value, for example `Water()`. Components take it as the keyword `medium` and call the
property functions of `interface.jl` with it, so a new medium is a new type with methods for those functions.
"""
module Media

using StaticArrays: StaticArrays, FieldVector, Size
using Symbolics: @register_symbolic, @register_array_symbolic
using ForwardDiff: ForwardDiff

include("interface.jl")
include("Liquids/LinearLiquid.jl")
include("Gases/IdealGas.jl")
include("Water/region1.jl")
include("Water/region2.jl")
include("Water/transport.jl")
include("Water/Water.jl")
include("WithTraces.jl")
include("Solids/Solids.jl")

end
