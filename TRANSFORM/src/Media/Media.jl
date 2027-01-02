"""
Fluids and solids.

A medium is a plain Julia value, for example `Water()`. Components take it as the keyword `medium` and call the
property functions of `interface.jl` with it, so a new medium is a new type with methods for those functions.
"""
module Media

using StaticArrays: StaticArrays, FieldVector, Size, SVector
using Symbolics: @register_symbolic, @register_derivative, @register_array_symbolic
using ..Math: plain, cubic_hermite, splice_tanh, smooth_slopes
using ForwardDiff: ForwardDiff

include("interface.jl")
include("Liquids/LinearLiquid.jl")
include("Liquids/Liquid.jl")
include("Gases/IdealGas.jl")
include("Water/region1.jl")
include("Water/region2.jl")
include("Water/transport.jl")
include("Water/Water.jl")
include("CoolPropFluid.jl")
include("solubility.jl")
include("WithTraces.jl")
include("Solids/Solids.jl")
include("Solids/Materials.jl")

end
