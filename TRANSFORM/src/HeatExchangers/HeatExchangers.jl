"Two fluids that exchange heat."
module HeatExchangers

using ModelingToolkit
using ModelingToolkit: t_nounits as t
using Symbolics: @register_symbolic
using ..Utilities, ..Media, ..HeatAndMassTransfer, ..Fluid
using ..Media: plain
using ..Fluid: Fluid, AbstractPipeGeometry, LinearFriction, passes_through

include("sizing.jl")
include("SimpleHX.jl")
include("HeatExchanger.jl")
include("PlateHX.jl")
include("EffectivenessHX.jl")

end
