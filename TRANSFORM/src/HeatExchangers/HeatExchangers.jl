"Two fluids that exchange heat."
module HeatExchangers

using ModelingToolkit
using ModelingToolkit: t_nounits as t
using ..Utilities, ..HeatAndMassTransfer, ..Fluid
using ..Fluid: Fluid, AbstractPipeGeometry, LinearFriction

include("SimpleHX.jl")

end
