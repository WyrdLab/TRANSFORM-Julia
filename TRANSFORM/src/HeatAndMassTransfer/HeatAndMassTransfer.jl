"Heat conduction and convection, and the heat port."
module HeatAndMassTransfer

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using Symbolics: @register_symbolic
using ..Math, ..Media, ..Utilities

include("interfaces.jl")
include("boundary_conditions.jl")
include("Volumes/HeatCapacitor.jl")
include("Correlations/internal_flow.jl")
include("DiscretizedModels/CylinderWall.jl")

end
