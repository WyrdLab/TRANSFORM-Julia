"Heat conduction and convection, and the heat port."
module HeatAndMassTransfer

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using Symbolics: @register_symbolic
using ForwardDiff: ForwardDiff
using SpecialFunctions: besselix, besselkx
using ..Math, ..Media, ..Utilities

include("interfaces.jl")
include("boundary_conditions.jl")
include("DiscretizedModels/solids.jl")
include("Resistances/HeatConductance.jl")
include("Resistances/fins.jl")
include("Volumes/HeatCapacitor.jl")
include("Correlations/internal_flow.jl")
include("Correlations/two_phase.jl")
include("DiscretizedModels/CylinderWall.jl")
include("DiscretizedModels/Conduction.jl")

end
