"Flow of fluids through pipes: ports, boundaries, closures and pipes."
module Fluid

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using Symbolics: Symbolics, @register_symbolic
using ..Math, ..Media, ..Utilities
using ..Media: plain
using ..HeatAndMassTransfer: HeatPort, CylinderWall, nusselt_two_region, chen_boiling, konkov_dryout_quality,
    groeneveld_delorme_film, shah_condensation, condensing_wall

include("interfaces.jl")
include("BoundaryConditions/boundary_conditions.jl")
include("Geometry/pipes.jl")
include("PressureLoss/friction.jl")
include("PressureLoss/models.jl")
include("HeatTransfer/models.jl")
include("HeatTransfer/boiling.jl")
include("Volumes/balances.jl")
include("Volumes/MixingVolume.jl")
include("Valves/Valve.jl")
include("Machines/Pump.jl")
include("Pipes/GenericPipe.jl")
include("Pipes/PipeWithWall.jl")

end
