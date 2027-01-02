"Flow of fluids through pipes: ports, boundaries, closures and pipes."
module Fluid

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D, ImperativeAffect, SymbolicContinuousCallback, SymbolicDiscreteCallback
using ModelingToolkit.SciMLBase: set_proposed_dt!, NoInit, derivative_discontinuity!
using Symbolics: Symbolics, @register_symbolic
using ..Math, ..Media, ..Utilities
using ..Math: plain, solve_rising
using ModelingToolkitStandardLibrary.Mechanical.Rotational: Flange
using ..HeatAndMassTransfer: HeatPort, MolePort, CylinderWall, nusselt_two_region, groeneveld_critical_flux, chen_boiling, konkov_dryout_quality,
    groeneveld_delorme_film, shah_condensation, condensing_wall

include("interfaces.jl")
include("BoundaryConditions/boundary_conditions.jl")
include("Geometry/pipes.jl")
include("Geometry/sections.jl")
include("Geometry/vessels.jl")
include("Geometry/Shell.jl")
include("Geometry/Rods.jl")
include("PressureLoss/friction.jl")
include("PressureLoss/models.jl")
include("HeatTransfer/models.jl")
include("HeatTransfer/boiling.jl")
include("HeatTransfer/baffled_shell.jl")
include("HeatTransfer/mass_transfer.jl")
include("Volumes/balances.jl")
include("Volumes/MixingVolume.jl")
include("Volumes/Tank.jl")
include("Volumes/vessel_ports.jl")
include("Volumes/EquilibriumVessel.jl")
include("Volumes/TwoRegionVessel.jl")
include("Volumes/IdealCondenser.jl")
include("Valves/Valve.jl")
include("FittingsAndResistances/losses.jl")
include("FittingsAndResistances/Fitting.jl")
include("FittingsAndResistances/tees.jl")
include("FittingsAndResistances/TraceSeparator.jl")
include("Sensors/FluidSensor.jl")
include("Machines/Pump.jl")
include("Machines/PumpMap.jl")
include("Machines/Turbine.jl")
include("Pipes/slip.jl")
include("Pipes/GenericPipe.jl")
include("Pipes/PipeWithWall.jl")
include("Pipes/PlugFlowPipe.jl")

end
