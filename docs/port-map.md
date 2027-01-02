# Port map

One row for each class of TRANSFORM (commit `ebe12139`) in the parts that are to be ported. Not listed: `Examples`, `Icons`, `PeriodicTable`, `Units` and `Obsolete`, which are left out, packages, and the materials in `Media`, which are packages in Modelica.

1287 classes: 616 ported, 463 replaced, 208 left out, 0 not yet.

Materials ported, by the name of their package in `Media`. Solids: all with the same name, except `UO2`, `ZrNb_E125` as `ZrNb`, `Helium` as `HeliumGap`, `Hastelloy_N_Haynes` as `HastelloyN`, `Copper.OFHC_RRR200` as `Copper`, `FiberGlassGeneric` as `FiberGlass`, `Graphite_0` to `Graphite_4` as `Graphite(fluence = ...)`, `Sodium` as `SodiumSolid`, `Lambda_fT_d_7763_cp_fT` as `GenericSolid`; those with constant values as `ConstantSolid`. Fluids: see `Liquid` and the liquids below it in `Liquids/Liquid.jl`, each with the TRANSFORM name in its description; carbon dioxide, helium, hydrogen, nitrogen and R134a as `CoolPropFluid`; `HeXe` as `HeliumXenon`; trace substances as `WithTraces`; water, also `LinearWaterHot` and `Water_ph`, as `Water`, up to 1073.15 K and except near the critical point. New here: `HeatCapacitor` (in place of the one in the Modelica Standard Library), `LinearLiquid`, `ConstantSolid`, `LinearFriction`.

## Dymola results that are missing

To be recorded when a license is free:

- `GenericPipe_Tests.withWall` at tolerance 1e-8, to tell the solver's error (1e-4 in the record) from a difference in the models.
- The same pipe with 10, 100 and 1,000 volumes, with translation and run time.
- A pipe with a wall whose flow turns around and stops, and a boiling one.

## Fluid

| Class | Here |
|:--|:--|
| `System` | left out: gravity is `g_n` of each component, and starts are given where they belong |
| `SystemTF` | left out: gravity is `g_n` of each component, and starts are given where they belong |
| `TemporaryBlock_Fluid` | left out: connect the two ports directly until you choose |
| `BoundaryConditions.Boundary_pT` | ported as `PressureBoundary` |
| `BoundaryConditions.Boundary_ph` | ported as `PressureBoundary` |
| `BoundaryConditions.Boundary_px` | replaced by `PressureBoundary(; p, h)` with `h` from `saturation_state(medium, p)` |
| `BoundaryConditions.FixedBoundary` | replaced by `PressureBoundary` |
| `BoundaryConditions.MassFlowSource_T` | ported as `MassFlowSource` |
| `BoundaryConditions.MassFlowSource_h` | ported as `MassFlowSource` |
| `BoundaryConditions.MassFlowSource_x` | replaced by `MassFlowSource(; m_flow, h)` with `h` from `saturation_state(medium, p)` |
| `BoundaryConditions.BaseClasses.PartialFlowSource` | left out: `PressureBoundary` and `MassFlowSource` share functions, not a base class |
| `BoundaryConditions.BaseClasses.PartialSource` | left out: `PressureBoundary` and `MassFlowSource` share functions, not a base class |
| `ClosureRelations.FluidConduction.Models.DistributedVolume_1D.Conduction` | ported as `GenericPipe(; axial_conduction)` |
| `ClosureRelations.FluidConduction.Models.DistributedVolume_1D.None` | left out: `axial_conduction` of `GenericPipe` is off unless set |
| `ClosureRelations.FluidConduction.Models.DistributedVolume_1D.PartialFluidConduction` | left out: `axial_conduction` of `GenericPipe` is off unless set |
| `ClosureRelations.Geometry.Functions.channels_WireWrappedRodBundle` | ported as `wire_wrap_channels` |
| `ClosureRelations.Geometry.Functions.coveredFraction_round` | ported as `covered_fraction` |
| `ClosureRelations.Geometry.Functions.coveredFraction_round_der` | left out: derivatives are found automatically |
| `ClosureRelations.Geometry.Functions.crossArea_BaffleGaps` | ported in `baffle_areas` |
| `ClosureRelations.Geometry.Functions.crossArea_BaffleWindow` | ported in `baffle_areas` |
| `ClosureRelations.Geometry.Functions.crossArea_TubeBundle` | ported in `baffle_areas` |
| `ClosureRelations.Geometry.Functions.gap_TubeRow` | ported in `baffle_areas` |
| `ClosureRelations.Geometry.Models.BaffledShell_Sizes` | ported as `BaffledShell` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.GenericAnnulus` | ported as `FlowChannel(CrossSection(:annulus; ...))` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.GenericDuct` | ported as `FlowChannel(CrossSection(:duct; ...))` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.GenericPipe` | ported as `FlowChannel`, with a vector for what changes along the pipe |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.ShellSide_STHX` | ported as `Shell` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.StandardPipe` | ported as `standard_pipe(size, schedule)` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightAnnulus` | ported as `FlowChannel(CrossSection(:annulus; ...))` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightDuct` | ported as `FlowChannel(CrossSection(:duct; ...))` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightPipe` | ported as `StraightPipe` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.HeatExchanger.CompactPlateHX` | ported as `plate_channels` for a `PlateHX` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.HeatExchanger.ConcentricTubeHX` | ported as `Shell` with one tube |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.HeatExchanger.GenericHX` | replaced by `PlateHX` or `HeatExchanger`; a `FlowChannel` may have a value for each volume, the wall has one size |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.HeatExchanger.PrintedCircuitHX` | ported as `printed_channels` for a `PlateHX` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.HeatExchanger.ShellAndTubeHX` | ported as `Shell` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.HeatExchanger.StraightPipeHX` | ported as `Shell` with an `area`; the tubes are a `StraightPipe` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.Pipe_Wall.GenericPipe` | ported as `PipeWithWall` with one value or a tuple for `material` and `thickness` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.Pipe_Wall.PartialPipeWithWall` | left out: the layers of `PipeWithWall` are not part of the geometry |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.Pipe_Wall.StandardPipe` | ported as `PipeWithWall` with one value or a tuple for `material` and `thickness` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.Pipe_Wall.StraightPipe` | ported as `StraightPipe`; the wall thickness is a keyword of `PipeWithWall` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.Pipe_Wallx2.GenericPipe` | ported as `PipeWithWall` with one value or a tuple for `material` and `thickness`; sections that differ are a pipe each, and for a contact resistance join `GenericPipe`, `CylinderWall` and `HeatConductance` |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.Pipe_Wallx2.PartialPipeWithWall` | left out: the layers of `PipeWithWall` are not part of the geometry |
| `ClosureRelations.Geometry.Models.DistributedVolume_1D.Pipe_Wallx2.StraightPipe` | ported as `PipeWithWall` with one value or a tuple for `material` and `thickness` |
| `ClosureRelations.Geometry.Models.LumpedVolume.Annulus` | replaced by the number `V` of `MixingVolume` |
| `ClosureRelations.Geometry.Models.LumpedVolume.Cylinder` | replaced by the number `V` of `MixingVolume` |
| `ClosureRelations.Geometry.Models.LumpedVolume.Cylinder_specifyDiameter` | replaced by the number `V` of `MixingVolume` |
| `ClosureRelations.Geometry.Models.LumpedVolume.GenericVolume` | replaced by the number `V` of `MixingVolume` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.Annulus` | ported as `CrossSection` in `PipeLoss(; section, ...)` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.Circle` | ported as `CrossSection` in `PipeLoss(; section, ...)` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.CircleSector` | ported as `CrossSection` in `PipeLoss(; section, ...)` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.Ellipse` | ported as `CrossSection` in `PipeLoss(; section, ...)` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.Generic` | replaced by the `diameter` or `section` of `PipeLoss` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.PartialGeometry` | replaced by the `diameter` or `section` of `PipeLoss` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.Rectangle` | ported as `CrossSection` in `PipeLoss(; section, ...)` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.Trapezoid` | ported as `CrossSection` in `PipeLoss(; section, ...)` |
| `ClosureRelations.Geometry.Models.PipeLossResistance.Triangle` | ported as `CrossSection` in `PipeLoss(; section, ...)` |
| `ClosureRelations.Geometry.Models.TwoVolume_withLevel.Cylinder` | ported as `UprightCylinder` and `LyingCylinder` |
| `ClosureRelations.Geometry.Models.TwoVolume_withLevel.GenericVolume` | ported as `VesselShape`; a new shape defines `at_level`, `vessel_height` and `ceiling` |
| `ClosureRelations.Geometry.Models.TwoVolume_withLevel.withInternals.Cylinder_wInternalPipe` | replaced by the `V_inside` of a `VesselShape` and a bundle of `CylinderWall` and `GenericPipe` |
| `ClosureRelations.Geometry.Models.TwoVolume_withLevel.withInternals.PartialInternal` | replaced by the `V_inside` of a `VesselShape` |
| `ClosureRelations.Geometry.Models.TwoVolume_withLevel.withInternals.PartialWithInternals` | replaced by the `V_inside` of a `VesselShape` |
| `ClosureRelations.Geometry.Models.Volume_withLevel.AreaTable` | ported as `TankShape` |
| `ClosureRelations.Geometry.Models.Volume_withLevel.Cylinder` | ported as `UprightCylinder` and `LyingCylinder` |
| `ClosureRelations.Geometry.Models.Volume_withLevel.Cylinder_hemisphericalHeads` | ported as `Drum(; diameter, height)` |
| `ClosureRelations.Geometry.Models.Volume_withLevel.GenericVolume` | ported as `VesselShape`; a new shape defines `at_level`, `vessel_height` and `ceiling` |
| `ClosureRelations.Geometry.Records.BaffledShell` | ported as `BaffledShell` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.Alphas` | ported as `ConstantCoefficient` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.Alphas_TwoPhase_3Region` | ported as `BoilingTube`, which is the one with five regions |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.Alphas_TwoPhase_5Region` | ported as `BoilingTube` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.FlowAcrossTubeBundles_Grimison` | replaced by `Nusselt` with `nusselt_grimison` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.Ideal` | ported as `IdealHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.Nus` | ported as `Nusselt` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.Nus_SinglePhase_2Region` | ported as `TwoRegionNusselt` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.PartialHeatTransfer_setQ_flows` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.PartialHeatTransfer_setT` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.PartialIdeal` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.PartialSinglePhase` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D.PartialTwoPhase` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Alphas` | ported as `ConstantCoefficient` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Alphas_TwoPhase_3Region` | ported as `BoilingTube`, which is the one with five regions |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Alphas_TwoPhase_3Region_CHFtransition` | ported as `BoilingTube(critical_flux = 1)` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Alphas_TwoPhase_4Region` | ported as `BoilingTube`, which is the one with five regions |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Alphas_TwoPhase_5Region` | ported as `BoilingTube` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaffledShell_BellDelaware` | ported as `BaffledShell`, for `friction` and `heat_transfer` together |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.FlowAcrossFinnedTubeBundles_BriggsYoung` | replaced by `Nusselt` with `nusselt_briggs_young`, times `(fin_efficiency(...) * A_fin + A_tube) / A_bare`, the surfaces of the fins, of the tube between them and of a tube without fins, which the model holds and the correlation does not |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.FlowAcrossTubeBundles_Grimison` | replaced by `Nusselt` with `nusselt_grimison` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Ideal` | ported as `IdealHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Nus` | ported as `Nusselt` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Nus_DittusBoelter_Simple` | replaced by `Nusselt` with `nusselt_dittus_boelter` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Nus_McCartyWolf_Simple` | replaced by `Nusselt` with `nusselt_mccarthy_wolf`, which has the factor 1.06 of the function and not of this model: 6 % more |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Nus_SinglePhase_2Region` | ported as `TwoRegionNusselt` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Nus_SinglePhase_2Region_modelBased` | replaced by `Nusselt` with `laminar_turbulent` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialHeatTransfer_setQ_flows` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialHeatTransfer_setT` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialIdeal` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialSinglePhase` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialSinglePhase_modelBased` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialTwoPhase` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_DittusBoelter` | replaced by `Nusselt` with `nusselt_dittus_boelter` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_Gnielinski` | ported as `nusselt_gnielinski` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_Laminar` | replaced by a number in `Nusselt` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_LiquidMetal_Borishanskii` | replaced by `Nusselt` with `nusselt_borishanskii` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_LiquidMetal_FFTF` | replaced by `Nusselt` with `nusselt_kazimi_carelli` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_LiquidMetal_GraberRieger` | replaced by `Nusselt` with `nusselt_graber_rieger` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_LiquidMetal_modifiedSchad` | replaced by `Nusselt` with `nusselt_schad` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_McCarthyWolf` | replaced by `Nusselt` with `nusselt_mccarthy_wolf`, which has the factor 1.06 of the function and not of this model: 6 % more |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_PowerLaw` | replaced by `Nusselt(f -> a * f.Re^b * f.Pr^c)` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.Nu_SiederTate` | replaced by `Nusselt` with `nusselt_sieder_tate` |
| `ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.BaseClasses.SinglePhase.PartialHeatTransferCorrelation` | replaced by any function in `Nusselt` |
| `ClosureRelations.HeatTransfer.Models.Lumped.Alphas` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.Ideal` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.Nus` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.Nus_SinglePhase_2Region` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.PartialHeatTransfer_setQ_flows` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.PartialHeatTransfer_setT` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.PartialIdeal` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.PartialSinglePhase` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.PartialTwoPhase` | replaced by a `HeatConductance` at the `heat_port` of the volume, its `UA` a number or from `convection` |
| `ClosureRelations.HeatTransfer.Models.Lumped.PhaseInterface.Alphas` | ported as `SurfaceExchange(; heat, at_boiling_point = false)` |
| `ClosureRelations.HeatTransfer.Models.Lumped.PhaseInterface.PartialPhaseInterface` | left out: a law is a value with a method, see ADR 3 |
| `ClosureRelations.InternalTraceGeneration.Models.DistributedVolume_Trace_1D.GenericTraceGeneration` | ported as `GenericPipe(; trace_gen)` |
| `ClosureRelations.InternalTraceGeneration.Models.DistributedVolume_Trace_1D.PartialInternalTraceGeneration` | left out: `trace_gen` takes any function |
| `ClosureRelations.InternalTraceGeneration.Models.DistributedVolume_Trace_1D.VolumetricTraceGeneration` | ported as `GenericPipe(; trace_gen)` |
| `ClosureRelations.InternalVolumeHeatGeneration.Models.DistributedVolume_1D.GenericHeatGeneration` | ported as `GenericPipe(; Q_gen)`, in W for each volume |
| `ClosureRelations.InternalVolumeHeatGeneration.Models.DistributedVolume_1D.PartialInternalHeatGeneration` | left out: `Q_gen` takes any expression |
| `ClosureRelations.InternalVolumeHeatGeneration.Models.DistributedVolume_1D.VolumetricHeatGeneration` | ported as `GenericPipe(; Q_gen)`, in W for each volume |
| `ClosureRelations.MassTransfer.Functions.v_Stokes` | ported as `stokes_velocity` |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.AlphasM` | ported as `MassTransfer(; alpha)` |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.Ideal` | replaced by `MassTransfer(alpha = ...)` with a very large number, such as 1.0e4 m/s |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.PartialIdeal` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.PartialMassTransfer_setC` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.PartialMassTransfer_setn_flows` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.PartialSinglePhase` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.PartialTwoPhase` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.Shs` | ported as `MassTransfer(; sherwood, diffusion)`; one surface. For a second one give its flow as `trace_gen` |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D.Shs_SinglePhase_Overall` | ported as `MassTransfer(; sherwood, diffusion)`; one surface. For a second one give its flow as `trace_gen` |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.AlphasM` | ported as `MassTransfer(; alpha)` |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.Ideal` | replaced by `MassTransfer(alpha = ...)` with a very large number, such as 1.0e4 m/s |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.PartialIdeal` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.PartialMassTransfer_setC` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.PartialMassTransfer_setn_flows` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.PartialSinglePhase` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.PartialTwoPhase` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.Shs` | ported as `MassTransfer(; sherwood, diffusion)`; one surface. For a second one give its flow as `trace_gen` |
| `ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.Shs_SinglePhase_2Region` | ported as `MassTransfer(; sherwood, diffusion)`; one surface. For a second one give its flow as `trace_gen` |
| `ClosureRelations.MassTransfer.Models.Lumped.Condensation_PhaseSeparation_TerminalVelocity` | ported as `FallingDrops` |
| `ClosureRelations.MassTransfer.Models.Lumped.ConstantTimeDelay` | ported: a number for `evaporation` or `condensation` of a `TwoRegionVessel` is the delay |
| `ClosureRelations.MassTransfer.Models.Lumped.Evaporation_PhaseSeparation_Hypothesis` | ported as `RisingBubbles` |
| `ClosureRelations.MassTransfer.Models.Lumped.PartialIdeal` | left out: a law is a value with a method, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.Lumped.PartialMassTransfer` | left out: a law is a value with a method, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.Lumped.PartialSinglePhase` | left out: a law is a value with a method, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.Lumped.PartialTwoPhase` | left out: a law is a value with a method, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.Lumped.PhaseInterface.Interface_GasKineticTheory` | ported as `KineticExchange` |
| `ClosureRelations.MassTransfer.Models.Lumped.PhaseInterface.Interface_MassTransportCoefficient` | ported as `SurfaceExchange(; condensation, at_boiling_point = false)` |
| `ClosureRelations.MassTransfer.Models.Lumped.PhaseInterface.PartialPhaseInterface` | left out: a law is a value with a method, see ADR 3 |
| `ClosureRelations.PressureLoss.Functions.Bends.K_miterBend` | ported as `miter_bend_loss` |
| `ClosureRelations.PressureLoss.Functions.Bends.K_smoothBend` | ported as `Bend` |
| `ClosureRelations.PressureLoss.Functions.Diffusers.K_conicalConfuser` | ported as `Cone` |
| `ClosureRelations.PressureLoss.Functions.Diffusers.K_conicalDiffuser` | ported as `Cone` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.dp_of_m_flow` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.fRe2_CentralCross` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.fRe2_EndCross` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.fRe2_Nozzle` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.fRe2_Window` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.m_flow_of_dp` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.Internal.DragCoeff` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.Internal.dp_ddp_of_m_flow` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.Internal.dp_of_m_flow_der` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.Internal.dp_properties_der` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.Internal.f_L_baffact` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.Internal.f_LeakFactors` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.HeatExchangers.BellDelawareSTHX_ShellSide.Internal.m_flow_of_dp_der` | ported as `baffled_shell_loss`; the search for the flow is that of `BaffledShell` |
| `ClosureRelations.PressureLoss.Functions.Orifices.K_suddenContraction` | ported as `SuddenChange` |
| `ClosureRelations.PressureLoss.Functions.Orifices.K_suddenContraction_LaminarAndTransition` | ported as `SuddenChange` |
| `ClosureRelations.PressureLoss.Functions.Orifices.K_suddenContraction_Turbulent` | ported as `SuddenChange` |
| `ClosureRelations.PressureLoss.Functions.Orifices.K_suddenExpansion` | ported as `SuddenChange` |
| `ClosureRelations.PressureLoss.Functions.Orifices.K_suddenExpansion_LaminarAndTransition` | ported as `SuddenChange` |
| `ClosureRelations.PressureLoss.Functions.Orifices.K_suddenExpansion_Turbulent` | ported as `SuddenChange` |
| `ClosureRelations.PressureLoss.Functions.Orifices.K_thinOrifice` | ported as `orifice_loss` |
| `ClosureRelations.PressureLoss.Functions.SpacerGrids.K_spacerGrid_Rehme` | ported as `SpacerGrid` |
| `ClosureRelations.PressureLoss.Functions.Tees.K_branchConverging_Crane` | ported as `tee_coefficients` |
| `ClosureRelations.PressureLoss.Functions.Tees.K_branchDiverging_Crane` | ported as `tee_coefficients` |
| `ClosureRelations.PressureLoss.Functions.Tees.K_runConverging_Crane` | ported as `tee_coefficients` |
| `ClosureRelations.PressureLoss.Functions.Tees.K_runDiverging_Crane` | ported as `tee_coefficients` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.coefficients_WireWrappedRodBundle` | ported as `wire_wrap_friction` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.fRe2_Laminar_Local_Developed_Circular` | ported as `laminar_friction` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.fRe2_Laminar_Local_Developed_MultipleShapes` | ported as `laminar_friction` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.fRe2_SinglePhase_2Region` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.fRe2_Turbulent_Local_Developed_Serghides` | ported as `serghides` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.fRe2_Turbulent_Local_Developed_SwameeJain` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.fRe2_WireWrappedRodBundle` | ported as `wire_wrap_friction` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.dp_DP` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.dp_DP_staticHead` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.dp_IN_con` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.dp_IN_var` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.dp_MFLOW` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.dp_MFLOW_staticHead` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.Internal.Re_quadratic` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.Internal.dp_fric_of_m_flow` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarAndQuadraticTurbulent_MSL.Internal.m_flow_of_dp_fric` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_DP` | ported as `WallFriction()` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_DP_staticHead` | ported as `WallFriction()` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_IN_con` | replaced by function arguments |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_IN_var` | replaced by function arguments |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_MFLOW` | ported as `friction_m_flow` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_MFLOW_staticHead` | ported as `friction_m_flow` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.Internal.dp_fric_of_m_flow` | ported as `WallFriction()` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.Internal.m_flow_of_dp_fric` | ported as `friction_m_flow` |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.dp_DP` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.dp_DP_staticHead` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.dp_IN_con` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.dp_IN_var` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.dp_MFLOW` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.dp_MFLOW_staticHead` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.Internal.Re_of_fLDplusK_Re2` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.Internal.Re_of_fLDplusK_Re2_der` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.Internal.dp_fric_of_m_flow` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_ReynoldsRelation.Internal.m_flow_of_dp_fric` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.dp_DP` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.dp_DP_staticHead` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.dp_IN_con` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.dp_IN_var` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.dp_MFLOW` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.dp_MFLOW_staticHead` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.Internal.dp_fric_of_m_flow` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.TubesAndConduits.TwoPhase.LaminarTurbulent_MSLDetailed.Internal.m_flow_of_dp_fric` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PressureLoss.Functions.Utilities.TwoPhaseFrictionMultiplier` | ported as `two_phase_multiplier` |
| `ClosureRelations.PressureLoss.Functions.Utilities.homogeneousViscosity` | ported in `Water`: the viscosity of boiling water |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.BaffledShell_BellDelaware` | ported as `BaffledShell`, for `friction` and `heat_transfer` together |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.Nominal_Linear` | ported as `LinearFriction`, whose nominal loss is that of 1 m, not of the whole pipe |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.PartialDistributedStaggeredFlow` | replaced by `AbstractFriction` |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.PartialMomentumBalance` | left out: the flow follows the friction; the inertia is a `FluidInertia` in a row with the pipe |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.PartialSinglePhase` | replaced by `AbstractFriction` |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.PartialTwoPhase` | replaced by `AbstractFriction` |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.SinglePhase_Developed_2Region_NumStable` | ported as `WallFriction`, steady momentum balance only; no minor losses |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.SinglePhase_Developed_2Region_Simple` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.SinglePhase_ReynoldsRelation_NumStable` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them. TRANSFORM takes the coefficient of each whole segment, this is per length over diameter |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.SinglePhase_Turbulent_MSL` | replaced by `WallFriction(law)`, where the law is a friction factor: one search finds the flow for any of them |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.SinglePhase_WireWrappedRodBundle` | ported as `WallFriction(wire_wrap_friction(...))` |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.TwoPhase_Developed_2Region_NumStable` | ported as `WallFriction`, which also holds for boiling water |
| `ClosureRelations.PressureLoss.Models.DistributedPipe_1D.TwoPhase_Developed_2Region_NumStable_alternate` | ported as `WallFriction()` with water that boils |
| `ClosureRelations.PumpCharacteristics.Functions.PerformanceCurve` | ported in `pump_head` of a `HeadCurve` |
| `ClosureRelations.PumpCharacteristics.Functions.PerformanceCurve_der` | left out: derivatives are automatic |
| `ClosureRelations.PumpCharacteristics.Functions.flowPastEnds` | left out: here the head follows from the flow, also past the ends |
| `ClosureRelations.PumpCharacteristics.Functions.headPastEnds` | ported in `pump_head` |
| `ClosureRelations.PumpCharacteristics.Models.PartialCharacteristic` | replaced by `AbstractPumpHead` |
| `ClosureRelations.PumpCharacteristics.Models.Efficiency.Constant` | ported as the number `efficiency` |
| `ClosureRelations.PumpCharacteristics.Models.Efficiency.PartialEfficiencyChar` | replaced by the number or expression `efficiency`, or a `PowerCurve` |
| `ClosureRelations.PumpCharacteristics.Models.Efficiency.QuadraticCurve` | replaced by a `PowerCurve` of the power at the same points, `rho * g * head * V_flow / efficiency`; it needs the power without flow too, which an efficiency does not tell |
| `ClosureRelations.PumpCharacteristics.Models.Head.PartialFlowChar` | replaced by `AbstractPumpHead` |
| `ClosureRelations.PumpCharacteristics.Models.Head.PartialFlowChar2` | replaced by `AbstractPumpHead` |
| `ClosureRelations.PumpCharacteristics.Models.Head.PerformanceCurve` | ported as `HeadCurve`, from two points on |
| `ClosureRelations.PumpCharacteristics.Models.Head.PerformanceCurvenew` | ported as `HeadCurve` |
| `ClosureRelations.PumpCharacteristics.Models.Head.Quadratic` | ported as `QuadraticHead` |
| `ClosureRelations.PumpCharacteristics.Models.Power.Constant` | replaced by a `PowerCurve` with the same power at two flows; it falls with the third power of the speed |
| `ClosureRelations.PumpCharacteristics.Models.Power.PartialPowerChar` | replaced by `PowerCurve` |
| `ClosureRelations.PumpCharacteristics.Models.Power.PerformanceCurve` | ported as `PowerCurve`; the density always counts |
| `ClosureRelations.PumpCharacteristics.Models.Power.power_quadraticCurve` | replaced by `PowerCurve` through the same points |
| `ClosureRelations.VoidFraction.HeldFluid` | left out: the state of a pipe with `slip` is what its volumes hold |
| `ClosureRelations.VoidFraction.Homogeneous_wSlipVelocity` | ported as `GenericPipe(; slip)` |
| `ClosureRelations.VoidFraction.PartialVoidFraction` | left out: the state of a pipe with `slip` is what its volumes hold |
| `ClosureRelations.VoidFraction.Functions.alphaV_DriftFlux` | ported as `drift_flux_void_fraction` |
| `ClosureRelations.VoidFraction.Functions.alphaV_Homogeneous_wSlipRatio` | ported as `void_fraction` |
| `ClosureRelations.VoidFraction.Functions.x_SubcooledBoiling` | ported as `subcooled_boiling_quality` |
| `ClosureRelations.VoidFraction.Functions.SlipRatio.S_simpleVelocity` | replaced by the quotient of both speeds |
| `FittingsAndResistances.Buoyancy_specifyFriction` | ported as `Fitting(; buoyant = true)` |
| `FittingsAndResistances.Buoyancy_withFriction` | ported as `Fitting(; buoyant = true)` |
| `FittingsAndResistances.Elbow` | ported as `Fitting` with `Bend` |
| `FittingsAndResistances.ElevationChange` | ported as `Fitting` with `dheight`, which needs a loss above 0 too |
| `FittingsAndResistances.Entrance` | ported as `Fitting` with `FixedLoss` |
| `FittingsAndResistances.Exit` | ported as `Fitting` with `FixedLoss` |
| `FittingsAndResistances.GasKineticTheory` | ported as `KineticFlow` of `Valve` |
| `FittingsAndResistances.MassTranportCoefficient` | ported as `TemperatureDrivenFlow` of `Valve` |
| `FittingsAndResistances.MinorLossEstimate` | replaced by an equation |
| `FittingsAndResistances.MiterBend` | ported as `Fitting` with `FixedLoss` and `miter_bend_loss` |
| `FittingsAndResistances.MultiPort` | replaced by `connect`, which joins any number of ports |
| `FittingsAndResistances.NominalLoss` | ported as `Valve` with `LiquidFlow` and `flow_area` |
| `FittingsAndResistances.Orifice` | ported as `Fitting` with `FixedLoss` and `orifice_loss` |
| `FittingsAndResistances.PerforatedPlate` | ported as `Fitting` with `FixedLoss` and `orifice_loss` |
| `FittingsAndResistances.PipeLoss` | ported as `Fitting` with `PipeLoss` |
| `FittingsAndResistances.PressureLoss` | replaced by an equation between two ports, `a.p - b.p ~ dp0`: a loss that does not depend on the flow |
| `FittingsAndResistances.SharpEdgedAdaptor` | ported as `Fitting` with `SuddenChange` |
| `FittingsAndResistances.SmoothAdaptor` | ported as `Fitting` with `Cone` |
| `FittingsAndResistances.SpacerGrid` | ported as `Fitting` with `SpacerGrid` |
| `FittingsAndResistances.SpecifiedResistance` | ported as `Valve` with `LinearFlow`, for a resistance above 0 |
| `FittingsAndResistances.TeeJunctionVolume` | ported as `MixingVolume` with three ports |
| `FittingsAndResistances.TeeJunctionVolumeLoss` | ported as `MixingVolume(; n = 3, losses = TeeLosses(...))` |
| `FittingsAndResistances.TeeJunctionVolume_withResistances` | replaced by a `MixingVolume` with a `Fitting` at each port |
| `FittingsAndResistances.BaseClasses.PartialResistance` | replaced by the options of `Fitting` |
| `FittingsAndResistances.BaseClasses.PartialResistanceInterface` | replaced by the options of `Fitting` |
| `FittingsAndResistances.BaseClasses.PartialResistance_wHeat` | left out: no class uses it |
| `FittingsAndResistances.BaseClasses.PartialResistancenew` | replaced by the options of `Fitting` |
| `Interfaces.FluidPort` | ported as `FluidPort` |
| `Interfaces.FluidPort_Flow` | ported as `FluidPort` |
| `Interfaces.FluidPort_State` | ported as `FluidPort` |
| `Interfaces.FluidPorts_Flow` | ported as `FluidPort` |
| `Interfaces.FluidPorts_State` | ported as `FluidPort` |
| `Interfaces.Records.Medium_fluid` | left out: for the picture of the results |
| `Interfaces.Records.Medium_fluidInternal` | left out: for the picture of the results |
| `Interfaces.Records.Visualization_showName` | left out: for the picture of the results |
| `Machines.MultiStageTurbine` | ported as `MultiStageTurbine`; the design temperature of each stage follows from the stage before |
| `Machines.Pump` | ported as `Pump`, for a given speed and impeller, with the density at the inlet; with a `MixingVolume` behind it for its volume |
| `Machines.Pump_Controlled` | ported as `Pump`, for a given speed and impeller; for a given flow as `MassFlowPump`, or as `Pump` with `speed = Input()` and an equation for the flow or a pressure, which finds the speed |
| `Machines.Pump_FourQuadrant` | ported as `Pump` with a `PumpMap`; a set point is an equation with `speed = Input()`, the friction of the shaft a part of its own on it, `eta_curve` a vector as `efficiency`. The density is that before the pump, as in `TurboPump` (0.9 % less pressure rise for a feed pump of 10 MPa); the slot for two-phase degradation, in which TRANSFORM has no model, is left out |
| `Machines.Pump_Mechanical` | ported as `Pump` with `speed = Shaft(...)` |
| `Machines.Pump_PressureBooster` | ported as `PressurePump` |
| `Machines.Pump_SimpleMassFlow` | ported as `MassFlowPump` |
| `Machines.Pump_wShaft` | ported as `Pump` with `speed = Shaft(...)` |
| `Machines.ReverseVapourEnthalpy` | ported as `DrySteamBackflow` |
| `Machines.SteamTurbine` | ported as `Turbine` |
| `Machines.Turbine_SinglePhase` | left out: deprecated in TRANSFORM, in `Obsolete` |
| `Machines.Turbine_SinglePhase_Mechanical` | left out: deprecated in TRANSFORM, in `Obsolete` |
| `Machines.Turbine_SinglePhase_Stodola` | ported as `Turbine` |
| `Machines.TurboPump` | ported as `Pump` with a `PumpMap` |
| `Machines.TurboPump_homologouscurves` | ported as `Pump` with a `PumpMap` |
| `Machines.BaseClasses.PartialCompressor` | ported as `Compressor`; gas that flows back takes no power |
| `Machines.BaseClasses.PartialPump` | replaced by the options of `Pump` |
| `Machines.BaseClasses.PartialPumpVolume` | replaced by the options of `Pump`, with a `MixingVolume` behind it |
| `Machines.BaseClasses.PartialPump_Simple` | replaced by the options of `Pump` |
| `Machines.BaseClasses.PartialPump_nom` | replaced by the options of `Pump` |
| `Machines.BaseClasses.PartialTurbine` | replaced by the options of `Turbine` |
| `Machines.BaseClasses.PartialTurboPump` | replaced by the options of `Pump` |
| `Machines.BaseClasses.SteamTurbineBase` | replaced by the options of `Turbine` |
| `Machines.BaseClasses.SteamTurbineBaseold` | left out: an old version |
| `Machines.BaseClasses.PumpCharacteristics.PumpTripCoastdown` | replaced by an equation, `m_flow / (1 + t / t_half)` |
| `Machines.BaseClasses.PumpCharacteristics.Efficiency.Constant` | ported as the number `efficiency` |
| `Machines.BaseClasses.PumpCharacteristics.Efficiency.PartialEfficiencyChar` | replaced by the number or expression `efficiency`, or a `PowerCurve` |
| `Machines.BaseClasses.PumpCharacteristics.Efficiency.QuadraticCurve` | replaced by a `PowerCurve` of the power at the same points, `rho * g * head * V_flow / efficiency`; it needs the power without flow too, which an efficiency does not tell |
| `Machines.BaseClasses.PumpCharacteristics.Efficiency.QuadraticCurve_table` | replaced by a `PowerCurve` of the power at the same points, `rho * g * head * V_flow / efficiency`; it needs the power without flow too, which an efficiency does not tell |
| `Machines.BaseClasses.PumpCharacteristics.Flow.CombiTableCurve` | replaced by `HeadCurve`, which gives the head from the flow; the two curves differ between their points |
| `Machines.BaseClasses.PumpCharacteristics.Flow.Parabolic_2Region` | left out: deprecated in TRANSFORM, in `Obsolete` |
| `Machines.BaseClasses.PumpCharacteristics.Flow.Parabolic_2Region_Normalized` | left out: deprecated in TRANSFORM, in `Obsolete` |
| `Machines.BaseClasses.PumpCharacteristics.Flow.PartialFlowChar` | replaced by `AbstractPumpHead` |
| `Machines.BaseClasses.PumpCharacteristics.Flow.PerformanceCurve` | replaced by `HeadCurve`, which gives the head from the flow; the two curves differ between their points |
| `Machines.BaseClasses.PumpCharacteristics.Flow.PerformanceCurve_table` | replaced by `HeadCurve`, which gives the head from the flow; the two curves differ between their points |
| `Machines.BaseClasses.PumpCharacteristics.Flow.Quadratic` | ported as `QuadraticHead` |
| `Machines.BaseClasses.PumpCharacteristics.Flow.TableBasedInterpolation_old` | left out: deprecated in TRANSFORM, in `Obsolete` |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.Axial` | replaced by the set `:axial` of `PumpMap`, the same data in the form of Suter |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.Bingham` | replaced by the set `:bingham` of `PumpMap`, the same data in the form of Suter |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.LOFT` | replaced by the set `:loft` of `PumpMap`, the same data in the form of Suter |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.Mixed` | replaced by the set `:mixed` of `PumpMap`, the same data in the form of Suter |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.PartialHomoSet` | replaced by the named tuple of a set of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.Radial` | replaced by the set `:radial` of `PumpMap`, the same data in the form of Suter |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.Semiscale` | replaced by the set `:semiscale` of `PumpMap`, the same data in the form of Suter |
| `Machines.BaseClasses.PumpCharacteristics.HomologousSets.Westinghouse` | replaced by the set `:westinghouse` of `PumpMap`, the same data in the form of Suter |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.Axial` | ported as the set `:axial` of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.Bingham` | ported as the set `:bingham` of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.LOFT` | ported as the set `:loft` of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.Mixed` | ported as the set `:mixed` of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.PartialNonDimCurve` | replaced by the named tuple of a set of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.Radial` | ported as the set `:radial` of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.Semiscale` | ported as the set `:semiscale` of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.NondimensionalCurves.Westinghouse` | ported as the set `:westinghouse` of `PumpMap` |
| `Machines.BaseClasses.PumpCharacteristics.Power.Constant` | replaced by a `PowerCurve` with the same power at two flows; it falls with the third power of the speed |
| `Machines.BaseClasses.PumpCharacteristics.Power.PartialPowerChar` | replaced by `PowerCurve` |
| `Machines.BaseClasses.PumpCharacteristics.Power.PerformanceCurve` | ported as `PowerCurve` |
| `Machines.BaseClasses.TurbineCharacteristics.Efficiency.Constant` | left out: only the deprecated turbines use it |
| `Machines.BaseClasses.TurbineCharacteristics.Efficiency.PartialEfficiencyChar` | left out: only the deprecated turbines use it |
| `Machines.BaseClasses.TurbineCharacteristics.Efficiency.QuadraticCurve` | left out: only the deprecated turbines use it |
| `Machines.BaseClasses.TurbineCharacteristics.Efficiency.QuadraticCurve_table` | left out: only the deprecated turbines use it |
| `Machines.BaseClasses.WetSteamEfficiency.Partial_eta` | replaced by the options of `Turbine` |
| `Machines.BaseClasses.WetSteamEfficiency.eta_Baumann` | ported as `moisture` of `Turbine` |
| `Machines.BaseClasses.WetSteamEfficiency.eta_Constant` | ported as the number `efficiency` |
| `Machines.BaseClasses.WetSteamEfficiency.eta_Variable` | ported as an expression for `efficiency` |
| `Pipes.GenericPipe` | ported as `GenericPipe` |
| `Pipes.GenericPipe_MultiTransferSurface` | ported as `GenericPipe`, with one surface for heat and one for each substance; no dynamic momentum. `Q_gen` and `trace_gen` are of one pipe, in TRANSFORM of all parallel ones |
| `Pipes.GenericPipe_wWall_wTraceMass` | ported as `GenericPipe(; mass_transfer)` joined to a `Conduction` with `diffusing`, which holds heat and substances and may make both |
| `Pipes.GenericPipe_withWall` | ported as `PipeWithWall` |
| `Pipes.GenericPipe_withWallAndInsulation` | ported as `PipeWithWall` with a tuple for `material` and `thickness` |
| `Pipes.GenericPipe_withWallx2` | ported as `PipeWithWall` with a tuple for `material` and `thickness`; sections that differ are a pipe each, and for a contact resistance join `GenericPipe`, `CylinderWall` and `HeatConductance` |
| `Pipes.TransportDelayPipe` | ported as `PlugFlowPipe`; its friction is a fitting next to it |
| `Pipes.parallelFlow` | ported as `FlowDivider` |
| `Pipes.BaseClasses.GenericPipe_Record` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.GenericPipe_Record_multiSurface` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.GenericPipe_wTraceMass_Record` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.GenericPipe_wTraceMass_Record_multiSurface` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.PartialDistributedVolume` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.PartialDistributedVolumeold` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.PartialTwoPortPipe` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.PipeIcons` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.PipeWithWallIcons` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes.BaseClasses.Summary` | left out: records, pictures and parts that `GenericPipe` has as options |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.ConstantFlowHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.ConstantNusseltNumber` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.IdealFlowHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Overall_Condensation` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Overall_Evaporation` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.BaseClasses.PartialFlowHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.BaseClasses.PartialHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.BaseClasses.PartialPipeFlowHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Functions.SinglePhase.alpha_DittusBoelter` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Functions.TwoPhase.Condensation.alpha_NusseltFreeConvection` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Functions.TwoPhase.Condensation.alpha_NusseltTheory_Condensation` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Functions.TwoPhase.Evaporation.alpha_Chen_TubeFlow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Lumped.Constant_HeatTransferCoefficient_lumped` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Lumped.Constant_NusseltNumber_Lumped` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Lumped.Ideal_Lumped` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Lumped.Overall_Evaporation_Lumped` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Lumped.BaseClasses.PartialLumpedHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Lumped.SinglePhase.DittusBoelter_SinglePhase_Lumped` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Lumped.TwoPhase.Nusselt_Condensation_Lumped` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.Constant_Nus` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.Constant_alphas` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.Ideal` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.Overall_Evaporation` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.PartialHeatTransfer_setQ_flows` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.PartialHeatTransfer_setT` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.DittusBoelter` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.Grimson_FlowAcrossTubeBundels` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.LocalPipeFlowHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.LiquidMetal.CircularTube.LyonMartinelli` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.LiquidMetal.CircularTube.SebanShimazaki` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.LiquidMetal.TubeBundle.Borishanskii` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.LiquidMetal.TubeBundle.FFTF` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.LiquidMetal.TubeBundle.GraberRieger` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.SinglePhase.LiquidMetal.TubeBundle.modifiedSchad` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.TwoPhase.NusseltTheory_Condensation` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.Models.TwoPhase.PartialTwoPhase` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.DittusBoelter` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.Grimson_FlowAcrossTubeBundels` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.LocalPipeFlowHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.LiquidMetal.CircularTube.LyonMartinelli` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.LiquidMetal.CircularTube.SebanShimazaki` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.LiquidMetal.TubeBundle.Borishanskii` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.LiquidMetal.TubeBundle.FFTF` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.LiquidMetal.TubeBundle.GraberRieger` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.SinglePhase.LiquidMetal.TubeBundle.modifiedSchad` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.TwoPhase.Chen` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.TwoPhase.Overall_Evaporation_smoothed` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.HeatTransfer.TwoPhase.Partial_TwoPhaseHeatTransfer` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.FlowModels.DetailedPipeFlow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.FlowModels.NominalLaminarFlow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.FlowModels.PartialGenericPipeFlow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.FlowModels.PartialStaggeredFlowModel` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.DetailedPipeFlow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.NominalLaminarFlow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.PartialGenericPipeFlow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.PartialStaggeredFlowModel` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.BaseClasses.Partial_dp_GenericPipe_IN_con` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.BaseClasses.Partial_dp_GenericPipe_IN_var` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.dp_DP` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.dp_DP_staticHead` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.dp_IN_con` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.dp_IN_var` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.dp_MFLOW` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.dp_MFLOW_staticHead` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.Internal.dp_fric_of_m_flow` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PressureLoss.Models.Functions.Pipes.Detailed.Internal.m_flow_of_dp_fric` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Functions.Efficiency.eta_quadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Functions.Flow.V_flow_quadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Functions.Head.head_quadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Functions.Monitoring.PumpMonitoringBase` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Functions.Monitoring.PumpMonitoringNPSH` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Functions.Monitoring.assertPositiveDifference` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Functions.Power.power_quadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Efficiency.Constant` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Efficiency.PartialEfficiencyChar` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Efficiency.QuadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Flow.PartialFlowChar` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Flow.QuadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Head.PartialFlowChar` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Head.QuadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Power.Constant` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Power.PartialPowerChar` | left out because it is obsolete in TRANSFORM |
| `Pipes_Obsolete.ClosureModels.PumpCharacteristics.Models.Power.QuadraticCurve` | left out because it is obsolete in TRANSFORM |
| `Sensors.Density` | replaced by reading the variable, see the guide |
| `Sensors.DensityTwoPort` | ported as `FluidSensor` |
| `Sensors.MassFlowRate` | ported as `FluidSensor` |
| `Sensors.MassFractions` | left out: no medium here is a mixture of variable composition; for small amounts see `WithTraces` |
| `Sensors.MassFractionsTwoPort` | left out: no medium here is a mixture of variable composition; for small amounts see `WithTraces` |
| `Sensors.MassFractionsTwoPort_multi` | left out: no medium here is a mixture of variable composition; for small amounts see `WithTraces` |
| `Sensors.Pressure` | replaced by reading the variable, see the guide |
| `Sensors.PressureTemperature` | replaced by reading the variable, see the guide |
| `Sensors.PressureTemperatureTwoPort` | ported as `FluidSensor` |
| `Sensors.RelativePressure` | replaced by reading the variable, see the guide |
| `Sensors.RelativeTemperature` | replaced by reading the variable, see the guide |
| `Sensors.SpecificEnthalpy` | replaced by reading the variable, see the guide |
| `Sensors.SpecificEnthalpyTwoPort` | ported as `FluidSensor` |
| `Sensors.SpecificEntropy` | replaced by `entropy(medium, p, h)` in an equation |
| `Sensors.SpecificEntropyTwoPort` | ported as `FluidSensor(; with_entropy = true)` |
| `Sensors.Temperature` | replaced by reading the variable, see the guide |
| `Sensors.TemperatureTwoPort` | ported as `FluidSensor` |
| `Sensors.TraceSubstances` | replaced by reading the variable, see the guide |
| `Sensors.TraceSubstancesTwoPort` | ported as `FluidSensor` |
| `Sensors.TraceSubstancesTwoPort_multi` | ported as `FluidSensor` |
| `Sensors.VolumeFlowRate` | ported as `FluidSensor` |
| `Sensors.BaseClasses.PartialAbsoluteSensor` | replaced by reading the variable, see the guide |
| `Sensors.BaseClasses.PartialMultiSensor_1values` | left out: base class of an icon |
| `Sensors.BaseClasses.PartialMultiSensor_2values` | left out: base class of an icon |
| `Sensors.BaseClasses.PartialRelativeIcon_withValueIndicator` | left out: base class of an icon |
| `Sensors.BaseClasses.PartialRelativeSensor` | replaced by reading the variable, see the guide |
| `Sensors.BaseClasses.PartialRotationIcon_withValueIndicator` | left out: base class of an icon |
| `Sensors.BaseClasses.PartialTwoPortSensor` | replaced by reading the variable, see the guide |
| `TraceComponents.DecayBed_Simple` | left out: TRANSFORM has moved it to `Obsolete`; see `AdsorberBed` |
| `TraceComponents.SimpleSeparator` | ported as `TraceSeparator` |
| `TraceComponents.TraceDecayAdsorberBed` | ported as `AdsorberBed` |
| `TraceComponents.TraceDecayAdsorberBed_sparseMatrix` | ported as `AdsorberBed` |
| `TraceComponents.TraceSeparator` | ported as `TraceSeparator(; carrier)` |
| `Types.CvTypes` | left out: options are values, see ADR 3 |
| `Types.Dynamics` | left out: options are values, see ADR 3 |
| `Types.ImpellerScaling` | ported as `resized`, with or without `trimmed` |
| `Types.LumpedLocation` | left out: options are values, see ADR 3 |
| `Valves.CheckValve` | ported as `CheckValve`, which takes a small pressure to open |
| `Valves.StopValve` | replaced by `Valve` with `opening = 0`; open, it is no component |
| `Valves.ValveCompressible` | ported as `Valve` with `GasFlow`; the critical ratio does not change with the opening; no filter for the opening and no least opening |
| `Valves.ValveCompressible2` | left out because it is obsolete in TRANSFORM |
| `Valves.ValveDiscrete` | ported as `Valve` with `LinearFlow` and `opening = ifelse(open, 1, leak)` |
| `Valves.ValveIncompressible` | ported as `Valve` with `LiquidFlow`; no filter for the opening and no least opening |
| `Valves.ValveLinear` | ported as `Valve` with `LinearFlow` |
| `Valves.ValveVaporizing` | ported as `VaporizingFlow` of `Valve` |
| `Valves.BaseClasses.PartialTwoPort` | replaced by `passes_through` |
| `Valves.BaseClasses.PartialTwoPortTransport` | replaced by `passes_through` |
| `Valves.BaseClasses.PartialValve` | replaced by the options of `Valve` |
| `Valves.BaseClasses.PartialValveBase` | replaced by the options of `Valve` |
| `Valves.BaseClasses.ValveCharacteristics.baseFun` | replaced by any function of the opening |
| `Valves.BaseClasses.ValveCharacteristics.equalPercentage` | ported as `equal_percentage` |
| `Valves.BaseClasses.ValveCharacteristics.linear` | replaced by `identity`, the default |
| `Valves.BaseClasses.ValveCharacteristics.one` | replaced by any function, here `x -> 1` |
| `Valves.BaseClasses.ValveCharacteristics.quadratic` | ported as `quadratic_opening` |
| `Volumes.BoilerDrum` | ported as `TwoRegionVessel` with a `Riser`; its wall is a `HeatCapacitor` at the port `wall` |
| `Volumes.Condenser` | ported as `EquilibriumVessel`, joined to a bundle of tubes as in the guide. Water in the tubes has a mass here. If the flow at the steam inlet turns around, steam leaves; in TRANSFORM the mixture does |
| `Volumes.Condenser2` | ported as `EquilibriumVessel`, joined to a bundle of tubes as in the guide. Water in the tubes has a mass here. If the flow at the steam inlet turns around, steam leaves; in TRANSFORM the mixture does |
| `Volumes.Condenserold` | ported as `EquilibriumVessel`, joined to a bundle of tubes as in the guide. With a hotwell the shape is a `TankShape`, whose `areas` include it, and levels count from its bottom |
| `Volumes.Condenseroldnew` | ported as `EquilibriumVessel`, joined to a bundle of tubes as in the guide. With a hotwell the shape is a `TankShape`, whose `areas` include it, and levels count from its bottom |
| `Volumes.Deaerator` | ported as `EquilibriumVessel`; its wall is a `HeatConductance` of `alpha * area` and a `HeatCapacitor` at the `heat_port`, its feed `InLiquid(head = false)` |
| `Volumes.Deaeratorold` | ported as `EquilibriumVessel` with a `heat_port` |
| `Volumes.DumpTank` | ported as `Tank` |
| `Volumes.ExpansionTank` | ported as `Tank` |
| `Volumes.ExpansionTank_1Port` | ported as `Tank` |
| `Volumes.IdealCondenser` | ported |
| `Volumes.MixingVolume` | ported as `MixingVolume` |
| `Volumes.MoistureSeparator` | replaced by `MixingVolume(; separator)`, which takes the quality of the inflow, not of the volume: the same in steady forward flow without heat, else not (flow of quality 0.6 backwards, efficiency 0.5: 0.20 in place of 0.15 of it drains) |
| `Volumes.Pressurizer` | ported as `TwoRegionVessel` with a `Spray` and `SurfaceExchange(at_boiling_point = false)` |
| `Volumes.Pressurizer_Simple` | ported as `EquilibriumVessel` |
| `Volumes.Pressurizer_withWall` | ported as `TwoRegionVessel` with a `Spray`; its wall is a `HeatCapacitor` at the port `wall` |
| `Volumes.Separator` | ported as `MixingVolume(; separator)`, which counts each inflow (`portMixed = false`) |
| `Volumes.Separator_2phaseOnly` | ported as `MixingVolume(; separator)`, which counts each inflow (`portMixed = false`) |
| `Volumes.SimpleVolume` | ported as `MixingVolume` with two ports |
| `Volumes.SimpleVolume_1Port` | ported as `MixingVolume` with one port |
| `Volumes.Tank` | ported as `Tank` |
| `Volumes.Thermocline` | ported; here `port_upper` sets the pressure, so it needs no flow given at both ends |
| `Volumes.BaseClasses.Icon_TwoVolume` | left out: an icon or a list of results |
| `Volumes.BaseClasses.PartialSimpleVolume` | replaced by the vessels themselves and their shared `balances.jl` |
| `Volumes.BaseClasses.PartialTwoVolume_wlevel` | replaced by the vessels themselves and their shared `balances.jl` |
| `Volumes.BaseClasses.PartialTwoVolume_wlevelnew` | replaced by the vessels themselves and their shared `balances.jl` |
| `Volumes.BaseClasses.PartialVolume` | replaced by the vessels themselves and their shared `balances.jl` |
| `Volumes.BaseClasses.PartialVolume_wlevel` | replaced by the vessels themselves and their shared `balances.jl` |
| `Volumes.BaseClasses.PartialVolume_wlevelold` | replaced by the vessels themselves and their shared `balances.jl` |
| `Volumes.BaseClasses.Summary_Deaerator` | left out: an icon or a list of results |
| `Volumes.BaseClasses.BaseDrum.PartialDrum2Phase` | left out: `TwoRegionVessel` is one component |
| `Volumes.BaseClasses.BaseDrum.Condensation.ConstantTimeDelay` | ported as a number for `evaporation` or `condensation`, the delay in s |
| `Volumes.BaseClasses.BaseDrum.Condensation.PartialBulkCondensation` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.BaseClasses.BaseDrum.DrumTypes.Integral` | ported as `Drum(; parts)` |
| `Volumes.BaseClasses.BaseDrum.DrumTypes.PartialDrumType` | ported as `VesselShape` |
| `Volumes.BaseClasses.BaseDrum.DrumTypes.SimpleCylinder` | ported as `UprightCylinder` |
| `Volumes.BaseClasses.BaseDrum.DrumTypes.Traditional` | ported as `Drum(; parts)` |
| `Volumes.BaseClasses.BaseDrum.DrumTypes.Traditional_topcap` | ported as `Drum(; parts)` |
| `Volumes.BaseClasses.BaseDrum.Evaporation.ConstantTimeDelay` | ported as a number for `evaporation` or `condensation`, the delay in s |
| `Volumes.BaseClasses.BaseDrum.Evaporation.PartialBulkEvaporation` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.BaseClasses.BaseDrum.HeatTransfer.ConstantHeatTransferCoefficient` | ported as the `wall` of a `TwoRegionVessel` |
| `Volumes.BaseClasses.BaseDrum.HeatTransfer.PartialHeatTransfer` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.BaseClasses.BaseDrum.PhaseInterface.ConstantHeatTransferCoefficient` | ported as `SurfaceExchange` |
| `Volumes.BaseClasses.BaseDrum.PhaseInterface.ConstantMassTransportCoefficient` | ported as `SurfaceExchange` |
| `Volumes.BaseClasses.BaseDrum.PhaseInterface.PartialPhase_alpha` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.BaseClasses.BaseDrum.PhaseInterface.PartialPhase_m_flow` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.ClosureModels.Geometry.DrumTypes.Integral` | ported as `Drum(; parts)` |
| `Volumes.ClosureModels.Geometry.DrumTypes.PartialDrumType` | ported as `VesselShape` |
| `Volumes.ClosureModels.Geometry.DrumTypes.SimpleCylinder` | ported as `UprightCylinder` |
| `Volumes.ClosureModels.Geometry.DrumTypes.Traditional` | ported as `Drum(; parts)` |
| `Volumes.ClosureModels.Geometry.DrumTypes.Traditional_topcap` | ported as `Drum(; parts)` |
| `Volumes.ClosureModels.Geometry.Models.Flow.Generic` | replaced by `FlowChannel` |
| `Volumes.ClosureModels.Geometry.Models.Flow.PartialGeometry` | replaced by `FlowChannel` |
| `Volumes.ClosureModels.Geometry.Models.Flow.StraightPipe` | replaced by `StraightPipe` |
| `Volumes.ClosureModels.Geometry.Models.Volume.Generic` | replaced by `FlowChannel` |
| `Volumes.ClosureModels.Geometry.Models.Volume.PartialGeometry` | replaced by `FlowChannel` |
| `Volumes.ClosureModels.Geometry.Models.Volume.PlateHX` | replaced by `plate_channels` |
| `Volumes.ClosureModels.Geometry.Models.Volume.ShellSide_STHX` | replaced by the `ShellSide` of `HeatExchanger` |
| `Volumes.ClosureModels.Geometry.Models.Volume.StraightPipe` | replaced by `StraightPipe` |
| `Volumes.ClosureModels.MassTransfer.Condensation.ConstantTimeDelay` | ported as a number for `evaporation` or `condensation`, the delay in s |
| `Volumes.ClosureModels.MassTransfer.Condensation.PartialBulkCondensation` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.ClosureModels.MassTransfer.Condensation.PhaseSeparation_TerminalVelocity` | ported as `FallingDrops` |
| `Volumes.ClosureModels.MassTransfer.Evaporation.ConstantTimeDelay` | ported as a number for `evaporation` or `condensation`, the delay in s |
| `Volumes.ClosureModels.MassTransfer.Evaporation.PartialBulkEvaporation` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.ClosureModels.MassTransfer.Evaporation.PhaseSeparationHypothesis` | ported as `RisingBubbles` |
| `Volumes.ClosureModels.MassTransfer.Evaporation.Functions.BubbleVelocity` | ported as `RisingBubbles` |
| `Volumes.ClosureModels.MassTransfer.Evaporation.Functions.v_Stokes` | ported as `RisingBubbles` |
| `Volumes.ClosureModels.MassTransfer.PhaseInterface.ConstantHeatTransferCoefficient` | ported as `SurfaceExchange` |
| `Volumes.ClosureModels.MassTransfer.PhaseInterface.ConstantMassTransportCoefficient` | ported as `SurfaceExchange` |
| `Volumes.ClosureModels.MassTransfer.PhaseInterface.GasKineticTheory` | ported as `KineticExchange` |
| `Volumes.ClosureModels.MassTransfer.PhaseInterface.PartialPhase_alpha` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |
| `Volumes.ClosureModels.MassTransfer.PhaseInterface.PartialPhase_m_flow` | replaced by a method of `evaporating`, `condensing` or `surface_condensing` |

## HeatAndMassTransfer

| Class | Here |
|:--|:--|
| `BoundaryConditions.Parallel_Real` | replaced by `/ n_parallel` in an equation |
| `BoundaryConditions.Heat.Adiabatic` | replaced by nothing: an unconnected port lets no heat through |
| `BoundaryConditions.Heat.Adiabatic_multi` | replaced by nothing: an unconnected port lets no heat through |
| `BoundaryConditions.Heat.Collector` | ported as `Collector` |
| `BoundaryConditions.Heat.Collector_2D` | ported as `Collector` |
| `BoundaryConditions.Heat.CounterFlow` | ported as the `counter_flow` of `HeatConductance` |
| `BoundaryConditions.Heat.HeatFlow` | ported as `FixedHeatFlow` |
| `BoundaryConditions.Heat.HeatFlow_multi` | ported as `FixedHeatFlow` with `n` |
| `BoundaryConditions.Heat.ParallelFlow` | replaced by the `n_parallel` of `Conduction`, `GenericPipe` and others |
| `BoundaryConditions.Heat.Temperature` | ported as `FixedTemperature` |
| `BoundaryConditions.Heat.Temperature_multi` | ported as `FixedTemperature` with `n` |
| `BoundaryConditions.Mass.AdiabaticMass` | replaced by nothing: an unconnected port lets no substance through |
| `BoundaryConditions.Mass.AdiabaticMass_multi` | replaced by nothing: an unconnected port lets no substance through |
| `BoundaryConditions.Mass.Concentration` | ported as `FixedConcentration` |
| `BoundaryConditions.Mass.Concentration_multi` | ported as `FixedConcentration` |
| `BoundaryConditions.Mass.CounterFlow` | ported as the `counter_flow` of `MassConductance` |
| `BoundaryConditions.Mass.MassFlow` | ported as `FixedMoleFlow` |
| `BoundaryConditions.Mass.MassFlow_multi` | ported as `FixedMoleFlow` |
| `BoundaryConditions.Mass.ParallelFlow` | replaced by the `n_parallel` of `Conduction` |
| `ClosureRelations.Geometry.ConductionIcons` | left out: pictures |
| `ClosureRelations.Geometry.Models.Cylinder_1D_r` | ported as `Cylinder` |
| `ClosureRelations.Geometry.Models.Cylinder_1D_theta` | ported as `Cylinder` |
| `ClosureRelations.Geometry.Models.Cylinder_1D_z` | ported as `Cylinder` |
| `ClosureRelations.Geometry.Models.Cylinder_2D_r_theta` | ported as `Cylinder` |
| `ClosureRelations.Geometry.Models.Cylinder_2D_r_z` | ported as `Cylinder`, for pipe walls also as part of `CylinderWall` |
| `ClosureRelations.Geometry.Models.Cylinder_2D_theta_z` | ported as `Cylinder` |
| `ClosureRelations.Geometry.Models.Cylinder_3D` | ported as `Cylinder` |
| `ClosureRelations.Geometry.Models.PartialGeometry_1D` | replaced by the function `volumes` and others for `Box`, `Cylinder` and `Sphere` |
| `ClosureRelations.Geometry.Models.PartialGeometry_2D` | replaced by the function `volumes` and others for `Box`, `Cylinder` and `Sphere` |
| `ClosureRelations.Geometry.Models.PartialGeometry_3D` | replaced by the function `volumes` and others for `Box`, `Cylinder` and `Sphere` |
| `ClosureRelations.Geometry.Models.Plane_1D` | ported as `Box` |
| `ClosureRelations.Geometry.Models.Plane_2D` | ported as `Box` |
| `ClosureRelations.Geometry.Models.Plane_3D` | ported as `Box` |
| `ClosureRelations.Geometry.Models.Sphere_1D_r` | ported as `Sphere` |
| `ClosureRelations.Geometry.Models.Sphere_1D_theta` | ported as `Sphere` |
| `ClosureRelations.Geometry.Models.Sphere_2D_r_phi` | ported as `Sphere` |
| `ClosureRelations.Geometry.Models.Sphere_2D_r_theta` | ported as `Sphere` |
| `ClosureRelations.Geometry.Models.Sphere_2D_theta_phi` | ported as `Sphere` |
| `ClosureRelations.Geometry.Models.Sphere_3D` | ported as `Sphere` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.ExternalFlow.Nu_BellDelaware_BaffledShell` | ported as `baffled_shell_nusselt` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.ExternalFlow.Nu_BriggsYoung_FlowAcrossFinnedTubeBanks` | ported as `nusselt_briggs_young` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.ExternalFlow.Nu_Grimison_FlowAcrossTubeBanks` | ported as `nusselt_grimison` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.ExternalFlow.LiquidMetal.Nu_Borishanskii` | ported as `nusselt_borishanskii` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.ExternalFlow.LiquidMetal.Nu_FFTF` | ported as `nusselt_kazimi_carelli` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.ExternalFlow.LiquidMetal.Nu_GraberRieger` | ported as `nusselt_graber_rieger` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.ExternalFlow.LiquidMetal.Nu_modifiedSchad` | ported as `nusselt_schad` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.FreeConvection.Nu_ChurchillChu_HorizontalCylinder` | ported as `nusselt_horizontal_cylinder` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.FreeConvection.Nu_ChurchillChu_VerticalPlate` | ported as `nusselt_vertical_plate` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.FreeConvection.Nu_Churchill_Sphere` | ported as `nusselt_sphere` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.FreeConvection.Nu_Hollands_HorizontalLayer` | ported as `nusselt_horizontal_layer` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.FreeConvection.Nu_RaithbyHollands_HorizontalPlate_Stable` | ported as `nusselt_plate_down` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.FreeConvection.Nu_RaithbyHollands_HorizontalPlate_Unstable` | ported as `nusselt_plate_up` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.FreeConvection.Nu_Wright_VerticalLayer` | ported as `nusselt_vertical_layer` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_DittusBoelter` | ported as `nusselt_dittus_boelter`, for heating only (exponent 0.4) |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_Laminar_Local_Developed_Circular` | ported as `nusselt_laminar_pipe` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_Laminar_Local_Developed_Rectangular` | ported as `nusselt_rectangle` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_LiquidMetal_Developed_Circular` | ported as `nusselt_liquid_metal_pipe` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_McCarthyWolf` | ported as `nusselt_mccarthy_wolf` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_Overall_Local_Developed_Circular` | replaced by `laminar_turbulent(Re, nusselt_laminar_pipe(...), nusselt_rough_pipe(...); Re_laminar = 2300, Re_turbulent = 10000)` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_SiederTate` | ported as `nusselt_sieder_tate` |
| `ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_Turbulent_Local_Developed` | ported as `nusselt_rough_pipe` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.CHF.Biasi_quality` | ported as `biasi_dryout_quality` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.CHF.EPRI_flux` | ported as `epri_critical_flux` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.CHF.EPRI_quality` | ported as `epri_dryout_quality` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.CHF.Konkov_quality` | ported as `konkov_dryout_quality` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.Condensation.alpha_CondensingWall` | ported as `condensing_wall` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.Condensation.alpha_NusseltTheory_Condensation` | ported as `nusselt_film_condensation` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.Condensation.alpha_Shah_Condensation` | ported as `shah_condensation` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.NucleateBoiling.alpha_Chen_TubeFlow` | ported as `chen_boiling` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.PostCHF.alpha_Groeneveld` | ported as `groeneveld_film` |
| `ClosureRelations.HeatTransfer.Functions.TwoPhase.PostCHF.alpha_GroeneveldDelorme` | ported as `groeneveld_delorme_film` |
| `ClosureRelations.HeatTransfer.Models.Alphas` | ported as `ConstantCoefficient` in `convection` |
| `ClosureRelations.HeatTransfer.Models.Alphas_TwoPhase_5Region` | ported as `BoilingTube` |
| `ClosureRelations.HeatTransfer.Models.FreeConvection` | ported as `free_convection` |
| `ClosureRelations.HeatTransfer.Models.Ideal` | replaced by `HeatConductance(UA = Inf)` |
| `ClosureRelations.HeatTransfer.Models.Nus` | ported as `Nusselt` in `convection` |
| `ClosureRelations.HeatTransfer.Models.Nus_SinglePhase_2Region` | replaced by `Nusselt` in `convection`, with `laminar_turbulent(f.Re, nusselt_laminar_pipe(...), nusselt_rough_pipe(...))` |
| `ClosureRelations.HeatTransfer.Models.PartialHeatTransfer` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.PartialIdeal` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.PartialSinglePhase` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.PartialTwoPhase` | replaced by `AbstractHeatTransfer` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Groeneveld2006LUT` | ported as `groeneveld_critical_flux` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_1` | ported as `groeneveld_factor` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_2` | ported as `groeneveld_factor` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_3` | ported as `groeneveld_factor` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_4` | ported as `groeneveld_factor` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_5` | ported as `groeneveld_factor` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_6` | ported as `groeneveld_factor` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_7` | ported as `groeneveld_factor` |
| `ClosureRelations.HeatTransfer.Models.Utilities.Internal.GroeneveldCorrectionFactors.K_8` | ported as `groeneveld_downflow_flux` |
| `ClosureRelations.MassTransfer.Functions.SinglePhase.ExternalFlow.Sh_Overall_Local_Developed_Sphere_Stempien` | ported as `sherwood_packed_spheres` |
| `ClosureRelations.MassTransfer.Functions.SinglePhase.InternalFlow.Sh_Laminar_Local_Developed_Circular_SiederTate` | ported as `sherwood_laminar_pipe` |
| `ClosureRelations.MassTransfer.Functions.SinglePhase.InternalFlow.Sh_Transition_Local_Developed_Circular_Whitaker` | ported as `sherwood_whitaker` |
| `ClosureRelations.MassTransfer.Functions.SinglePhase.InternalFlow.Sh_Turbulent_Local_Developed_Circular_DittusBoelter` | replaced by `nusselt_dittus_boelter` with the Schmidt number |
| `ClosureRelations.MassTransfer.Models.AlphasM` | ported as `MassTransfer(; alpha)` |
| `ClosureRelations.MassTransfer.Models.Ideal` | replaced by `MassTransfer(alpha = ...)` with a very large number, such as 1.0e4 m/s |
| `ClosureRelations.MassTransfer.Models.PartialIdeal` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.PartialMassTransfer` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.PartialSinglePhase` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.PartialTwoPhase` | left out: a law is a value, see ADR 3 |
| `ClosureRelations.MassTransfer.Models.Shs` | ported as `MassTransfer(; sherwood, diffusion)`; one surface. For a second one give its flow as `trace_gen` |
| `ClosureRelations.MassTransfer.Models.Shs_SinglePhase_Overall` | ported as `MassTransfer(; sherwood, diffusion)`; one surface. For a second one give its flow as `trace_gen` |
| `DiscretizedModels.Conduction_1D` | ported as `Conduction` |
| `DiscretizedModels.Conduction_2D` | ported as `Conduction`, for pipe walls also as `CylinderWall` |
| `DiscretizedModels.Conduction_3D` | ported as `Conduction` |
| `DiscretizedModels.HMTransfer_1D` | ported as `Conduction` |
| `DiscretizedModels.HMTransfer_2D` | ported as `Conduction` |
| `DiscretizedModels.HMTransfer_3D` | ported as `Conduction` |
| `DiscretizedModels.BaseClasses.ParabolicFluxLine` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_1.ArrheniusMassDiffusionCoefficient` | ported as the `diffusing` of `Conduction`: a number, an `Arrhenius` or any function of the temperature |
| `DiscretizedModels.BaseClasses.Dimensions_1.BackwardDifferenceMass_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_1.BackwardDifference_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_1.ForwardDifferenceMass_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_1.ForwardDifference_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_1.GenericHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_1.GenericMassDiffusionCoefficient` | ported as the `diffusing` of `Conduction`: a number, an `Arrhenius` or any function of the temperature |
| `DiscretizedModels.BaseClasses.Dimensions_1.GenericMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_1.OhmicHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_1.ParabolicFlux` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_1.ParabolicFluxMass` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_1.PartialDistributedFlow` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_1.PartialDistributedMassFlow` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_1.PartialDistributedVolume` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_1.PartialInternalHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_1.PartialInternalMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_1.PartialMassDiffusionCoefficient` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_1.Summary` | replaced by reading the variables of the solution |
| `DiscretizedModels.BaseClasses.Dimensions_1.TotalHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_1.VolumetricHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_1.VolumetricMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_2.ForwardDifferenceMass_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_2.ForwardDifference_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_2.GenericHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_2.GenericMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_2.OhmicHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_2.ParabolicFlux` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_2.ParabolicFluxMass` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_2.PartialDistributedFlow` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_2.PartialDistributedMassFlow` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_2.PartialDistributedVolume` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_2.PartialInternalHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_2.PartialInternalMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_2.Summary` | replaced by reading the variables of the solution |
| `DiscretizedModels.BaseClasses.Dimensions_2.TotalHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_2.VolumetricHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_2.VolumetricMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_3.ForwardDifferenceMass_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_3.ForwardDifference_1O` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_3.GenericHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_3.GenericMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_3.OhmicHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_3.ParabolicFlux` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_3.ParabolicFluxMass` | replaced by the scheme of `Conduction`, exact for steady walls with heat flow in one direction |
| `DiscretizedModels.BaseClasses.Dimensions_3.PartialDistributedFlow` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_3.PartialDistributedMassFlow` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_3.PartialDistributedVolume` | replaced by the body of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_3.PartialInternalHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_3.PartialInternalMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Dimensions_3.Summary` | replaced by reading the variables of the solution |
| `DiscretizedModels.BaseClasses.Dimensions_3.TotalHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_3.VolumetricHeatGeneration` | ported as the `q` of `Conduction`, per volume. A total `Q`, the same in each cell: `q = Q / (n_parallel * length(V)) ./ V` with `V = solid_volume(geometry, n)`. Current: `q = T -> j^2 * resistivity(T)` |
| `DiscretizedModels.BaseClasses.Dimensions_3.VolumetricMassGeneration` | ported as the `source` of `Conduction` |
| `DiscretizedModels.BaseClasses.Functions.emptyZoneShares` | replaced by a zone that is a billionth wider in `SharedArea` |
| `DiscretizedModels.BaseClasses.Functions.fluxMoments` | ported as the function `line_matrix` |
| `DiscretizedModels.BaseClasses.Functions.parabolicFluxMatrix` | ported as the function `line_matrix` |
| `DiscretizedModels.BaseClasses.Functions.parabolicFluxWeights` | ported as the function `line_matrix` |
| `DiscretizedModels.ClassicalMethod.Cylinder_FD` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.BoundaryConditions.Adiabatic_FD` | replaced by leaving the face out of the `ports` of `Conduction` |
| `DiscretizedModels.ClassicalMethod.BoundaryConditions.Convection_FD` | replaced by `HeatConductance` |
| `DiscretizedModels.ClassicalMethod.BoundaryConditions.Convection_constantArea_2DCyl` | replaced by `HeatConductance` |
| `DiscretizedModels.ClassicalMethod.BoundaryConditions.FixedTemperature_FD` | replaced by `FixedTemperature` |
| `DiscretizedModels.ClassicalMethod.Cylindrical.BaseClasses.Partial_BaseFDCond_Cylinder` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Cylindrical.BaseClasses.Partial_FDCond_Cylinder` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Cylindrical.SolutionMethods.AxVolCentered_1DAxial` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Cylindrical.SolutionMethods.AxVolCentered_1DRadial` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Cylindrical.SolutionMethods.AxVolCentered_2D` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Cylindrical.SolutionMethods.NodeCentered_1DAxial` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Cylindrical.SolutionMethods.NodeCentered_1DRadial` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Cylindrical.SolutionMethods.NodeCentered_2D` | replaced by `Conduction` with a `Cylinder`: one scheme, whose cells keep the heat |
| `DiscretizedModels.ClassicalMethod.Interfaces.AxPowTOAxVolHeat` | replaced by an array for the `q` of `Conduction`, and its `n_parallel` |
| `DiscretizedModels.ClassicalMethod.Interfaces.AxialPowToNodeVolHeat_2DCyl` | replaced by an array for the `q` of `Conduction`, and its `n_parallel` |
| `DiscretizedModels.ClassicalMethod.Interfaces.NodeToVolumeHeatPort` | replaced by `connect`: cells have no nodes at their edges |
| `DiscretizedModels.ClassicalMethod.Interfaces.ScalePower` | replaced by an array for the `q` of `Conduction`, and its `n_parallel` |
| `DiscretizedModels.ClassicalMethod.Interfaces.VariableArea` | ported as `SharedArea` |
| `DiscretizedModels.ModelicaMethod.Conduction_123D` | replaced by `Conduction` |
| `DiscretizedModels.ModelicaMethod.Conduction_12D` | replaced by `Conduction` |
| `DiscretizedModels.ModelicaMethod.Conduction_1D` | replaced by `Conduction` |
| `FinEfficiency.GenericFin` | ported as `UniformFin` |
| `FinEfficiency.RectangleAnnular` | ported as `AnnularFin` |
| `FinEfficiency.SpineRectangular` | ported as `PinFin` |
| `FinEfficiency.SpineTriangular` | ported as `PinFin` |
| `FinEfficiency.StraightParabolic` | ported as `StraightFin` |
| `FinEfficiency.StraightRectangular` | ported as `StraightFin` |
| `FinEfficiency.StraightTriangular` | ported as `StraightFin` |
| `FinEfficiency.BaseClasses.PartialFinEfficiency` | replaced by the function `fin_efficiency` |
| `Interfaces.HeatPort` | ported as `HeatPort` |
| `Interfaces.HeatPort_Flow` | ported as `HeatPort` |
| `Interfaces.HeatPort_State` | ported as `HeatPort` |
| `Interfaces.HeatPorts_Flow` | ported as `HeatPort` |
| `Interfaces.HeatPorts_State` | ported as `HeatPort` |
| `Interfaces.MolePort` | ported as `MolePort` |
| `Interfaces.MolePort_Flow` | ported as `MolePort` |
| `Interfaces.MolePort_State` | ported as `MolePort` |
| `Interfaces.MolePorts_Flow` | ported as `MolePort` |
| `Interfaces.MolePorts_State` | ported as `MolePort` |
| `Interfaces.Records.EnergyDynamics` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.Material_solid` | replaced by variables of the component |
| `Interfaces.Records.Volume_solid` | replaced by variables of the component |
| `Interfaces.Records.nodes` | replaced by variables of the component |
| `Interfaces.Records.InitialConditions.DistributedVolume_solid` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.DistributedVolume_solid1D` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.DistributedVolume_solid2D` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.DistributedVolume_solid3D` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.BaseClasses.T` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.BaseClasses.T_ab` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.BaseClasses.Ts` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.BaseClasses.Ts1D` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.BaseClasses.Ts2D` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.BaseClasses.Ts3D` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Interfaces.Records.InitialConditions.BaseClasses.Ts3Dold` | replaced by the `start` of a component: `FixedStart` or `SteadyStart` |
| `Resistances.Heat.Contact` | replaced by `HeatConductance(R = r / A)`, with `r` in m²K/W |
| `Resistances.Heat.Convection` | replaced by `HeatConductance(UA = alpha * A)` |
| `Resistances.Heat.ConvectionMedia` | ported as the function `convection` for the `UA` of a `HeatConductance` |
| `Resistances.Heat.ConvectionMediaSimple` | ported as the function `convection` for the `UA` of a `HeatConductance` |
| `Resistances.Heat.ConvectionMedia_singleNode` | ported as the function `convection` for the `UA` of a `HeatConductance` |
| `Resistances.Heat.Cylinder` | replaced by `HeatConductance(UA = conductance(geometry, lambda))` |
| `Resistances.Heat.Fin` | replaced by `HeatConductance(UA = alpha * fin_efficiency(fin, alpha, lambda) * n * fin_area(fin))`, like there without the free wall |
| `Resistances.Heat.GasLayer` | ported as the function `gas_layer` for the `UA` of a `HeatConductance` |
| `Resistances.Heat.Plane` | replaced by `HeatConductance(UA = conductance(geometry, lambda))` |
| `Resistances.Heat.Radiation` | ported as `Radiation` |
| `Resistances.Heat.SemiInfinitePlane` | replaced by `HeatConductance(UA = lambda * A / sqrt(pi * a * (t + 1e-3)))`, with `a` the thermal diffusivity |
| `Resistances.Heat.Specified_Resistance` | ported as `HeatConductance` |
| `Resistances.Heat.Sphere` | replaced by `HeatConductance(UA = conductance(geometry, lambda))` |
| `Resistances.Heat.BaseClasses.PartialResistance` | replaced by the two ports of each resistance |
| `Resistances.Mass.Convection` | replaced by `MassConductance(KA = alpha * A)` |
| `Resistances.Mass.ConvectionMedia` | replaced by `MassConductance` with one of the `sherwood_...` functions |
| `Resistances.Mass.Cylinder` | replaced by `MassConductance(KA = conductance(geometry, D))` |
| `Resistances.Mass.Plane` | replaced by `MassConductance(KA = conductance(geometry, D))` |
| `Resistances.Mass.SolubilityInterface` | ported as `SolubilityInterface` |
| `Resistances.Mass.SolubilityInterface_finiteRate` | ported as `SolubilityInterface` |
| `Resistances.Mass.Specified_Resistance` | ported as `MassConductance` |
| `Resistances.Mass.Sphere` | replaced by `MassConductance(KA = conductance(geometry, D))` |
| `Resistances.Mass.BaseClasses.PartialResistance` | replaced by the two ports of each resistance |
| `Sensors.HeatFlowRate` | replaced by reading the variable, see the guide |
| `Sensors.RelativeTemperature` | replaced by reading the variable, see the guide |
| `Sensors.Temperature` | replaced by reading the variable, see the guide |
| `Sensors.BaseClasses.PartialAbsoluteSensor` | replaced by reading the variable, see the guide |
| `Sensors.BaseClasses.PartialRelativeIcon_withValueIndicator` | left out: pictures |
| `Sensors.BaseClasses.PartialRelativeSensor` | replaced by reading the variable, see the guide |
| `Sensors.BaseClasses.PartialRotationIcon_withValueIndicator` | left out: pictures |
| `Sensors.BaseClasses.PartialTwoPortSensor` | replaced by reading the variable, see the guide |
| `Volumes.SimpleWall` | replaced by `Conduction` with one cell, whose temperature is the mean of the wall, not that halfway between two equal resistances; a `HeatCapacitor` between two `HeatConductance` gives that |
| `Volumes.SimpleWall_Cylinder` | replaced by `Conduction` with one cell, whose temperature is the mean of the wall, not that halfway between two equal resistances; a `HeatCapacitor` between two `HeatConductance` gives that |
| `Volumes.SimpleWall_noMedia` | replaced by `HeatCapacitor` between two `HeatConductance(UA = 2 / R)` |
| `Volumes.UnitVolume` | ported as `HeatCapacitor`, whose `C` may depend on its temperature |
| `Volumes.UnitVolume_wTraceMass` | ported as `Conduction` with one cell |
| `Volumes.UnitVolume_wTraceMass_withMedia` | ported as `Conduction` with one cell |
| `Volumes.UnitVolume_withMedia` | ported as `HeatCapacitor`, whose `C` may depend on its temperature_withMedia |
| `Volumes.BaseClasses.PartialVolume` | replaced by the body of each component |
| `Volumes.BaseClasses.PartialVolume_noMedia` | replaced by the body of each component |

## HeatExchangers

| Class | Here |
|:--|:--|
| `EffectivenessNTU_HX` | ported as `EffectivenessHX` |
| `GenericDistributed_HX` | ported as `HeatExchanger`; without a second heated surface in the shell |
| `GenericDistributed_HX_Rwall` | replaced by `HeatExchanger`; its wall always stores heat |
| `GenericDistributed_HX_withMass` | replaced by two `GenericPipe`s with `mass_transfer` and a `Conduction` with `diffusing` between them |
| `LMTD_HX_A` | replaced by `log_mean`, or `transfer_units` for the area |
| `LMTD_HX_Q` | replaced by `EffectivenessHX`, which gives the same heat flow if the heat capacities are constant, apart from the smoothing |
| `LMTD_HX_UA` | replaced by `log_mean`, or `transfer_units` |
| `Simple_HX` | ported as `SimpleHX` |
| `Simple_HX_A` | ported as `SimpleHX`, with `UA` from the area and both coefficients |
| `UAdT_lm` | replaced by `log_mean` |
| `BaseClasses.InitialConditions` | replaced by `start` of each side |
| `BaseClasses.Partial_LMTD_HX` | left out |
| `BaseClasses.Summary` | replaced by `Q_flow_tube` and `Q_flow_shell` |
| `ClosureRelations.Models.EffectivenessNTU_Relations.ConcentricTube` | ported as `effectiveness` and `transfer_units` with `CounterFlow` or `ParallelFlow` |
| `ClosureRelations.Models.EffectivenessNTU_Relations.Crossflow` | ported as `effectiveness` and `transfer_units` with `CrossFlow` |
| `ClosureRelations.Models.EffectivenessNTU_Relations.PartialEffectivenessNTU` | left out |
| `ClosureRelations.Models.EffectivenessNTU_Relations.PartialMethod` | left out |
| `ClosureRelations.Models.EffectivenessNTU_Relations.ShellAndTube` | ported as `effectiveness` and `transfer_units` with `ShellPasses` |
| `Components.WallAndInsulationHX` | ported as `PipeWithWall` with a tuple for `material` and `thickness`; for heat made in the wall join a `GenericPipe` to `Conduction` |
| `Sizing.Sizing_EffectivenessNTU` | replaced by `transfer_units` |
| `Sizing.Records.EffectivenessNTU_CalcType.Option1` | left out |
| `Sizing.Records.EffectivenessNTU_CalcType.Option2` | left out |
| `Sizing.Records.EffectivenessNTU_CalcType.PartialCalcType` | left out |
| `Utilities.Functions.LMTD` | replaced by `log_mean` |
| `Utilities.Functions.UA` | left out: `1 / sum(R)` in a row, `sum(1 ./ R)` side by side, without the zeros |
| `Utilities.Functions.logMean` | ported as `log_mean`, not smoothed |
| `Utilities.Functions.logMean_der` | left out: derivatives are automatic |

## Media

| Class | Here |
|:--|:--|
| `BaseProperties1Phase` | replaced by `fluid_state` |
| `BaseProperties2Phase` | replaced by `saturation_state` |
| `MediaProps1Phase` | replaced by `fluid_state` |
| `ClosureModels.HenrysLawCoefficient.Models.ArrheniusEquation` | ported as `Arrhenius`, its data as `HENRY` |
| `ClosureModels.HenrysLawCoefficient.Models.ExponentialInverseTemperature` | replaced by a function of the temperature |
| `ClosureModels.HenrysLawCoefficient.Models.ExponentialTemperature` | replaced by a function of the temperature, its data in `HENRY` |
| `ClosureModels.HenrysLawCoefficient.Models.ExponentialTemperature_withT_reference` | replaced by a function of the temperature |
| `ClosureModels.HenrysLawCoefficient.Models.GenericCoefficient` | replaced by a function of the temperature |
| `ClosureModels.HenrysLawCoefficient.Models.PartialHenrysLawCoefficient` | replaced by a function of the temperature |
| `ClosureModels.MassDiffusionCoefficient.Models.ArrheniusEquation` | ported as `Arrhenius`, its data as `DIFFUSION` |
| `ClosureModels.MassDiffusionCoefficient.Models.GenericCoefficient` | replaced by a function of the temperature |
| `ClosureModels.MassDiffusionCoefficient.Models.PartialMassDiffusionCoefficient` | replaced by a function of the temperature |
| `ClosureModels.MassDiffusionCoefficient.Models.PowerLawTemperature` | replaced by a function of the temperature, its data in `DIFFUSION` |
| `ClosureModels.SievertsLawCoefficient.Models.ArrheniusEquation` | ported as `Arrhenius`, its data as `SIEVERTS` |
| `ClosureModels.SievertsLawCoefficient.Models.GenericCoefficient` | replaced by a function of the temperature |
| `ClosureModels.SievertsLawCoefficient.Models.PartialSievertsLawCoefficient` | replaced by a function of the temperature |
| `Fluids.DOWTHERM.Utilities_DOWTHERM_A.cp_T` | ported in `DowthermA` |
| `Fluids.DOWTHERM.Utilities_DOWTHERM_A.d_T` | ported in `DowthermA` |
| `Fluids.DOWTHERM.Utilities_DOWTHERM_A.eta_T` | ported in `DowthermA` |
| `Fluids.DOWTHERM.Utilities_DOWTHERM_A.lambda_T` | ported in `DowthermA` |
| `Fluids.EthyleneGlycol.Utilities_EthyleneGlycol_50_Water.cp_T` | ported in `EthyleneGlycol50` |
| `Fluids.EthyleneGlycol.Utilities_EthyleneGlycol_50_Water.d_T` | ported in `EthyleneGlycol50` |
| `Fluids.EthyleneGlycol.Utilities_EthyleneGlycol_50_Water.eta_T` | ported in `EthyleneGlycol50` |
| `Fluids.EthyleneGlycol.Utilities_EthyleneGlycol_50_Water.lambda_T` | ported in `EthyleneGlycol50` |
| `Fluids.FLiBe.Utilities_12Th_05U.cp_T` | ported in `FLiBe(fuel = :thorium)` |
| `Fluids.FLiBe.Utilities_12Th_05U.d_T` | ported in `FLiBe(fuel = :thorium)` |
| `Fluids.FLiBe.Utilities_12Th_05U.eta_T` | ported in `FLiBe(fuel = :thorium)` |
| `Fluids.FLiBe.Utilities_12Th_05U.lambda_T` | ported in `FLiBe(fuel = :thorium)` |
| `Fluids.FLiBe.Utilities_64LiF_30BeF2_5ZrF4_1UF4_CrFeNi.cp_T` | ported in `FLiBe(fuel = :MSRE)` |
| `Fluids.FLiBe.Utilities_64LiF_30BeF2_5ZrF4_1UF4_CrFeNi.d_T` | ported in `FLiBe(fuel = :MSRE)` |
| `Fluids.FLiBe.Utilities_64LiF_30BeF2_5ZrF4_1UF4_CrFeNi.eta_T` | ported in `FLiBe(fuel = :MSRE)` |
| `Fluids.FLiBe.Utilities_64LiF_30BeF2_5ZrF4_1UF4_CrFeNi.lambda_T` | ported in `FLiBe(fuel = :MSRE)` |
| `Fluids.FLiBe.Utilities_9999Li7.cp_T` | ported in `FLiBe(fuel = :none_TM3832)` |
| `Fluids.FLiBe.Utilities_9999Li7.d_T` | ported in `FLiBe(fuel = :none_TM3832)` |
| `Fluids.FLiBe.Utilities_9999Li7.eta_T` | ported in `FLiBe(fuel = :none_TM3832)` |
| `Fluids.FLiBe.Utilities_9999Li7.lambda_T` | ported in `FLiBe(fuel = :none_TM3832)` |
| `Fluids.FLiBe.Utilities_FLiBe.cp_T` | ported in `FLiBe` |
| `Fluids.FLiBe.Utilities_FLiBe.d_T` | ported in `FLiBe` |
| `Fluids.FLiBe.Utilities_FLiBe.eta_T` | ported in `FLiBe` |
| `Fluids.FLiBe.Utilities_FLiBe.lambda_T` | ported in `FLiBe` |
| `Fluids.FLiNaK.Utilities.cp_T` | ported in `FLiNaK` |
| `Fluids.FLiNaK.Utilities.d_T` | ported in `FLiNaK` |
| `Fluids.FLiNaK.Utilities.eta_T` | ported in `FLiNaK` |
| `Fluids.FLiNaK.Utilities.lambda_T` | ported in `FLiNaK` |
| `Fluids.KClMgCl2.Utilities_67_33.cp_T` | ported in `KClMgCl2` |
| `Fluids.KClMgCl2.Utilities_67_33.d_T` | ported in `KClMgCl2` |
| `Fluids.KClMgCl2.Utilities_67_33.eta_T` | ported in `KClMgCl2` |
| `Fluids.KClMgCl2.Utilities_67_33.lambda_T` | ported in `KClMgCl2` |
| `Fluids.KFZrF4.Utilities.cp_T` | ported in `KFZrF4` |
| `Fluids.KFZrF4.Utilities.d_T` | ported in `KFZrF4` |
| `Fluids.KFZrF4.Utilities.eta_T` | ported in `KFZrF4` |
| `Fluids.KFZrF4.Utilities.lambda_T` | ported in `KFZrF4` |
| `Fluids.NaClKClMgCl2.Utilities_30_20_50.cp_T` | ported in `NaClKClMgCl2` |
| `Fluids.NaClKClMgCl2.Utilities_30_20_50.d_T` | ported in `NaClKClMgCl2` |
| `Fluids.NaClKClMgCl2.Utilities_30_20_50.eta_T` | ported in `NaClKClMgCl2` |
| `Fluids.NaClKClMgCl2.Utilities_30_20_50.lambda_T` | ported in `NaClKClMgCl2` |
| `Fluids.NaFZrF4.Utilities.cp_T` | ported in `NaFZrF4` |
| `Fluids.NaFZrF4.Utilities.d_T` | ported in `NaFZrF4` |
| `Fluids.NaFZrF4.Utilities.eta_T` | ported in `NaFZrF4` |
| `Fluids.NaFZrF4.Utilities.lambda_T` | ported in `NaFZrF4` |
| `Fluids.NaK.Utilities_22_78.cp_T` | ported in `NaK` |
| `Fluids.NaK.Utilities_22_78.d_T` | ported in `NaK` |
| `Fluids.NaK.Utilities_22_78.eta_T` | ported in `NaK` |
| `Fluids.NaK.Utilities_22_78.lambda_T` | ported in `NaK` |
| `Fluids.NaNO3KNO3.Utilities_NaNO3KNO3_6040mass.cp_T` | ported in `SolarSalt` |
| `Fluids.NaNO3KNO3.Utilities_NaNO3KNO3_6040mass.d_T` | ported in `SolarSalt` |
| `Fluids.NaNO3KNO3.Utilities_NaNO3KNO3_6040mass.eta_T` | ported in `SolarSalt` |
| `Fluids.NaNO3KNO3.Utilities_NaNO3KNO3_6040mass.lambda_T` | ported in `SolarSalt` |
| `Fluids.Sodium.Utilities.cp_T` | ported in `Sodium` |
| `Fluids.Sodium.Utilities.d_T` | ported in `Sodium` |
| `Fluids.Sodium.Utilities.eta_T` | ported in `Sodium` |
| `Fluids.Sodium.Utilities.lambda_T` | ported in `Sodium` |
| `Fluids.Therminol_66.Utilities_Therminol_66.cp_T` | ported in `Therminol66` |
| `Fluids.Therminol_66.Utilities_Therminol_66.d_T` | ported in `Therminol66` |
| `Fluids.Therminol_66.Utilities_Therminol_66.eta_T` | ported in `Therminol66` |
| `Fluids.Therminol_66.Utilities_Therminol_66.lambda_T` | ported in `Therminol66` |
| `Fluids.Therminol_66.Utilities_Therminol_66.vaporPressure_T` | ported as `vapor_pressure_therminol66` |
| `Fluids.Water.Utilities_WaterHot.cp_T` | replaced by `Water` |
| `Fluids.Water.Utilities_WaterHot.d_T` | replaced by `Water` |
| `Fluids.Water.Utilities_WaterHot.eta_T` | replaced by `Water` |
| `Fluids.Water.Utilities_WaterHot.lambda_T` | replaced by `Water` |
| `IdealGases.Common.Functions.thermalConductivity_HeXe` | ported in `HeliumXenon` |
| `Interfaces.Fluids.PartialLinearFluid.T_ph` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.PartialLinearFluid.T_ps` | replaced by `isentropic_enthalpy`: no component needs the entropy itself |
| `Interfaces.Fluids.PartialMedium.MassFlowRate` | left out: a type |
| `Interfaces.Fluids.PartialMedium.beta` | replaced by `rho_h` and `rho_p` of `fluid_state` |
| `Interfaces.Fluids.PartialMedium.heatCapacity_cp` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.PartialMedium.heatCapacity_cv` | left out: nothing uses it |
| `Interfaces.Fluids.PartialMedium.kappa` | replaced by `rho_h` and `rho_p` of `fluid_state` |
| `Interfaces.Fluids.PartialSimpleMedium_other.density_T` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.PartialSimpleMedium_other.density_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.PartialSimpleMedium_other.dynamicViscosity_T` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.PartialSimpleMedium_other.dynamicViscosity_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.PartialSimpleMedium_other.specificHeatCapacityCp_T` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.PartialSimpleMedium_other.specificHeatCapacityCp_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.PartialSimpleMedium_other.specificHeatCapacityCp_h` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.PartialSimpleMedium_other.specificHeatCapacityCp_h_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.PartialSimpleMedium_other.specificHeatCapacityCv_T` | left out: nothing uses it |
| `Interfaces.Fluids.PartialSimpleMedium_other.specificHeatCapacityCv_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.PartialSimpleMedium_other.temperature_s` | replaced by `isentropic_enthalpy`: no component needs the entropy itself |
| `Interfaces.Fluids.PartialSimpleMedium_other.temperature_s_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.PartialSimpleMedium_other.thermalConductivity_T` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.PartialSimpleMedium_other.thermalConductivity_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.PartialSimpleMedium_other.velocityOfSound_T` | left out: nothing uses it |
| `Interfaces.Fluids.PartialSimpleMedium_other.velocityOfSound_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.TableBased.T_ph` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.TableBased.T_ps` | replaced by `isentropic_enthalpy`: no component needs the entropy itself |
| `Interfaces.Fluids.TableBased.density_T` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.TableBased.h_T` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.TableBased.h_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.TableBased.h_pT` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.TableBased.invertTemp` | left out: it is for tables over 1/T |
| `Interfaces.Fluids.TableBased.s_T` | replaced by `isentropic_enthalpy`: no component needs the entropy itself |
| `Interfaces.Fluids.TableBased.s_T_der` | replaced by automatic differentiation |
| `Interfaces.Fluids.TableBased.setState_pT` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.TableBased.setState_ph` | ported in `Liquid`, by `fluid_state` and `enthalpy` |
| `Interfaces.Fluids.TableBased.setState_ps` | replaced by `isentropic_enthalpy`: no component needs the entropy itself |
| `Interfaces.Solids.Polynomials_Temp.derivative` | replaced by automatic differentiation |
| `Interfaces.Solids.Polynomials_Temp.derivativeValue` | replaced by automatic differentiation |
| `Interfaces.Solids.Polynomials_Temp.derivativeValue_der` | replaced by automatic differentiation |
| `Interfaces.Solids.Polynomials_Temp.evaluate` | replaced by `evalpoly` |
| `Interfaces.Solids.Polynomials_Temp.evaluateWithRange` | left out: it goes on along the tangent outside its range. The solids here keep the value at the end of their range, the liquids use `evalpoly` |
| `Interfaces.Solids.Polynomials_Temp.evaluateWithRange_der` | left out, as the function |
| `Interfaces.Solids.Polynomials_Temp.evaluate_der` | replaced by automatic differentiation |
| `Interfaces.Solids.Polynomials_Temp.fitting` | replaced by `\\` on a matrix of powers, as in `EngineOil` |
| `Interfaces.Solids.Polynomials_Temp.integral` | ported in `Liquid`, for the enthalpy |
| `Interfaces.Solids.Polynomials_Temp.integralValue` | ported in `Liquid`, for the enthalpy |
| `Interfaces.Solids.Polynomials_Temp.integralValue_der` | replaced by automatic differentiation |
| `Interfaces.Solids.Polynomials_Temp.secondDerivativeValue` | replaced by automatic differentiation |

## Nuclear

| Class | Here |
|:--|:--|
| `ClosureRelations.Geometry.Models.CoreSubchannels.Assembly` | ported as `RodDuct`, without the half, third and sixth of a hexagon |
| `ClosureRelations.Geometry.Models.CoreSubchannels.Generic` | replaced by `Shell` with `area` and `hydraulic_diameter` |
| `ClosureRelations.Geometry.Models.CoreSubchannels.SquareSubChannel` | ported as `RodLattice`, the channel in the centre |
| `ClosureRelations.Geometry.Models.CoreSubchannels.TriangularSubChannel` | ported as `RodLattice`, the channel in the centre, for a whole rod and not half a one, without a wire |
| `CoreSubchannels.Regions_1` | ported as `CoreChannel`, without the heat through a duct wall and the reactivity of absorbers in the coolant |
| `CoreSubchannels.Regions_2` | ported as `CoreChannel` |
| `CoreSubchannels.Regions_3` | ported as `CoreChannel` |
| `DoseCalculations.Dose_AlphaBetaTissue` | ported as `tissue_dose_rate` |
| `DoseCalculations.Dose_ChargedParticleBeam` | ported as `beam_dose_rate` |
| `DoseCalculations.Dose_GammaPointSource` | ported as `gamma_dose_rate` |
| `FuelModels.Regions_1_FD2DCyl` | ported as `FuelRod` |
| `FuelModels.Regions_2_FD2DCyl` | ported as `FuelRod` |
| `FuelModels.Regions_3_FD2DCyl` | ported as `FuelRod` |
| `PowerProfiles.GenericPowerProfile` | replaced by `shares` of `CoreChannel` |
| `ReactorKinetics.PointKinetics_L1_atomBased_external` | ported as `FlowingFuel` |
| `ReactorKinetics.PointKinetics_L1_powerBased` | ported as `PointKinetics` |
| `ReactorKinetics.Data.summary_traceSubstances` | replaced by `merge` of `Nuclides` |
| `ReactorKinetics.Data.CorrosionProducts.PartialCorrosionProduct` | left out: an empty list of names |
| `ReactorKinetics.Data.CorrosionProducts.corrosionProduct_0` | left out: an empty list of names |
| `ReactorKinetics.Data.CorrosionProducts.corrosionProduct_1_Cr` | replaced by a name in `WithTraces`: the record has no data |
| `ReactorKinetics.Data.DecayHeat.PartialDecayHeat_powerBased` | replaced by `DecayHeat` |
| `ReactorKinetics.Data.DecayHeat.decayHeat_0` | replaced by `nothing` |
| `ReactorKinetics.Data.DecayHeat.decayHeat_11_TRACEdefault` | ported as `TRACE_DECAY_HEAT` |
| `ReactorKinetics.Data.DecayHeat.decayHeat_94_ANS` | ported as `ans_decay_heat` |
| `ReactorKinetics.Data.FissionProducts.PartialFissionProduct` | replaced by `Nuclides` |
| `ReactorKinetics.Data.FissionProducts.fissionProducts_0` | replaced by `nothing` |
| `ReactorKinetics.Data.FissionProducts.fissionProducts_91_U235_Pu239` | ported as `fission_products_91` |
| `ReactorKinetics.Data.FissionProducts.fissionProducts_H3TeIXe_U235` | replaced by `merge(TRITIUM, iodine_and_xenon())` |
| `ReactorKinetics.Data.FissionProducts.fissionProducts_TeIXe_U235` | ported as `iodine_and_xenon` |
| `ReactorKinetics.Data.FissionProducts.fissionProducts_cut6_U235_Pu239` | ported as `fission_products_lumped` |
| `ReactorKinetics.Data.FissionProducts.fissionProducts_test` | left out: made-up data for a test |
| `ReactorKinetics.Data.PrecursorGroups.PartialPrecursorGroup` | replaced by `PrecursorGroups` |
| `ReactorKinetics.Data.PrecursorGroups.PartialPrecursorGroup_betas` | replaced by `PrecursorGroups` |
| `ReactorKinetics.Data.PrecursorGroups.precursorGroups_1_userDefined` | replaced by `PrecursorGroups` |
| `ReactorKinetics.Data.PrecursorGroups.precursorGroups_6_FLiBeFueledSalt` | ported as `FLIBE_PRECURSORS` |
| `ReactorKinetics.Data.PrecursorGroups.precursorGroups_6_TRACEdefault` | ported as `TRACE_PRECURSORS` |
| `ReactorKinetics.Data.Tritium.FLiBe` | ported as `FLIBE_ACTIVATION` and `TRITIUM` |
| `ReactorKinetics.Data.Tritium.PartialTritium` | replaced by `Nuclides` |
| `ReactorKinetics.Data.Tritium.tritium_0` | left out: an empty list |
| `ReactorKinetics.Functions.Initial_FissionProducts` | replaced by the start of `PointKinetics` |
| `ReactorKinetics.Functions.Initial_powerBased_powerHistory` | ported as `after_history` |
| `ReactorKinetics.Functions.normalizedShares` | replaced by `shares` of `CoreChannel`, `PrecursorGroups` |
| `ReactorKinetics.Reactivity.FissionProducts` | ported as `nuclides` of `PointKinetics` |
| `ReactorKinetics.Reactivity.FissionProducts_externalBalance_withTritium` | ported as `nuclides` of `FlowingFuel` |
| `ReactorKinetics.Reactivity.FissionProducts_externalBalance_withTritium_withDecayHeat` | ported as `nuclides` of `FlowingFuel` |
| `ReactorKinetics.Reactivity.FissionProducts_withDecayHeat` | ported as `nuclides` of `PointKinetics` |
| `ReactorKinetics.Reactivity.TraceSubstances` | ported as `absorbers` of `CoreChannel`; in `FlowingFuel` they are `nuclides` |
| `ReactorKinetics.SparseMatrix.PointKinetics_L1_atomBased_external_sparseMatrix` | ported as `FlowingFuel` |
| `ReactorKinetics.SparseMatrix.PointKinetics_L1_powerBased_sparseMatrix` | replaced by `PointKinetics(; nuclides)` with the fuel in the list; the reactivity of the nuclides counts from the start, there it is absolute, as in `FlowingFuel` here |
| `ReactorKinetics.SparseMatrix.Data.Isotopes.Isotopes_TeIXeU` | ported as `URANIUM_XENON` |
| `ReactorKinetics.SparseMatrix.Data.Isotopes.Isotopes_null` | left out: a placeholder with one made-up isotope |
| `ReactorKinetics.SparseMatrix.Data.Isotopes.PartialIsotopes` | replaced by `Nuclides` |
| `ReactorKinetics.SparseMatrix.Functions.Initial_FissionProducts` | ported as `equilibrium` |
| `ReactorKinetics.SparseMatrix.Functions.Initial_FissionProducts_Test` | left out: a test |
| `ReactorKinetics.SparseMatrix.Functions.fissileAmount` | left out: a message only |
| `ReactorKinetics.SparseMatrix.Reactivity.Isotopes.Distributed.Isotopes_external_sparseMatrix` | ported as `nuclides` of `FlowingFuel` |
| `ReactorKinetics.SparseMatrix.Reactivity.Isotopes.Distributed.Isotopes_external_withDecayHeat_sparseMatrix` | ported as `nuclides` of `FlowingFuel` |
| `ReactorKinetics.SparseMatrix.Reactivity.Isotopes.Distributed.PartialIsotopesExternal` | ported as `nuclides` of `FlowingFuel` |
| `ReactorKinetics.SparseMatrix.Reactivity.Isotopes.Lumped.Isotopes_sparseMatrix` | ported as `nuclides` of `PointKinetics` |
| `ReactorKinetics.SparseMatrix.Reactivity.Isotopes.Lumped.Isotopes_withDecayHeat_sparseMatrix` | ported as `nuclides` of `PointKinetics` |
| `ReactorKinetics.SparseMatrix.Reactivity.Isotopes.Lumped.PartialIsotopes` | ported as `nuclides` of `PointKinetics` |

## Math

| Class | Here |
|:--|:--|
| `PerformanceCurve` | ported in `HeadCurve` |
| `PerformanceCurve_der` | replaced by automatic differentiation |
| `arrheniusEquation` | ported as `Arrhenius` |
| `besselI` | replaced by the package SpecialFunctions.jl: `besseli` |
| `besselI_der` | replaced by automatic differentiation |
| `besselJ` | replaced by the package SpecialFunctions.jl: `besselj` |
| `besselK` | replaced by the package SpecialFunctions.jl: `besselk` |
| `besselK_der` | replaced by automatic differentiation |
| `besselY` | replaced by the package SpecialFunctions.jl: `bessely` |
| `clamp` | replaced by `clamp` |
| `cosineSum_signChanges` | ported in `cosine_sequence` |
| `cspline` | replaced by the package DataInterpolations.jl: `CubicHermiteSpline` and `integral`, with slopes from `smooth_slopes` |
| `csplineIntegral` | replaced by the package DataInterpolations.jl: `CubicHermiteSpline` and `integral`, with slopes from `smooth_slopes` |
| `csplineIntegral_der` | replaced by automatic differentiation |
| `cubicHermiteSpline` | ported as `cubic_hermite` |
| `cubicHermiteSplineLinearExtrapolation` | ported in `HeadCurve` |
| `cubicRoots_Real` | replaced by the package Polynomials.jl: `roots` |
| `cubicRoots_SingleReal` | replaced by the package Polynomials.jl: `roots` |
| `cumulativeSum` | replaced by `cumsum` |
| `diff` | replaced by `diff` |
| `exists` | replaced by `in` |
| `factorial` | replaced by `factorial` |
| `fillArray_1D` | replaced by `repeat` or broadcasting |
| `fillArray_2D` | replaced by `repeat` or broadcasting |
| `fillArray_3D` | replaced by `repeat` or broadcasting |
| `findPlace` | replaced by `searchsortedlast` |
| `gamma_Lanczos` | replaced by the package SpecialFunctions.jl: `gamma` |
| `hypergeometric2F1` | replaced by the package HypergeometricFunctions.jl: `_₂F₁` |
| `indexFilter` | replaced by `filter` |
| `integral_TrapezoidalRule` | replaced by `sum(diff(x) .* (y[1:end-1] .+ y[2:end]) ./ 2)` |
| `interpolate2D` | ported as `Table` |
| `interpolate_wLimit` | ported as `Table` |
| `isMonotonic` | replaced by `issorted(x) \|\| issorted(x; rev = true)` |
| `linspaceRepeat_1D` | replaced by `range`, for more than one point; the components take one value for all cells or an array |
| `linspaceRepeat_1D_multi` | replaced by `range`, for more than one point; the components take one value for all cells or an array |
| `linspaceRepeat_2Dedge` | replaced by `range` and broadcasting, for more than one point |
| `linspaceRepeat_3Dface` | replaced by `range` and broadcasting, for more than one point |
| `linspace_1D` | replaced by `range`, for more than one point; the components take one value for all cells or an array |
| `linspace_2Dcorner` | replaced by `range` and broadcasting, for more than one point |
| `linspace_2Dedge` | replaced by `range` and broadcasting, for more than one point |
| `linspace_3Dface` | replaced by `range` and broadcasting, for more than one point |
| `logspace` | replaced by `exp10.(range(log10(a), log10(b); length = n))`, for ends above 0 and more than one point |
| `logspace_dx` | replaced by `diff` of that |
| `max_len_seq` | ported in `binary_sequence` |
| `max_len_seq__sine_time` | ported in `cosine_sequence` |
| `max_len_seq_sine` | ported in `cosine_sequence`, to be sampled; where the sum only touches 0 it stays high |
| `max_len_seq_ternary` | ported in `ternary_sequence` |
| `mean` | replaced by `mean` of Statistics |
| `meanFactor` | replaced by `SharedArea`, which divides the temperatures and heat flows by these shares |
| `pochhammer` | replaced by `prod(x + i for i in 0:(n - 1))` |
| `psi` | replaced by the package SpecialFunctions.jl: `digamma` |
| `quadraticCoefficients` | replaced by `\\` on a matrix of powers |
| `quadraticCurve` | replaced by `evalpoly`, without TRANSFORM's tangents outside and its lower limit of 0 |
| `quadraticCurveMaximum` | replaced by `c - b^2 / 4a`, where `a` is below 0 and that place lies between the points |
| `radialspace` | replaced by `sqrt.(range(r_inner^2, r_outer^2; length = n))` |
| `regExponent_cinterp` | replaced by the root that `SolubilityInterface` solves for |
| `regExponent_cinterp_der` | replaced by automatic differentiation |
| `regFun3` | left out: it smooths a pressure loss over the static head, which is apart from the loss here |
| `regRoot_cinterp` | ported as `signed_root`, with another curve near 0 |
| `regRoot_cinterp_der` | replaced by automatic differentiation |
| `regStep` | replaced by `cubic_hermite(clamp(x, -w, w), -w, w, below, above, 0, 0)[1]` with `w` above 0, or `ease` |
| `replaceArrayValues` | replaced by `x[i] = y` |
| `sigmoid` | replaced by `1 / (1 + exp(-k * x))` |
| `sigmoid_der` | replaced by automatic differentiation |
| `smoothMax_cubic` | replaced by `smooth_max`, another rounding |
| `smoothMax_exponential` | replaced by `smooth_max`, another rounding |
| `smoothMax_exponential_der` | replaced by automatic differentiation |
| `smoothMax_quadratic` | ported as `smooth_max` |
| `smoothMax_splice` | replaced by `smooth_max`, another rounding |
| `smoothMin_cubic` | replaced by `smooth_min`, another rounding |
| `smoothMin_exponential` | replaced by `smooth_min`, another rounding |
| `smoothMin_quadratic` | ported as `smooth_min` |
| `smoothMin_splice` | replaced by `smooth_min`, another rounding |
| `smoothing_cosN` | replaced by `ease` or `splice_tanh`, another rounding |
| `spliceCosN` | replaced by `ease` or `splice_tanh`, another rounding |
| `spliceSigmoid` | ported inside `chen_boiling` |
| `spliceTanh` | ported as `splice_tanh` |
| `spliceTanh_der` | replaced by automatic differentiation |
| `splineDerivatives` | ported as `smooth_slopes` |
| `variableFactor` | replaced by `SharedArea`; it uses the shares of the variable areas, as `meanFactor` |
| `xor` | replaced by `xor` |
| `ComplexMath.ccubicRoots` | replaced by the package Polynomials.jl: `roots` |
| `ComplexMath.csqrt` | replaced by `sqrt(complex(x))` |
| `Easing.PartialEasing` | ported as `ease` |
| `Easing.Back.easeIn` | ported as `ease(ease_back, ...; at = :start)` |
| `Easing.Back.easeInOut` | ported as `ease(ease_back, ...)` |
| `Easing.Back.easeOut` | ported as `ease(ease_back, ...; at = :stop)` |
| `Easing.Circ.easeIn` | ported as `ease(ease_circle, ...; at = :start)` |
| `Easing.Circ.easeInOut` | ported as `ease(ease_circle, ...)` |
| `Easing.Circ.easeOut` | ported as `ease(ease_circle, ...; at = :stop)` |
| `Easing.Cubic.easeIn` | ported as `ease(ease_power(3), ...; at = :start)` |
| `Easing.Cubic.easeInOut` | ported as `ease(ease_power(3), ...)` |
| `Easing.Cubic.easeOut` | ported as `ease(ease_power(3), ...; at = :stop)` |
| `Easing.Elastic.easeIn` | ported as `ease(ease_elastic, ...; at = :start)` |
| `Easing.Elastic.easeInOut` | ported as `ease(ease_elastic_slow, ...)` |
| `Easing.Elastic.easeOut` | ported as `ease(ease_elastic, ...; at = :stop)` |
| `Easing.Expo.easeIn` | ported as `ease(ease_expo, ...; at = :start)` |
| `Easing.Expo.easeInOut` | ported as `ease(ease_expo, ...)` |
| `Easing.Expo.easeOut` | ported as `ease(ease_expo, ...; at = :stop)` |
| `Easing.Quad.easeIn` | ported as `ease(ease_power(2), ...; at = :start)` |
| `Easing.Quad.easeInOut` | ported as `ease(ease_power(2), ...)` |
| `Easing.Quad.easeOut` | ported as `ease(ease_power(2), ...; at = :stop)` |
| `Easing.Quart.easeIn` | ported as `ease(ease_power(4), ...; at = :start)` |
| `Easing.Quart.easeInOut` | ported as `ease(ease_power(4), ...)` |
| `Easing.Quart.easeOut` | ported as `ease(ease_power(4), ...; at = :stop)` |
| `Easing.Quint.easeIn` | ported as `ease(ease_power(5), ...; at = :start)` |
| `Easing.Quint.easeInOut` | ported as `ease(ease_power(5), ...)` |
| `Easing.Quint.easeOut` | ported as `ease(ease_power(5), ...; at = :stop)` |
| `Easing.Sine.easeIn` | ported as `ease(ease_sine, ...; at = :start)` |
| `Easing.Sine.easeInOut` | ported as `ease(ease_sine, ...)` |
| `Easing.Sine.easeOut` | ported as `ease(ease_sine, ...; at = :stop)` |

## Controls

| Class | Here |
|:--|:--|
| `LimPID` | ported as `Controller`; its description names the other defaults |
| `LimPID_Hysteresis` | ported as `Controller(on = ...)` with `Hysteresis` |
| `LimPID_HysteresisTimer` | ported as `Controller(on = ...)` with `Hysteresis` |
| `LimPIDold` | left out: old version of `LimPID` |
| `PID_Control2` | ported as `Controller` with other settings |
| `PI_Control` | ported as `Controller` with other settings |
| `PI_Control2` | ported as `Controller` with other settings |
| `P_Control` | ported as `Controller` with other settings |
| `P_Control2` | ported as `Controller` with other settings |
| `TankLevelControl` | replaced by `Hysteresis` and an expression |
| `FeedForward.getOpening_ValveIncompressible` | ported as `valve_opening` |
| `FeedForward.getRPM_centrifugalPump` | ported as `pump_speed`, with the curve of the pump itself |

## Blocks

| Class | Here |
|:--|:--|
| `ArrayToMatrix` | replaced by `permutedims(reshape(x, columns, rows))` |
| `DataTable` | replaced by a Julia array or named tuple |
| `DataTable_Inputs` | replaced by a Julia array or named tuple |
| `IntegerTable` | replaced by a Julia array or named tuple |
| `IntegratorWithReset` | ported in `Controller`, with `reset_when` |
| `LinearDependency` | replaced by an expression |
| `OffTimer` | ported as `Stopwatch` |
| `OffTimer_DerivativeInformed` | ported as `Stopwatch`, with the slope in its signal |
| `RealExpression` | replaced by an expression |
| `ShapeFactor` | replaced by an expression |
| `SmoothTransition` | replaced by `splice_tanh` or `ease` |
| `StringTable` | replaced by a Julia array or named tuple |
| `TimerTotal` | replaced by the equation `D(total) ~ ifelse(signal > 0, 1, 0)` |
| `Logical.Latch` | ported as `Hysteresis(low = -Inf)` |
| `Logical.LatchHold` | ported as `TrackHold` |
| `Logical.SwitchHold` | ported |
| `Noise.MFBS` | ported as `cosine_sequence` |
| `Noise.MFBS_old` | left out: old version |
| `Noise.PRBS` | ported as `binary_sequence` |
| `Noise.PRTS` | ported as `ternary_sequence` |
| `Sources.Easing` | ported as `ease` |
| `Sources.EasingRamp` | ported as `rounded_ramp` |
| `Sources.ExponentialDecay` | ported as `exponential_decay` |
| `Sources.PulseSine` | ported as `pulse_sine` |
| `Tables.CombiTable1Ds_start` | ported as `Table`, for straight lines between the points |

## Electrical

| Class | Here |
|:--|:--|
| `Grid` | ported as `Grid` |
| `parallelElecPower` | ported as `n_parallel` of `Generator`; for the other parts multiply `W`, and for a battery also `E_max` and the limits |
| `Batteries.SimpleBattery` | ported as `Battery`; the least powers below which it does nothing are left to the expression for `W`; a reserve that is never used is not counted |
| `Interfaces.ElectricalPowerPort` | ported as `ElectricalPort` |
| `Interfaces.ElectricalPowerPort_Flow` | replaced by `ElectricalPort` |
| `Interfaces.ElectricalPowerPort_State` | replaced by `ElectricalPort` |
| `PowerConverters.Generator` | ported as `Generator`, with an `Inertia` of ModelingToolkitStandardLibrary for `J` |
| `PowerConverters.Generator_Basic` | replaced by `Generator` at a `Grid` |
| `Sensors.FrequencySensor` | replaced by reading `port.f` and `port.W` |
| `Sensors.PowerSensor` | replaced by reading `port.f` and `port.W` |
| `Sensors.BaseClasses.PartialRotationIcon_withValueIndicator` | left out: an icon |
| `Sources.FrequencySource` | ported as `Grid` |
| `Sources.PowerSource` | ported as `PowerSource` |

## Mechanics

| Class | Here |
|:--|:--|
| `SimpleMotor` | replaced by `Voltage`, `Resistor`, `Inductor`, `EMF`, `Ground`, `Fixed`, `Inertia` and `Damper` of ModelingToolkitStandardLibrary; without damping leave out the `Damper`, which does not take 0 |
| `Rotational.Sources.VariableSpeed` | replaced by the `speed` of a `Pump`, or `Speed` of ModelingToolkitStandardLibrary |

## Utilities

| Class | Here |
|:--|:--|
| `printToFile` | replaced by writing from the solution, as in `CSV.write(file, DataFrame(sol))` |
| `CharacteristicNumbers.BiotNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.BondNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.CoefficientOfFriction` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.DiffusiveHeatTimeConstant` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.DiffusiveMassTimeConstant` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.GrashofNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.GrashofNumber_buoyancy` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.HeatTransferCoeffient` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.JakobNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.KnudsenNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.LewisNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.LumpedHeatTimeConstant` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.NusseltNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.PecletNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.PrandtlNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.ReynoldsNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.ReynoldsNumber_m_flow` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.SchmidtNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.SherwoodNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.Models.BiotNumber` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.Models.BiotNumber_general` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.Models.DiffusiveHeatTimeConstant` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.Models.DiffusiveMassTimeConstant` | replaced by its formula, written where it is needed |
| `CharacteristicNumbers.Models.LumpedHeatTimeConstant` | replaced by its formula, written where it is needed |
| `Diagnostics.AssertEquality` | replaced by `assertions` of a `System`, or `@test` on the solution |
| `Diagnostics.AssertInequality` | replaced by `assertions` of a `System`, or `@test` on the solution |
| `Diagnostics.CheckEquality` | replaced by an expression |
| `Diagnostics.BaseClasses.PartialInputCheck` | replaced by `assertions` of a `System`, or `@test` on the solution |
| `ErrorAnalysis.AbsRelRMS` | replaced by `@test x ≈ y rtol = ...`, which judges the largest or total error and not the root mean square of each |
| `ErrorAnalysis.Errors_AbsRelRMSold` | replaced by `@test x ≈ y rtol = ...`, which judges the largest or total error and not the root mean square of each |
| `ErrorAnalysis.UnitTests` | replaced by `@test x ≈ y rtol = ...`, which judges the largest or total error and not the root mean square of each |
| `Strings.concatenate` | replaced by Julia strings: `*`, `lpad`, `findfirst` |
| `Strings.fillNumString` | replaced by Julia strings: `*`, `lpad`, `findfirst` |
| `Strings.index` | replaced by Julia strings: `*`, `lpad`, `findfirst` |
| `Visualizers.DynamicGraph` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.IconColorMap` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.IconColorMap_1D` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.displayReal` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.BaseClasses.Color` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.BaseClasses.Scaling` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.BaseClasses.ScalingXYVectors` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.BaseClasses.Types.LinePattern` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.Functions.scalarToColor` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.Inputs.NumericInputIO` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.Outputs.Bar` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.Outputs.PolyLine` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.Outputs.SpatialPlot` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.Outputs.SpatialPlot2` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.PlotMap.PlotMap_2D` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.PlotMap.PlotMap_2D_2points` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.PlotMap.PlotMap_2D_2points_Example` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.PlotMap.PlotMap_2D_2points_withTrace` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.PlotMap.PlotMap_2D_Example` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
| `Visualizers.PlotMap.PlotMap_2D_withTrace` | left out: pictures in Dymola's diagram. Plots.jl and Makie.jl draw a solution |
