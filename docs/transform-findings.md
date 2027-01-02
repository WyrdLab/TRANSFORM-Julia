# Findings about TRANSFORM

Errors found in TRANSFORM (commit `ebe12139`) while porting, each shown with an outside source: **none so far.**

## Chosen differently here, not an error there

**Friction in one form.** TRANSFORM, like Modelica.Fluid, calculates the flow from the pressure loss with the Colebrook-White equation and the pressure loss from the flow with the Swamee-Jain approximation. It documents that the two differ, mostly between laminar and turbulent flow. Which one a pipe uses follows from its momentum balance (`from_dp`). For 1 kg/s of water in a pipe of 10 mm, roughness 0.025 mm, by hand: 210,874 and 212,622 Pa for each metre. This port has the first only.

**Static head.** TRANSFORM weighs the fluid in a pipe with the density upstream, which it documents. The head then jumps where the flow turns around, and a smooth curve hides the jump. This port takes the density of what is in each part of the pipe, so that there is no jump and standing water has its hydrostatic pressure.

**Friction and weight between two volumes.** Where density changes along the pipe, as in a condenser, friction takes the density and viscosity of the side the fluid comes from, or with `WallFriction(properties = :mean)` the mean of both sides. TRANSFORM has the same choice (`useUpstreamScheme`), but it applies there to the weight of the fluid too. In a vertical pipe of 10 volumes in which steam condenses, the pressure loss with the mean is 28,890 Pa here and 27,383 Pa there. The weight is all of the difference: that rule, applied to the result of this port, gives 27,383 Pa. With the properties upstream this port gives 30,852 Pa, and 29,696, 29,125 and 28,742 Pa with 20, 40 and 80 volumes.

**Conductivity of water.** `Modelica.Media.Water.StandardWater`, which most of TRANSFORM's examples use, has the formula of 1985 for the conductivity. This port has the one of 2011 (IAPWS R15-11), and so has TRANSFORM's own `Water_ph`. For boiling steam at 70 bar the two give 0.0644 and 0.0635 W/(m K). CoolProp agrees with the second to 0.05 %. The correlations for boiling and condensing agree with the records of Dymola to 0.1 % when they get the older formula, and film boiling differs by a few percent when they do not.

**Height in a mixing volume.** A `MixingVolume` with ports at different heights counts the work of lifting the fluid here, as a pipe does in both libraries. TRANSFORM leaves it out of its volumes' energy balance. It is 9.8 J/kg for each metre, 0.002 K in water.

**Many ports.** TRANSFORM's `MultiPort` gives every branch the fluid of its volume. Where one branch flows in and another out, it warns that the energy is not kept. `connect` mixes what flows in: 1 kg/s at 200 kJ/kg in and 1 kg/s out takes 200 kJ/kg out, and not the 100 kJ/kg of the volume.

**Almost no flow through a valve.** Both libraries round the root of the pressure loss near 0. Here the rounded part is 10 Pa wide (`dp_small`), in TRANSFORM a ten-thousandth of the nominal pressure loss. Very near 0 TRANSFORM lets more through for the same width: at 1 Pa, with 1 and 1,000 kg/m³ on the two sides and a width of 10 Pa, the root is 1 there and 0.57 here. With a check function the curve here begins flat, and TRANSFORM's `ValveCompressible` begins with a slope: at 1 Pa and 1 kg/m³ the root is 0.07 here and 0.32 there. From that width on, here it is the exact root.

**A pump whose flow turns back.** With an efficiency, TRANSFORM gives a running pump shaft power in reversed flow too (3,450 W for two pumps with -1.5 kg/s each in its `Pump_SmallReverseFlow`), and reduces it below 5 % speed with the square of the speed, to none at rest. It warns that neither is a real pump. Here the power is 0 wherever the pump does not push forward. With a power curve both extend it in a straight line below the first point; TRANSFORM lets it become negative, here it stops at 0.

**Pump curves near rest.** TRANSFORM bounds the speed below 5 % of the nominal one, so that it does not divide by 0, and the affinity laws do not hold there. `HeadCurve` and `PowerCurve` do not divide. `PowerCurve` keeps the laws, and `HeadCurve` does so down to a few percent of the speed, where the resistance of a pump at rest is rounded.

**A pump on a shaft near rest.** The torque is the power over the speed. Below 5 % speed TRANSFORM reduces it with the square of the speed beyond the affinity laws. Here it is reduced by `speed² / (speed² + 1e-6)`: a hundredth at 1 % speed, a half at 0.1 %. `Pump_wShaft` takes the density after the pump, and every pump here the one before it. Started from rest the two agree within 0.02 % after 3 s. After a trip with an efficiency in place of a power curve, a small flow backward drives the shaft in TRANSFORM, which brings the flow to zero. Here the shaft then keeps its speed. In the recorded trip both end at zero flow; with a parabola in place of the curve 0.15 % of the flow goes back here. Neither is a real pump: give a power curve and a check.

**Height of a fitting.** A `Fitting` with a height counts the work of lifting the fluid, as a pipe does in both libraries. TRANSFORM's `ElevationChange` leaves it out: 9.8 J/kg for each metre.

**Fittings at low flow.** Below 1 Pa the root of the pressure loss is rounded here (`dp_small`), and the coefficients of bends and cones are taken at a Reynolds number of 10 at least. A sudden change of diameter has the coefficients of turbulent flow at any flow; TRANSFORM has Idelchik's tables below a Reynolds number of 10,000.

**Conduction along a pipe's wall.** TRANSFORM puts the first node of the wall at the end of the pipe when the fluid's first node is there, so that heat crosses 1.5 cells to the second. Here the nodes are in the middle of their cells. In a wall of two cells this gives 1.5 times TRANSFORM's axial heat flow with the default ends, twice with the pressure set at both, and the same with it set at neither; with more cells the difference fades. An insulated wall with a cosine temperature agrees with the exact rate of its grid.

**Wall of a heat exchanger.** TRANSFORM has the outer nodes of the wall on its faces, here they lie inside. With two nodes across 3 mm of steel around 20 mm, the steady heat flow is 0.06 % above the solution by hand in TRANSFORM and 0.36 % here. Both approach it with more nodes.

**Log mean temperature difference.** TRANSFORM has three exchangers that solve for the outlet temperatures with the log mean, which is smoothed where it has no value. Here `log_mean` is a function for a calculation by hand, and `EffectivenessHX` is the model: in counter and parallel flow with constant heat capacities both are the same equation, and the effectiveness needs no outlet temperature. Where the heat capacity changes much they differ: for water of 570 K and 350 K at 15 MPa the heat flow with the capacity at the inlet was 13 % above the log mean one, and more than is possible. The same is true of TRANSFORM's `EffectivenessNTU_HX`.

**Boiling point.** Water of the Modelica Standard Library boils 1.7 mK higher at 1 bar than the value that IAPWS-IF97 publishes (372.755919 K), judged by the heat flow in a Dymola record. Here it is the published one.

**Several shells with one stream turned around.** TRANSFORM keeps the relation of the design direction and warns. Here both streams then pass the shells in the same order. For two shells, equal rates and `NTU = 5` the effectiveness is 0.49 and not 0.73.

**Where nothing leaves an exchanger.** A port also says with which enthalpy the fluid would leave there. `EffectivenessNTU_HX` adds the heat of the real flow to it. Water that arrives with 370 K and would come back from a tank with 300 K then has -134 kJ/kg there, which is no state of water. Here it is that of fluid which would come back from the tank and be cooled with the same effectiveness.

**Pressure along a `SimpleHX`.** `Simple_HX` has an equal resistance after each volume, here it lies between the middles of the volumes, as in every pipe. The whole loss is the same. With two volumes the last one has a quarter of the loss ahead of it here and half in TRANSFORM, which changes its boiling point. `R_2` is 1,000 Pa/(kg/s) here unless you give it, as `R_1`; 2,000 there.

**Mean temperature of the fuel.** TRANSFORM has nodes on the centre and the surface of the fuel and weighs each with its ring. With three nodes, its default, the mean lies 7/16 of the way from the surface to the centre temperature, and the exact value for even heat and constant conductivity is 1/2: the fuel's share of the feedback is an eighth too small. It gets better with more nodes. Here each node has the mean temperature of its ring, and the mean is exact for any number of them.

**Density of the fuel.** TRANSFORM takes the density of fuel and cladding at their temperature and keeps their size, so a rod loses 2 % of its mass from 300 to 1,000 K. Here it is that at 298 K, like the dimensions of a drawing, and the mass stays.

**Surface of the rods.** In a core channel TRANSFORM lets the heat through the wetted perimeter of the channel, here it goes through the surface of the rods. Its example `Regions_2_Test` has 9 % more of the first.

These three and the other places of the nodes are what we know to differ in `CoreChannel`. After a step of the reactivity by 0.001 in the examples `Regions_2_Test` and `Regions_3_Test` the power is within 0.7 % and 0.4 % of Dymola's at every time compared, and the outlet temperature within 0.001 K. We have not separated the parts.
