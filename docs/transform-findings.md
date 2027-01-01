# Findings about TRANSFORM

What looked wrong or inconsistent in TRANSFORM (commit `ebe12139`) while porting, with the outside source that shows it. No change in TRANSFORM follows from this page by itself.

## 1. A pipe's friction depends on the form of the momentum balance, by about 1 %

`LaminarTurbulent_MSLDetailed` (taken from Modelica.Fluid) uses the Colebrook-White equation for the flow from a pressure loss, and the Swamee-Jain approximation for the pressure loss from a flow. `PartialDistributedStaggeredFlow` takes the first with a steady momentum balance and the second with a dynamic one (`from_dp`). So the same pipe at the same steady flow loses a different pressure when only `momentumDynamics` changes.

By hand, 1 kg/s of water in a pipe of 10 mm, roughness 0.025 mm, Re = 139,000: Colebrook-White 210,874 Pa for each metre, Swamee-Jain 212,622 Pa, 0.8 % more. At 0.1 kg/s 2,637 and 2,671 Pa, 1.3 % more. Dymola's record with the steady balance (`nParallel_FlowBoundary`) is 210,842 and 2,635 Pa, which is Colebrook-White.

Source: Colebrook (1939); Swamee and Jain (1976) give their equation as an approximation of it within about 1 %. TRANSFORM's own tests check each function against its own equation, so neither is wrong; the pages `friction-functions` and `pipe-loss` do not say that they differ. Not run: the same pipe with a dynamic balance.

## Chosen differently here, not an error there

**Static head.** TRANSFORM weighs the fluid in a pipe with the density upstream, which it documents. The head then jumps where the flow turns around, and a smooth curve hides the jump. This port takes the density of what is in each part of the pipe, so that there is no jump and standing water has its hydrostatic pressure.
