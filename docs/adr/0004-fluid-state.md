# 4. Fluids: one call that returns everything, from pressure and enthalpy

**Decision.** The state of a fluid is `p` and `h`. A medium defines `fluid_state(medium, p, h)`, which returns temperature, density, its two derivatives, heat capacity, viscosity and conductivity together.

**Why `p` and `h`.** In boiling water, pressure and temperature do not fix the state. And nothing has to be switched: the pipe's balances use the density and its derivatives, and hold for liquid, boiling water and steam alike.

**Why one call.** Finding the temperature is most of the work. With one function for each property a volume took 7 µs for each evaluation, with one call 0.9 µs.

**Water** is IAPWS-IF97, regions 1 (liquid), 2 (steam) and 4 (the boiling line), written here. The package SteamTables.jl has no viscosity or conductivity, works in other units, and returns a temperature that is up to 25 mK away from the one that gives the enthalpy back. Here Newton steps remove that. The Modelica Standard Library has the same 25 mK, which shows in the comparison with Dymola. Region 3, around the critical point, is missing: it is given by density and temperature and needs a search. Boiling therefore ends at 16.5 MPa.

**Boiling water** is a mixture in equilibrium whose phases move together. Its density and derivatives follow from those of both phases on the boiling line. It has the viscosity of the homogeneous model, so that the friction formula of one phase holds for it unchanged; TRANSFORM does the same. Heat capacity and conductivity of a mixture have no meaning here and are `NaN`, so that no formula for one phase can use them unnoticed.

The derivatives of the density jump at the boiling line. That is left as it is. Pipes in which steam condenses to water were tried in 50 variants: 0.1 to 7 MPa, 1 to 10 volumes, level and 3 m high.

| Flow | Friction | Tolerance | Runs that finish |
|:--|:--|--:|--:|
| 200 kg/(m² s) | upstream | 1e-6 | 50 |
| 3 kg/(m² s) | upstream | 1e-6 | 36 |
| 3 kg/(m² s) | mean | 1e-6 | 38 |
| 3 kg/(m² s) | upstream | 1e-8 | 41 |
| 3 kg/(m² s) | mean | 1e-8 | 50 |

With so little flow the pressure loss is below 1 Pa, less than the error that 1e-6 allows in the pressure, and the cooling pipe sucks steam back in. The solver then jumps between two flows that both fit its tolerance. Hence `WallFriction(properties = :mean)` and the advice in the guide.

In Dymola the same pipe (`Condensing_BoilingLine`) stands still unless two settings smooth it. Here it needs neither, and takes 0.08 s for 300 s at the tolerance 1e-7 (Dymola's record: 0.09 s at 1e-4, possibly on another machine).

Outside its range a medium returns `NaN`, never a value at the edge. The enthalpy of the temperature found must be the one given: steam would otherwise pass as water.

**Trace substances** belong to the medium: `WithTraces(Water(); boron = 1e-3)`, as the `extraPropertiesNames` of a Modelica medium. So a component needs no keyword more, and ports that do not fit are refused by `connect`. Each substance has its own variable in a port, such as `C_boron`: with an array, a source of boron and tritium joined to a volume with tritium and boron exchanged the two without a word. The alternative, a keyword in each component, lets them disagree. The concentrations over their usual size are the states, because the solver has one absolute tolerance for all: unscaled, 1e-6 of something would disappear in it.

Concentrations always start at the given values, also in a `SteadyStart`. ModelingToolkit 11.50.2 fails (`NaN`, or a `BoundsError`) when it has to find them together with pressure and enthalpy. Without sources in the fluid the steady value is that of the inlet (or of the mixed inlets), and a run gets there.
