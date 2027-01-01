# 4. Fluids: one call that returns everything, from pressure and enthalpy

**Decision.** The state of a fluid is `p` and `h`. A medium defines `fluid_state(medium, p, h)`, which returns temperature, density, its two derivatives, heat capacity, viscosity and conductivity together.

**Why `p` and `h`.** In boiling water, pressure and temperature do not fix the state. Liquid only for now, but the pipe's balances already hold for a boiling fluid: they use the density and its derivatives and never the liquid alone. Still to come for boiling: the properties; friction; a heat transfer option that also receives the temperature of the wall, the pressure and the enthalpy; and a start from the enthalpy, because temperature and pressure do not fix it.

**Why one call.** Finding the temperature is most of the work. With one function for each property a volume took 7 µs for each evaluation, with one call 0.9 µs.

**Water** is IAPWS-IF97 region 1, written here: the package SteamTables.jl has no viscosity or conductivity, works in other units, and returns a temperature that is up to 25 mK away from the one that gives the enthalpy back. Here one Newton step removes that. The Modelica Standard Library has the same 25 mK, which shows in the comparison with Dymola.

Outside its range a medium returns `NaN`, never a value at the edge. The enthalpy of the temperature found must be the one given: steam would otherwise pass as water.

**Trace substances** are left out. A trial shows that they fit: a port with an array of stream variables, `(C_outflow(t))[1:n]`, mixes and transports two substances correctly at 1 and 3 kg/s (for very small flows see [ADR 2](0002-pressure-or-flow-at-a-port.md)). They will be one more field of the port with `n = 0` as the default.
