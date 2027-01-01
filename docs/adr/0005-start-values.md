# 5. Start values

**Decision.** A component with states takes `start = FixedStart(...)` or `start = SteadyStart(...)`. The first becomes `initial_conditions`, the second `guesses` with equations that say that the balances are zero.

**Why.** In the old trials nobody could see whether a start value was fixed or a guess. Here the name says it, and one keyword replaces TRANSFORM's `energyDynamics`, `massDynamics` and the start values of each.

**The steady start needs care.** "The derivative of the pressure is zero" cannot be solved: a liquid is so stiff that rounding alone gives 1e-4 Pa/s. So the balances are set to zero, each in a unit that makes them comparable: kg/s, MW for the fluid, kW for the wall. With the wall in W the search failed in 6 of 12 trials, in MW in 1, in kW in none. The trials were three flows (forward, backward, nearly none) from four guesses of the pressure.

These units come from trial, not from theory. If a larger model does not find its steady state, look here first. Running to the steady state from a `FixedStart` always remains.
