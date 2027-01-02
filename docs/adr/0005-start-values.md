# 5. Start values

**Decision.** A component with states takes `start = FixedStart(...)` or `start = SteadyStart(...)`. The first becomes `initial_conditions`, the second `guesses` with equations that say that the balances are zero.

**Why.** In the old trials nobody could see whether a start value was fixed or a guess. Here the name says it, and one keyword replaces TRANSFORM's `energyDynamics`, `massDynamics` and the start values of each.

**The steady start needs care.** "The derivative of the pressure is zero" cannot be solved: a liquid is so stiff that rounding alone gives 1e-4 Pa/s. So the balances are set to zero instead of the derivatives, and in units that make them comparable.

What matters for the search is how the three kinds weigh against each other: 1 kg/s like 1 MW in the fluid like 1 kW in the wall. With the wall a thousand times heavier the search failed in 6 of 12 trials, a thousand times lighter in 1, and so in none. The trials were three flows (forward, backward, nearly none) from four guesses of the pressure.

The units themselves, 10 g/s, 10 kW and 10 W, decide how exact the result is, because the search stops at the `abstol` of `solve`. A hundred times larger, a flow of 1 mg/s started 10 K off at the tolerance 1e-6 and called it a success. As it is, the error at that flow can still be 2 K, and at 1 g/s 0.002 K; a smaller `abstol` removes it. A hundred times smaller, rounding would not let it stop at 1e-8.

**Boiling is where it fails.** In a pipe 8 m tall with water that boils or nearly does, the search failed from 31 of 60 guesses, in two of three cases from good ones too. It stops with an error, never with a wrong state. Only with the flow downward did it nearly always work. A run from a `FixedStart` settled in every case, so the guide recommends that. A search that follows the run in time until nothing changes would be the next thing to try.

These units come from trial, not from theory. If a larger model does not find its steady state, look here first. Running to the steady state from a `FixedStart` always remains.

**Thousands of equal parts.** The heat flows at a port are those of all `n_parallel` pipes. Where the solver has to meet their sum, as between a pipe and a body with its own resistance, the rounding error of 10⁸ W is above the tolerance. In a reactor core with 23,496 channels the search failed in 7 of 7 trials; from good guesses only this error stood in the way. With the same equation in terms of temperature it succeeded in 225 of 225, with flows in both directions and from guesses up to 60 kPa off. `GenericPipe` uses that form with `wall_found = true`, which `CoreChannel` sets. It is not the only form: it divides by the heat transfer coefficient, and ModelingToolkit 11.50 fails at some starts when the temperature at the port is given.
