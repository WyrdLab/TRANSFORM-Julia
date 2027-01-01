# 2. A port sets the pressure or the flow

**Decision.** `FluidPort` has `p`, `m_flow` (flow) and `h_outflow` (stream), as in Modelica.Fluid. Each end of a component either sets the pressure or the flow, and its documentation says which. A pipe has the switches `pressure_at_a` and `pressure_at_b`, TRANSFORM's `exposeState_a` and `exposeState_b`.

**Trial.** Two pipes in a row, each of the four ways to join them, 20 s, compared at the joint: all give the same pressures (within 0.01 Pa) and temperatures (within 0.0001 K).

| Joint | States and algebraic unknowns | Steps |
|:--|--:|--:|
| pressure - flow | 8 | 191 |
| flow - pressure | 8 | 185 |
| flow - flow | 9 | 184 |
| pressure - pressure | 8 | 461 |

Joined pressures lose a state, warn about one start value too many and take more steps. Joined flows add an unknown that is solved in every step. So alternating is advice, not a rule that the code enforces.

A joint of three pipes without a volume and the mixing of two streams (1 and 3 kg/s at 100 and 200 kJ/kg give 175 kJ/kg) also work.
