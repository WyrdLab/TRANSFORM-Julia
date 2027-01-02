export EffectivenessHX

# The arrangement when one of the streams turns around
turned(a::AbstractArrangement) = a
turned(::CounterFlow) = ParallelFlow()
turned(::ParallelFlow) = CounterFlow()
@register_symbolic effectiveness(a::AbstractArrangement, NTU, c)

"""
    EffectivenessHX(; name, medium_1, medium_2, UA, arrangement = CounterFlow(), R_1 = 1.0, R_2 = 1.0, cp_1 = nothing, cp_2 = nothing)

A heat exchanger that stores nothing: the heat follows at once from the [`effectiveness`](@ref) of its `arrangement`. For a plant in which the exchanger is fast, or for the steady
state. It sets the flow at all four ports: join them to something that sets the pressure. TRANSFORM: `HeatExchangers.EffectivenessNTU_HX`.

- `UA`: the conductance in W/K, a number or an expression in time. `R_1`, `R_2`: the pressure losses in Pa/(kg/s).
- `cp_1`, `cp_2`: the heat capacities in J/(kg·K), from the fluid that arrives unless you give them. For a fluid that boils or condenses give 1e10. Only for one that does so all the way:
  for other cases use a [`SimpleHX`](@ref).
- When one stream turns around, counter flow becomes parallel flow, and the other way round.

`Q_flow` is the heat from fluid 1 to fluid 2; `T_in_1`, `T_out_1`, `T_in_2` and `T_out_2` are the temperatures at which the fluids arrive and leave.
"""
@component function EffectivenessHX(; name, medium_1, medium_2, UA, arrangement = CounterFlow(), R_1 = 1.0, R_2 = 1.0, cp_1 = nothing, cp_2 = nothing)
    @named port_a1 = FluidPort(; medium = medium_1)
    @named port_b1 = FluidPort(; medium = medium_1)
    @named port_a2 = FluidPort(; medium = medium_2)
    @named port_b2 = FluidPort(; medium = medium_2)
    q = Quantities()
    UA = quantity!(q, :UA, UA)
    R = [quantity!(q, :R_1, R_1), quantity!(q, :R_2, R_2)]
    vars = @variables begin
        (m_flow(t))[1:2], [description = "Mass flow rate of each fluid from a to b"]
        (C(t))[1:2], [description = "Heat capacity rate of each fluid in W/K"]
        T_in_1(t), [description = "Temperature at which fluid 1 arrives"]
        T_in_2(t), [description = "Temperature at which fluid 2 arrives"]
        T_out_1(t), [description = "Temperature at which fluid 1 leaves"]
        T_out_2(t), [description = "Temperature at which fluid 2 leaves"]
        NTU(t), [description = "Number of transfer units"]
        epsilon(t), [description = "Effectiveness"]
        Q_flow(t), [description = "Heat flow rate from fluid 1 to fluid 2"]
    end
    T_in, T_out = [T_in_1, T_in_2], [T_out_1, T_out_2]
    eqs = [
        NTU ~ UA / max(min(C[1], C[2]), 1.0e-9)
        epsilon ~ effective(arrangement, NTU, min(C[1], C[2]) / max(C[1], C[2], 1.0e-9), m_flow[1] * m_flow[2])
        Q_flow ~ epsilon * min(C[1], C[2]) * (T_in_1 - T_in_2)
    ]
    for (i, medium, a, b, given) in ((1, medium_1, port_a1, port_b1, cp_1), (2, medium_2, port_a2, port_b2, cp_2))
        forward = m_flow[i] >= 0
        p, p_out = ifelse(forward, a.p, b.p), ifelse(forward, b.p, a.p)
        h = ifelse(forward, instream(a.h_outflow), instream(b.h_outflow))
        cp = given === nothing ? fluid_state(medium, p, h).cp : given
        # Q_flow / m_flow, without a division by a flow of 0
        dh = (-1)^i * epsilon * (T_in_1 - T_in_2) * ifelse(C[i] <= C[3 - i], cp, C[3 - i] / max(abs(m_flow[i]), 1.0e-12))
        append!(
            eqs, [
                a.m_flow ~ m_flow[i], a.p - b.p ~ R[i] * m_flow[i],
                C[i] ~ abs(m_flow[i]) * cp, T_in[i] ~ fluid_state(medium, p, h).T, T_out[i] ~ fluid_state(medium, p_out, h + dh).T,
            ]
        )
        append!(eqs, passes_through(a, b, medium; dh_a = dh, dh_b = dh))
    end
    return System([q.equations; eqs], t, [q.variables; vars], q.parameters; name, systems = [port_a1, port_b1, port_a2, port_b2])
end
effective(a, NTU, c, same) = turned(a) === a ? effectiveness(a, NTU, c) : ifelse(same >= 0, effectiveness(a, NTU, c), effectiveness(turned(a), NTU, c))
