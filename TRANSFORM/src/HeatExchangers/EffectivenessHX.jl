export EffectivenessHX

# The arrangement when one of the streams turns around
turned(a::AbstractArrangement) = a
turned(::CounterFlow) = ParallelFlow()
turned(::ParallelFlow) = CounterFlow()
turned(a::ShellPasses) = a.n == 1 ? a : ShellsInStep(a.n)
@register_symbolic effectiveness(a::AbstractArrangement, NTU, c)

"""
    EffectivenessHX(; name, medium_1, medium_2, UA, arrangement = CounterFlow(), R_1 = 1.0, R_2 = 1.0, cp_1 = nothing, cp_2 = nothing)

A heat exchanger that stores nothing: the heat follows at once from the [`effectiveness`](@ref) of its `arrangement`. For a plant in which the exchanger is fast, or for the steady
state. It sets the flow at all four ports: join them to something that sets the pressure. TRANSFORM: `HeatExchangers.EffectivenessNTU_HX`.

- `UA`: the conductance in W/K, a number or an expression in time. `R_1`, `R_2`: the pressure losses in Pa/(kg/s).
- `cp_1`, `cp_2`: the heat capacities in J/(kg·K), from the fluid that arrives unless you give them. The formulas are for a constant one. Where it changes much on the way, as in hot
  water near its critical point, give the mean: with that at the inlet the heat can even be more than is possible.
- For a fluid that boils or condenses give 1e10. Only for one that does so all the way and does not stop; for other cases use a [`SimpleHX`](@ref).
- When one stream turns around, counter flow becomes parallel flow, and the other way round, and several shells are passed in the same order.

`Q_flow` is the heat from fluid 1 to fluid 2; `T_in_1`, `T_out_1`, `T_in_2` and `T_out_2` are the temperatures at which the fluids arrive and leave.
"""
@component function EffectivenessHX(; name, medium_1, medium_2, UA, arrangement = CounterFlow(), R_1 = 1.0, R_2 = 1.0, cp_1 = nothing, cp_2 = nothing)
    @named port_a1 = FluidPort(; medium = medium_1)
    @named port_b1 = FluidPort(; medium = medium_1)
    @named port_a2 = FluidPort(; medium = medium_2)
    @named port_b2 = FluidPort(; medium = medium_2)
    q = Quantities()
    UA = quantity!(q, :UA, UA)
    given = [cp === nothing ? nothing : quantity!(q, name, cp) for (name, cp) in ((:cp_1, cp_1), (:cp_2, cp_2))]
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
        NTU ~ UA / max(min(C[1], C[2]), 1.0e-30)
        epsilon ~ effective(arrangement, NTU, min(C[1], C[2]) / max(C[1], C[2], 1.0e-30), (m_flow[1] >= 0) == (m_flow[2] >= 0))
        Q_flow ~ epsilon * min(C[1], C[2]) * (T_in_1 - T_in_2)
    ]
    for (i, medium, a, b) in ((1, medium_1, port_a1, port_b1), (2, medium_2, port_a2, port_b2))
        forward = m_flow[i] >= 0
        p, p_out = ifelse(forward, a.p, b.p), ifelse(forward, b.p, a.p)
        h = ifelse(forward, instream(a.h_outflow), instream(b.h_outflow))
        cp = given[i] === nothing ? fluid_state(medium, p, h).cp : given[i]
        # Q_flow / m_flow, without a division by a flow of 0. At the end where nothing leaves it is for fluid that would come back there, at the same effectiveness: with the heat
        # of the real inlet it could be colder than both fluids
        part = epsilon * ifelse(C[i] <= C[3 - i], 1, C[3 - i] / max(C[i], 1.0e-30))
        function dh(port)
            arriving = fluid_state(medium, port.p, instream(port.h_outflow))
            return part * (given[i] === nothing ? arriving.cp : given[i]) * (T_in[3 - i] - arriving.T)
        end
        append!(
            eqs, [
                a.m_flow ~ m_flow[i], a.p - b.p ~ R[i] * m_flow[i],
                C[i] ~ abs(m_flow[i]) * cp, T_in[i] ~ fluid_state(medium, p, h).T,
                T_out[i] ~ fluid_state(medium, p_out, ifelse(forward, b.h_outflow, a.h_outflow)).T,
            ]
        )
        append!(eqs, passes_through(a, b, medium; dh_a = dh(b), dh_b = dh(a)))
    end
    return System([q.equations; eqs], t, [q.variables; vars], q.parameters; name, systems = [port_a1, port_b1, port_a2, port_b2])
end
effective(a, NTU, c, as_built) = turned(a) === a ? effectiveness(a, NTU, c) : ifelse(as_built, effectiveness(a, NTU, c), effectiveness(turned(a), NTU, c))
