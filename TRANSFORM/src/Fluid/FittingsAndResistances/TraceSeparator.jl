export TraceSeparator

"""
    TraceSeparator(; name, medium, share, carrier = nothing, becomes = (;), m_flow_side = nothing, m_flow_small_carrier = 1.0e-9)

Takes trace substances out of a fluid that flows from `port_a` to `port_b`, without a pressure loss and without storing anything. TRANSFORM: `SimpleSeparator` and `TraceSeparator`.

- `medium`: a fluid [`WithTraces`](@ref). `share = (xenon = 0.9,)`: the part that is taken out of each one, a number or an expression in time. The others stay. The flow that is taken is `removed[k]`.
- `carrier`: a medium that takes the substances up, such as a gas that strips a salt, with the ports `carrier_a` and `carrier_b`. It must carry them as traces too, in the same unit; `becomes = (xenon = :Xe,)` if it has another
  name for one. Below the carrier flow `m_flow_small_carrier` in kg/s less goes over, and without flow nothing. Without a `carrier` the substances leave the model.
- `m_flow_side`: kg/s of the fluid itself that leave at a third port, `port_side`, with what is left in it. Not more than comes in.

Where the fluid or the carrier flows backward nothing is taken out.
"""
@component function TraceSeparator(; name, medium, share, carrier = nothing, becomes = (;), m_flow_side = nothing, m_flow_small_carrier = 1.0e-9)
    q = Quantities()
    names = collect(trace_names(medium))
    for substance in keys(share)
        substance in names || throw(ArgumentError("the medium has no trace substance $substance"))
    end
    shares = [haskey(share, name) ? quantity!(q, Symbol(:share_, name), share[name]) : 0 for name in names]
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    systems = [port_a, port_b]
    @variables (removed(t))[1:length(names)] [description = "Flow of each substance that is taken out, its unit per second"]
    C_in = [instream(C) for C in outflow_traces(port_a, medium)]
    went, per_flow = 1, 0
    eqs = Equation[]
    if carrier !== nothing
        small = quantity!(q, :m_flow_small_carrier, m_flow_small_carrier)
        @named carrier_a = FluidPort(; medium = carrier)
        @named carrier_b = FluidPort(; medium = carrier)
        append!(systems, [carrier_a, carrier_b])
        x = carrier_a.m_flow / small
        went = ifelse(x >= 1, 1, ifelse(x > 0, x^2 * (3 - 2x), 0))
        per_flow = ifelse(x >= 1, 1 / max(carrier_a.m_flow, small), ifelse(x > 0, x * (3 - 2x) / small, 0)) # the same over the flow, without 0 / 0
        append!(eqs, [carrier_a.m_flow + carrier_b.m_flow ~ 0, carrier_a.p ~ carrier_b.p, carrier_a.h_outflow ~ instream(carrier_b.h_outflow), carrier_b.h_outflow ~ instream(carrier_a.h_outflow)])
        targets = [get(becomes, name, name) for name in names]
        for k in eachindex(names)
            haskey(share, names[k]) && !(targets[k] in trace_names(carrier)) && throw(ArgumentError("the carrier has no trace substance $(targets[k])"))
        end
        for (j, (a, b)) in enumerate(zip(outflow_traces(carrier_a, carrier), outflow_traces(carrier_b, carrier)))
            comes = sum((shares[k] * max(port_a.m_flow, 0) * C_in[k] for k in eachindex(names) if targets[k] == trace_names(carrier)[j]); init = 0)
            push!(eqs, a ~ instream(b), b ~ instream(a) + per_flow * comes)
        end
    end
    side = 0
    if m_flow_side !== nothing
        side = quantity!(q, :m_flow_side, m_flow_side)
        @named port_side = FluidPort(; medium)
        push!(systems, port_side)
        append!(eqs, [port_side.m_flow ~ -side, port_side.h_outflow ~ port_b.h_outflow])
        append!(eqs, [c ~ b for (c, b) in zip(outflow_traces(port_side, medium), outflow_traces(port_b, medium))])
    end
    append!(eqs, [port_a.m_flow + port_b.m_flow ~ side, port_a.p ~ port_b.p, port_a.h_outflow ~ instream(port_b.h_outflow), port_b.h_outflow ~ instream(port_a.h_outflow)])
    for (k, (a, b)) in enumerate(zip(outflow_traces(port_a, medium), outflow_traces(port_b, medium)))
        push!(eqs, a ~ instream(b), b ~ (1 - went * shares[k]) * C_in[k], removed[k] ~ went * shares[k] * max(port_a.m_flow, 0) * C_in[k])
    end
    return System([q.equations; eqs], t, [q.variables; removed], q.parameters; name, systems)
end
