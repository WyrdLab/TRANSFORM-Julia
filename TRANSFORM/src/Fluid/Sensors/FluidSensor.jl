export FluidSensor

"""
    FluidSensor(; name, medium, with_entropy = false, m_flow_small = 1.0e-4)

Shows the fluid that passes, without a pressure loss: `m_flow` from a to b, `V_flow`, `p`, `T`, `h`, `rho`, with `with_entropy = true` also the specific [`entropy`](@ref) `s`, and the concentrations `C` of a medium
[`WithTraces`](@ref). When the flow turns around, the fluid comes from the other side; below `m_flow_small` in kg/s, above 0, each value
changes smoothly to that.

Only for what flows between two components. Everything else needs no sensor: see the guide. TRANSFORM: the models in `Fluid.Sensors` with two ports.
"""
@component function FluidSensor(; name, medium, with_entropy = false, m_flow_small = 1.0e-4)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    pars = @parameters m_flow_small = m_flow_small
    vars = @variables begin
        m_flow(t), [description = "Mass flow rate from a to b"]
        V_flow(t), [description = "Volume flow rate from a to b"]
        p(t), [description = "Pressure"]
        T(t), [description = "Temperature"]
        h(t), [description = "Specific enthalpy"]
        rho(t), [description = "Density"]
    end
    x = max(-1, min(1, m_flow / m_flow_small))
    # Beyond the change only the side it comes from: the other may have no state at this pressure, or a far larger concentration
    passing(a, b) = ifelse(x >= 1, a, ifelse(x <= -1, b, (a + b) / 2 + (a - b) * x * (3 - x^2) / 4))
    h_a, h_b = instream(port_a.h_outflow), instream(port_b.h_outflow)
    a, b = fluid_state(medium, p, h_a), fluid_state(medium, p, h_b) # each alone: water of half the enthalpy may boil
    eqs = [
        port_a.m_flow ~ m_flow
        port_a.p ~ p
        port_b.p ~ p
        h ~ passing(h_a, h_b)
        T ~ passing(a.T, b.T)
        rho ~ passing(a.rho, b.rho)
        V_flow ~ m_flow / rho
        passes_through(port_a, port_b, medium)
    ]
    if with_entropy
        @variables s(t) [description = "Specific entropy"]
        push!(vars, s)
        push!(eqs, s ~ passing(entropy(medium, p, h_a), entropy(medium, p, h_b)))
    end
    traces_a, traces_b = outflow_traces(port_a, medium), outflow_traces(port_b, medium)
    if !isempty(traces_a)
        C = only(@variables (C(t))[1:length(traces_a)] [description = "Concentration of each trace substance, per kg of fluid"])
        vars = [vars; C]
        append!(eqs, [C[k] ~ passing(instream(traces_a[k]), instream(traces_b[k])) for k in eachindex(traces_a)])
    end
    return System(eqs, t, vars, pars; name, systems = [port_a, port_b])
end
