export FluidSensor

"""
    FluidSensor(; name, medium, m_flow_small = 1.0e-4)

Shows the fluid that passes, without a pressure loss: `m_flow` from a to b, `V_flow`, `p`, `T`, `h`, `rho` and the concentrations `C` of a medium
[`WithTraces`](@ref). When the flow turns around, the fluid comes from the other side; below `m_flow_small` in kg/s it changes smoothly to that.

Only for what flows between two components. Everything else needs no sensor: see the guide. TRANSFORM: the models in `Fluid.Sensors` with two ports.
"""
@component function FluidSensor(; name, medium, m_flow_small = 1.0e-4)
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
    passing(a, b) = splice_tanh(instream(a), instream(b), m_flow, m_flow_small)
    fluid = fluid_state(medium, p, h)
    eqs = [
        port_a.m_flow ~ m_flow
        port_a.p ~ p
        port_b.p ~ p
        h ~ passing(port_a.h_outflow, port_b.h_outflow)
        T ~ fluid.T
        rho ~ fluid.rho
        V_flow ~ m_flow / rho
        passes_through(port_a, port_b, medium)
    ]
    traces_a, traces_b = outflow_traces(port_a, medium), outflow_traces(port_b, medium)
    if !isempty(traces_a)
        C = only(@variables (C(t))[1:length(traces_a)] [description = "Concentration of each trace substance, per kg of fluid"])
        vars = [vars; C]
        append!(eqs, [C[k] ~ passing(traces_a[k], traces_b[k]) for k in eachindex(traces_a)])
    end
    return System(eqs, t, vars, pars; name, systems = [port_a, port_b])
end
