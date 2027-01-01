export FluidPort, outflow_traces

"""
    FluidPort(; name, medium = nothing)

Where fluid enters or leaves: pressure `p` in Pa, mass flow rate `m_flow` in kg/s, positive into the component, and the
specific enthalpy `h_outflow` in J/kg that the fluid has if it leaves the component here. For a `medium` with traces also their
concentrations, each under its name as in `C_boron`. So `connect` joins equal substances, and refuses ports that carry others.

A component either *sets the pressure* of its port (a volume, a pressure boundary) or *sets the flow* (a resistance, a
flow source). Connect one kind to the other; see the guide.
"""
@connector function FluidPort(; name, medium = nothing)
    vars = @variables begin
        p(t), [description = "Pressure", guess = 1.0e5]
        m_flow(t), [connect = Flow, description = "Mass flow rate into the component", guess = 0.0]
        h_outflow(t), [connect = Stream, description = "Specific enthalpy of fluid that leaves", guess = 1.0e5]
    end
    # Sorted: ModelingToolkit 11.50 joins stream variables by their place in the port, not by name
    for name in sort(trace_variables(medium))
        vars = [vars; @variables $name(t) [connect = Stream, description = "Concentration of fluid that leaves, per kg"]]
    end
    return System(Equation[], t, vars, []; name)
end

trace_variables(medium) = medium === nothing ? Symbol[] : [Symbol(:C_, name) for name in trace_names(medium)]

"    outflow_traces(port, medium)\n\nThe concentrations of fluid that leaves at `port`, in the order of the medium; `instream` gives those of fluid that enters."
outflow_traces(port, medium) = [getproperty(port, name) for name in trace_variables(medium)]
