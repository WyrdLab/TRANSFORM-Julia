export FluidPort

"""
    FluidPort(; name, medium = nothing)

Where fluid enters or leaves: pressure `p` in Pa, mass flow rate `m_flow` in kg/s, positive into the component, and the
specific enthalpy `h_outflow` in J/kg that the fluid has if it leaves the component here. For a `medium` with traces also their
concentrations `C_outflow`.

A component either *sets the pressure* of its port (a volume, a pressure boundary) or *sets the flow* (a resistance, a
flow source). Connect one kind to the other; see the guide.
"""
@connector function FluidPort(; name, medium = nothing)
    vars = @variables begin
        p(t), [description = "Pressure", guess = 1.0e5]
        m_flow(t), [connect = Flow, description = "Mass flow rate into the component", guess = 0.0]
        h_outflow(t), [connect = Stream, description = "Specific enthalpy of fluid that leaves", guess = 1.0e5]
    end
    n = medium === nothing ? 0 : length(trace_sizes(medium))
    n > 0 && (vars = [vars; @variables (C_outflow(t))[1:n] [connect = Stream, description = "Concentrations of fluid that leaves, per kg"]])
    return System(Equation[], t, vars, []; name)
end
