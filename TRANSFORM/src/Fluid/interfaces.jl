export FluidPort

"""
    FluidPort(; name)

Where fluid enters or leaves: pressure `p` in Pa, mass flow rate `m_flow` in kg/s, positive into the component, and the
specific enthalpy `h_outflow` in J/kg that the fluid has if it leaves the component here.

A component either *sets the pressure* of its port (a volume, a pressure boundary) or *sets the flow* (a resistance, a
flow source). Connect one kind to the other; see the guide.
"""
@connector function FluidPort(; name)
    vars = @variables begin
        p(t), [description = "Pressure", guess = 1.0e5]
        m_flow(t), [connect = Flow, description = "Mass flow rate into the component", guess = 0.0]
        h_outflow(t), [connect = Stream, description = "Specific enthalpy of fluid that leaves", guess = 1.0e5]
    end
    return System(Equation[], t, vars, []; name)
end
