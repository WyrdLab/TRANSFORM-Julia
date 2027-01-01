export PressureBoundary, MassFlowSource

# The enthalpy of the boundary's fluid, from whichever of T and h the user gave
function boundary_enthalpy!(q, medium, p, T, h)
    (T === nothing) == (h === nothing) && throw(ArgumentError("give either T or h"))
    h === nothing || return quantity!(q, :h, h)
    return enthalpy(medium, p, quantity!(q, :T, T))
end

"""
    PressureBoundary(; name, medium, p, T)
    PressureBoundary(; name, medium, p, h)

A large reservoir: sets the pressure of `port`, and the state of fluid that leaves it. Each value is a number or an
expression in time.
"""
@component function PressureBoundary(; name, medium, p, T = nothing, h = nothing)
    q = Quantities()
    @named port = FluidPort()
    p = quantity!(q, :p, p)
    h = boundary_enthalpy!(q, medium, p, T, h)
    return System([q.equations; port.p ~ p; port.h_outflow ~ h], t, q.variables, q.parameters; name, systems = [port])
end

"""
    MassFlowSource(; name, medium, m_flow, T)
    MassFlowSource(; name, medium, m_flow, h)

Sends the mass flow rate `m_flow` into what is connected to `port`; a negative one draws fluid out. Each value is a
number or an expression in time.
"""
@component function MassFlowSource(; name, medium, m_flow, T = nothing, h = nothing)
    q = Quantities()
    @named port = FluidPort()
    m_flow = quantity!(q, :m_flow, m_flow)
    h = boundary_enthalpy!(q, medium, port.p, T, h)
    return System([q.equations; port.m_flow ~ -m_flow; port.h_outflow ~ h], t, q.variables, q.parameters; name, systems = [port])
end
