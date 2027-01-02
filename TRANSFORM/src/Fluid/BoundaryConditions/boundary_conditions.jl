export PressureBoundary, MassFlowSource

# The enthalpy of the boundary's fluid, from whichever of T and h the user gave
function boundary_enthalpy!(q, medium, p, T, h)
    (T === nothing) == (h === nothing) && throw(ArgumentError("give either T or h"))
    h === nothing || return quantity!(q, :h, h)
    return enthalpy(medium, p, quantity!(q, :T, T))
end

function boundary_traces!(q, port, medium, C)
    n = length(trace_sizes(medium))
    n == 0 && return Equation[]
    C = quantity!(q, :C, filled(C, n))
    return [outflow ~ C[k] for (k, outflow) in enumerate(outflow_traces(port, medium))]
end

"""
    PressureBoundary(; name, medium, p, T, C = 0)
    PressureBoundary(; name, medium, p, h, C = 0)

A large reservoir: sets the pressure of `port`, and the state of fluid that leaves it. Each value is a number or an
expression in time. `C` is for a medium [`WithTraces`](@ref).
"""
@component function PressureBoundary(; name, medium, p, T = nothing, h = nothing, C = 0)
    q = Quantities()
    @named port = FluidPort(; medium)
    p = quantity!(q, :p, p)
    h = boundary_enthalpy!(q, medium, p, T, h)
    traces = boundary_traces!(q, port, medium, C)
    return System([q.equations; port.p ~ p; port.h_outflow ~ h; traces], t, q.variables, q.parameters; name, systems = [port])
end

"""
    MassFlowSource(; name, medium, m_flow, T, C = 0)
    MassFlowSource(; name, medium, m_flow, h, C = 0)

Sends the mass flow rate `m_flow` into what is connected to `port`; a negative one draws fluid out. Each value is a
number or an expression in time. `C` is for a medium [`WithTraces`](@ref).
"""
@component function MassFlowSource(; name, medium, m_flow, T = nothing, h = nothing, C = 0)
    q = Quantities()
    @named port = FluidPort(; medium)
    m_flow = quantity!(q, :m_flow, m_flow)
    h = boundary_enthalpy!(q, medium, port.p, T, h)
    traces = boundary_traces!(q, port, medium, C)
    return System([q.equations; port.m_flow ~ -m_flow; port.h_outflow ~ h; traces], t, q.variables, q.parameters; name, systems = [port])
end
