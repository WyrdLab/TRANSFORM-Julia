export HeatPort, MolePort

"""
    HeatPort(; name, n = 1)

`n` heat connections in one port: temperature `T[i]` in K and heat flow rate `Q_flow[i]` in W, positive into the
component. One port with `n` elements, not `n` ports, keeps a pipe with a thousand volumes quick to compile.
"""
@connector function HeatPort(; name, n = 1)
    vars = @variables begin
        (T(t))[1:n], [description = "Temperature", guess = fill(300.0, n)]
        (Q_flow(t))[1:n], [connect = Flow, description = "Heat flow rate into the component", guess = zeros(n)]
    end
    return System(Equation[], t, vars, []; name)
end

"""
    MolePort(; name, n = 1)

`n` connections for one substance that is dissolved in a solid or a fluid: concentration `C[i]` in mol/m³ and molar flow rate `n_flow[i]` in mol/s, positive into the component.
"""
@connector function MolePort(; name, n = 1)
    vars = @variables begin
        (C(t))[1:n], [description = "Concentration", guess = zeros(n)]
        (n_flow(t))[1:n], [connect = Flow, description = "Molar flow rate into the component", guess = zeros(n)]
    end
    return System(Equation[], t, vars, []; name)
end
