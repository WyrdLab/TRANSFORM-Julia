export CylinderWall

"""
    CylinderWall(; name, material, r_inner, thickness, length, n_r = 1, n_z = 1, start = FixedStart(T = 298.15),
                 node_at_inner = true, n_parallel = 1)

Heat conduction in a cylindrical wall, along the radius in `n_r` nodes and along the axis in `n_z`. The ends are
adiabatic, and the nodes along the axis are in the middle of their cells. (In TRANSFORM the end nodes of a pipe's wall move
to the ends with those of the fluid, which makes the first step longer.) `inner` and `outer` are heat ports with `n_z` elements.

With `node_at_inner`, the innermost nodes are at the inner face and set the temperature there, as TRANSFORM's pipe wall does
(`exposeState_a1`). Connect that face to something that sets a heat flow, such as a pipe: this needs no algebraic loop.
The price is accuracy: when the wall heats up, the error was four times that of nodes in the middle of their cells, so give
a thick wall several nodes. Without it every node is in the middle of its cell, and the inner face can be held at a
temperature.

`start` is a [`FixedStart`](@ref) or a [`SteadyStart`](@ref); its `T` is a number or an `n_r` by `n_z` matrix, or
a vector along the axis if `n_r = 1`. With `n_parallel`, the heat flows at the ports are those of all
walls together.
"""
@component function CylinderWall(;
        name, material, r_inner, thickness, length, n_r = 1, n_z = 1, start = FixedStart(T = 298.15),
        node_at_inner = true, n_parallel = 1
    )
    @named inner = HeatPort(; n = n_z)
    @named outer = HeatPort(; n = n_z)
    q = Quantities()
    r_inner, thickness = quantity!(q, :r_inner, r_inner), quantity!(q, :thickness, thickness)
    length, n_parallel = quantity!(q, :length, length), quantity!(q, :n_parallel, n_parallel)
    vars = @variables begin
        (T(t))[1:n_r, 1:n_z], [description = "Temperature of each node"]
        (Q_flow_r(t))[1:(n_r + 1), 1:n_z], [description = "Outward heat flow rate through each radial face, one wall"]
        (Q_flow_z(t))[1:n_r, 1:(n_z + 1)], [description = "Axial heat flow rate through each face, one wall"]
    end

    dr = thickness / n_r
    dz = length / n_z
    face_r(i) = 2π * (r_inner + (i - 1) * dr) * dz
    face_z(i) = π * ((r_inner + i * dr)^2 - (r_inner + (i - 1) * dr)^2)
    conductivity_between(T1, T2) = (solid_conductivity(material, T1) + solid_conductivity(material, T2)) / 2
    # From node i to the next one, or to the outer face
    distance(i) = dr * ((i == 1 && node_at_inner ? 1 : 1 // 2) + (i == n_r ? 0 : 1 // 2))

    net_heat(i, k) = Q_flow_r[i, k] - Q_flow_r[i + 1, k] + Q_flow_z[i, k] - Q_flow_z[i, k + 1]

    eqs = Equation[]
    for k in 1:n_z
        push!(
            eqs,
            node_at_inner ? inner.T[k] ~ T[1, k] :
                Q_flow_r[1, k] ~ conductivity_between(inner.T[k], T[1, k]) * face_r(1) * (inner.T[k] - T[1, k]) / (dr / 2)
        )
        push!(eqs, inner.Q_flow[k] ~ n_parallel * Q_flow_r[1, k], outer.Q_flow[k] ~ -n_parallel * Q_flow_r[n_r + 1, k])
        for i in 1:n_r
            T_out = i == n_r ? outer.T[k] : T[i + 1, k]
            push!(eqs, Q_flow_r[i + 1, k] ~ conductivity_between(T[i, k], T_out) * face_r(i + 1) * (T[i, k] - T_out) / distance(i))
            push!(eqs, Q_flow_z[i, k] ~ k == 1 ? 0 : conductivity_between(T[i, k - 1], T[i, k]) * face_z(i) * (T[i, k - 1] - T[i, k]) / dz)
            capacity = solid_density(material) * solid_heat_capacity(material, T[i, k]) * face_z(i) * dz
            push!(eqs, D(T[i, k]) ~ net_heat(i, k) / capacity)
        end
    end
    append!(eqs, [Q_flow_z[i, n_z + 1] ~ 0 for i in 1:n_r])

    start.T === nothing && throw(ArgumentError("a wall starts from its temperature T"))
    start_values = [T => filled(start.T, n_r, n_z)]
    balances = [in_balance(net_heat(i, k), solid_conductivity(material, T[i, k]) * face_r(i + 1) / dr) for i in 1:n_r for k in 1:n_z]
    return System(eqs, t, vars, q.parameters; name, systems = [inner, outer], starting(start, start_values, balances)...)
end
