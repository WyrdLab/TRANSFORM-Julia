export Conduction

"""
    Conduction(; name, material, geometry, n = 1, ports = (:a1, :b1), start, q = 0, diffusing = (;), C_start = 0, source = 0, velocity = (0, 0, 0), n_parallel = 1)

Heat conduction in a solid in one, two or three directions, and the diffusion of substances in it.

- `geometry`: a [`Box`](@ref), [`Cylinder`](@ref) or [`Sphere`](@ref). Its sizes are numbers; other sizes need a new compilation.
- `n`: cells along each direction, as in `n = 5` or `(5, 1, 10)`. In place of a number a vector of edges for cells of unequal size, as in `n = ([0, 1, 3, 10], 1, 4)`.
- `ports`: where heat can pass. `:a1` and `:b1` are the two ends of direction 1 and so on; `:cells` lets heat into every cell. They are heat ports `port_a1`, ..., with an element for
  each cell there, the lower direction first. Other faces are adiabatic. A full circle is closed, and an axis or a pole has no port.
- `start`: a [`FixedStart`](@ref) or [`SteadyStart`](@ref); its `T` is a number or an array of the size `n`.
- `q`: heat source in W/m³. A number, an expression in time, a function of the temperature of a cell, as in `q = T -> j^2 * resistivity(T)`, or an array of these of the size `n`.
- `diffusing`: substances and their diffusion coefficients in m²/s, numbers or functions of the temperature, as in `diffusing = (hydrogen = DIFFUSION[:H2_SS316],)`. Each has
  the same faces as the heat, as ports `hydrogen_a1`, ..., see [`MolePort`](@ref), a start concentration `C_start` and a `source` in mol/(m³·s), as `q` but with functions of the concentrations,
  as in `source = C -> -decay * C.hydrogen`. For several substances these are named tuples. Substances do not change the material.
- `velocity`: of a material that moves through the component along each direction, in m/s. It carries heat and substances (in TRANSFORM only heat), and enters with the temperature and concentration of
  the port there. The flows at those ports contain what the material carries, its heat counted from 298.15 K, so that two of them can be joined; without a port it leaves as it is. To cool or heat the
  material on its way, use `:cells` or the other faces. Not along a radius or around an axis.
- `n_parallel`: the flows at the ports are those of this many solids together.

`T[i, j, k]` is the mean temperature of a cell, and `C_hydrogen[i, j, k]` its mean concentration. One cell is a lumped wall. At rest, along one direction, with a constant conductivity and a uniform heat
source the mean and the flows are exact for any number of cells. Else the error falls with the square of the cell size, and only in proportion to it where the material moves, and where a solid is
warmer on one side of its axis or pole than on the other. TRANSFORM: `DiscretizedModels.Conduction_1D` to `3D`, `HMTransfer_1D` to `3D`, `ClassicalMethod.Cylinder_FD`,
`Volumes.SimpleWall` and `UnitVolume`.
"""
@component function Conduction(;
        name, material, geometry, n = 1, ports = (:a1, :b1), start, q = 0, diffusing = (;), C_start = 0, source = 0, velocity = (0, 0, 0), n_parallel = 1
    )
    edges = cell_edges.(limits(geometry), three(n))
    sizes = length.(edges) .- 1
    V = volumes(geometry, edges)
    inputs = Quantities()
    n_parallel = quantity!(inputs, :n_parallel, n_parallel)
    # A source in cell i. `now` are the temperature or the concentrations there
    function in_cell(name, value)
        value isa AbstractArray && (values = filled3(value, sizes); return (i, now) -> values[i] isa Function ? values[i](now) : values[i])
        value isa Function && return (i, now) -> value(now)
        x = quantity!(inputs, name, value)
        return (i, now) -> x
    end
    start.T === nothing && throw(ArgumentError("a solid starts from its temperature T"))
    known = (:cells, :a1, :b1, :a2, :b2, :a3, :b3)
    issubset(ports, known) || throw(ArgumentError("ports are $known"))

    closed(d) = d == 2 && !(geometry isa Box) && limits(geometry)[2][2] > 2π * (1 - 1.0e-9)
    for d in 1:3, (side, x) in zip((:a, :b), limits(geometry)[d])
        port = Symbol(side, d)
        port in ports && (closed(d) || d == 1 && x <= 0 && !(geometry isa Box) || geometry isa Sphere && d == 3 && sin(x) < 1.0e-12) && throw(ArgumentError("nothing passes at $port: a closed circle, an axis or a pole"))
    end
    moves(d) = !isequal(velocity[d], 0)
    any(d -> moves(d) && !(geometry isa Box || geometry isa Cylinder && d == 3), 1:3) && throw(ArgumentError("the solid cannot move along a radius or around an axis"))
    velocity = [moves(d) ? quantity!(inputs, Symbol(:velocity_, d), velocity[d]) : 0 for d in 1:3]
    matrices = [line_matrix(area_along(geometry, d), edges[d]; closed = closed(d), open_a = Symbol(:a, d) in ports, open_b = Symbol(:b, d) in ports) for d in 1:3]
    factor(d, i) = line_factor(geometry, d, (edges[k][i[k]:(i[k] + 1)] for k in 1:3)...)

    # The same for heat and for each substance. `level`: temperature or concentration; `coefficient`: conductivity or diffusion coefficient in a cell; `content(u)`: what 1 m³ of material holds
    parts, vars, eqs = System[], [], Equation[]
    function spread!(Port, prefix, level, rate, coefficient, potential, flow, content)
        net = zeros(Num, sizes)
        faces(d) = CartesianIndices(ntuple(k -> k == d ? 1 : sizes[k], 3)) # the cells at the first face
        cell(i, d, m) = CartesianIndex(ntuple(k -> k == d ? m : i[k], 3))
        for d in 1:3
            all(iszero, matrices[d]) && !moves(d) && continue
            m = sizes[d] + 1
            # Conductivity times fall of temperature across each face
            drop = only(@variables ($(Symbol(rate, :_drop_, d))(t))[1:m, 1:length(faces(d))])
            through = only(@variables ($(Symbol(rate, :_, d))(t))[1:m, 1:length(faces(d))] [description = "Flow through each face along this direction, one solid"])
            append!(vars, [drop, through])
            a, b = map((:a, :b)) do side
                Symbol(side, d) in ports || return nothing
                push!(parts, Port(; name = Symbol(prefix, side, d), n = length(faces(d))))
                return parts[end]
            end
            for (l, i) in enumerate(faces(d))
                side(k) = k == 0 ? (closed(d) ? cell(i, d, m - 1) : a) : k == m ? (closed(d) ? cell(i, d, 1) : b) : cell(i, d, k)
                u(s) = s isa CartesianIndex ? level[s] : getproperty(s, potential)[l]
                speed = moves(d) ? velocity[d] * sum(V[cell(i, d, k)] for k in 1:(m - 1)) / (edges[d][end] - edges[d][1]) : 0 # m³/s
                for k in 1:m
                    left, right = side(k - 1), side(k)
                    if left === nothing || right === nothing
                        push!(eqs, drop[k, l] ~ 0)
                    else
                        push!(eqs, drop[k, l] ~ (coefficient(left, right, l) + coefficient(right, left, l)) / 2 * (u(left) - u(right)))
                    end
                    row = matrices[d][k, :]
                    conducted = factor(d, i) * sum(row[j] * drop[j, l] for j in 1:m if row[j] != 0; init = 0)
                    # Through a face without a port the material goes as it is
                    carried = moves(d) ? max(speed, 0) * content(u(left === nothing ? right : left)) - max(-speed, 0) * content(u(right === nothing ? left : right)) : 0
                    push!(eqs, through[k, l] ~ conducted + carried)
                end
                a === nothing || push!(eqs, getproperty(a, flow)[l] ~ n_parallel * through[1, l])
                b === nothing || push!(eqs, getproperty(b, flow)[l] ~ -n_parallel * through[m, l])
                for k in 1:(m - 1)
                    net[cell(i, d, k)] += through[k, l] - through[k + 1, l]
                end
            end
        end
        if :cells in ports
            push!(parts, Port(; name = Symbol(prefix, :cells), n = length(net)))
            for (l, i) in enumerate(CartesianIndices(net))
                push!(eqs, getproperty(parts[end], potential)[l] ~ level[i])
                net[i] += getproperty(parts[end], flow)[l] / n_parallel
            end
        end
        return net
    end

    @variables (T(t))[1:sizes[1], 1:sizes[2], 1:sizes[3]] [description = "Mean temperature of each cell"]
    pushfirst!(vars, T)
    lambda(side, other, l) = solid_conductivity(material, side isa CartesianIndex ? T[side] : side.T[l])
    heat = in_cell(:q, q)
    net = spread!(HeatPort, :port_, T, :Q_flow, lambda, :T, :Q_flow, T -> solid_density(material) * solid_enthalpy(material, T))
    balances = [net[i] + V[i] * heat(i, T[i]) for i in CartesianIndices(V)]
    for i in CartesianIndices(V)
        push!(eqs, D(T[i]) ~ balances[i] / (solid_density(material) * solid_heat_capacity(material, T[i]) * V[i]))
    end
    start_values, given = Any[T => filled3(start.T, sizes)], Any[]
    thinnest(i) = minimum(d -> (geometry isa Box || d == 1 || geometry isa Cylinder && d == 3 ? 1 : edges[1][end]) * (edges[d][i[d] + 1] - edges[d][i[d]]), filter(d -> !all(iszero, matrices[d]), 1:3); init = Inf) # where heat can flow
    balances = Any[vec([in_balance(balances[i], solid_conductivity(material, T[i]) * V[i] / thinnest(i)^2) for i in CartesianIndices(V)]);]

    concentrations = NamedTuple(
        substance => only(@variables ($(Symbol(:C_, substance))(t))[1:sizes[1], 1:sizes[2], 1:sizes[3]] [description = "Mean concentration in each cell, mol/m³"]) for substance in keys(diffusing)
    )
    for (substance, coefficient) in pairs(diffusing)
        mine(x) = x isa NamedTuple ? x[substance] : x
        C = concentrations[substance]
        push!(vars, C)
        # At a face the coefficient of the cell: the temperature there is known only where heat passes too
        spreading(side, other, l) = (i = side isa CartesianIndex ? side : other; coefficient isa Function ? coefficient(T[i]) : isequal(coefficient, 0) ? 1.0e-30 : coefficient) # with 0 nothing would give the concentration at a port without a connection
        net = spread!(MolePort, Symbol(substance, :_), C, Symbol(:n_flow_, substance), spreading, :C, :n_flow, identity)
        made = in_cell(Symbol(:source_, substance), mine(source))
        append!(eqs, [D(C[i]) ~ net[i] / V[i] + made(i, map(C -> C[i], concentrations)) for i in CartesianIndices(V)])
        push!(given, C => filled3(mine(C_start), sizes))
    end
    return System([inputs.equations; eqs], t, [inputs.variables; vars], inputs.parameters; name, systems = parts, with_traces(starting(start, start_values, balances), given)...) # concentrations start at their values also in a steady start, as in a fluid
end
# An array may leave out the directions with one cell
filled3(x, sizes) = x isa AbstractArray && length(x) == prod(sizes) ? reshape(x, sizes) : filled(x, sizes...)

# So that a steady start solves the balances together. ModelingToolkit would take the temperature of one cell from the balance of its neighbour, where it stands with a tiny factor if the
# wall is thin: in a `PlateHX` the rounding error then grew by 1e5 from one volume to the next, and the start failed from 3 volumes on
as_a_whole(x) = x
@register_symbolic as_a_whole(x)
# The heat flow into a cell in units of 10 W, see ADR 5. Through a very thin wall it is a small difference of temperatures times a large conductance in W/K, and its rounding
# error alone would be above a tolerance of 1e-8: a 0.01 mm wall failed. So the unit grows with the conductance.
# The other side of this: a start does not see heat that is smaller still, such as 0.1 mW into a wall of 1 µm
in_balance(heat, conductance) = as_a_whole(heat / (10 + 1.0e-3 * conductance))
