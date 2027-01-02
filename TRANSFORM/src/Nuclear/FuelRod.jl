export FuelRod, Layer

"""
    Layer(material, thickness, n = 1)

A layer of a [`FuelRod`](@ref) with `n` nodes along the radius.
"""
struct Layer
    material::AbstractSolid
    thickness::Float64
    n::Int
    Layer(material, thickness, n = 1) = new(material, thickness, n)
end

"""
    FuelRod(; name, layers, length, heat = nothing, r_inner = 0, n = 1, start = FixedStart(T = 298.15), n_parallel = 1)

A round rod of `layers` from the inside out, such as fuel, gap and cladding, with conduction along the radius and along the axis. The heat is made in the first layer, evenly across it.
TRANSFORM: `Nuclear.FuelModels.Regions_1_FD2DCyl` to `Regions_3_FD2DCyl`.

- `layers`: for example `[Layer(UO2(), 0.0041, 5), Layer(HeliumGap(), 0.0001), Layer(ZrNb(), 0.0006, 2)]`. Each node lies where a parabola has the mean of its ring.
- `heat`: that made in all rods in W, one number or expression for each of the `n` pieces of the length. `nothing` leaves the variable `heat` free, for the model around to give an equation.
- `r_inner`: the radius of a hole in the middle. No heat crosses it, nor the ends.
- `outer`: the heat port at the surface, one element for each piece of the length, with the heat flow of all `n_parallel` rods.
- `start`: a [`FixedStart`](@ref) or a [`SteadyStart`](@ref) with `T`, a number or a matrix: one row for each node across.

`T[i, k]` are the temperatures, `T_fuel` is the mean of the first layer. With constant conductivity and nothing that differs along the rod the steady temperatures are exact for any number
of nodes, and so is the mean without a hole; with one of 2 mm in a radius of 5 mm the rise of the mean
is 5 % too high with one node and 0.1 % with seven. Along the axis the rod is as coarse as `n`.
"""
@component function FuelRod(; name, layers, length, heat = nothing, r_inner = 0, n = 1, start = FixedStart(T = 298.15), n_parallel = 1)
    given = heat
    @named outer = HeatPort(; n)
    q = Quantities()
    length, r_inner, n_parallel = quantity!(q, :length, length), quantity!(q, :r_inner, r_inner), quantity!(q, :n_parallel, n_parallel)
    thickness = quantity!(q, :thickness, [layer.thickness for layer in layers])
    n_r = sum(layer.n for layer in layers)
    vars = @variables begin
        (T(t))[1:n_r, 1:n], [description = "Temperature of each node"]
        (Q_flow_r(t))[1:(n_r + 1), 1:n], [description = "Outward heat flow rate through each face, one rod"]
        (Q_flow_z(t))[1:n_r, 1:(n + 1)], [description = "Heat flow rate along the axis, one rod"]
        (heat(t))[1:n], [description = "Heat made in each piece of the length, all rods"]
        T_fuel(t), [description = "Mean temperature of the first layer"]
    end
    dz = length / n

    # Of each node: its material, layer, inner and outer radius
    rings = []
    for (l, layer) in enumerate(layers), i in 1:layer.n
        r = r_inner + sum(thickness[j] for j in 1:(l - 1); init = 0)
        push!(rings, (; layer.material, l, r_1 = r + (i - 1) * thickness[l] / layer.n, r_2 = r + i * thickness[l] / layer.n))
    end
    node(r) = sqrt((r.r_1^2 + r.r_2^2) / 2)
    section(r) = π * (r.r_2^2 - r.r_1^2)
    conductivity(i, k) = solid_conductivity(rings[i].material, T[i, k])
    # Resistance times conductivity from the radius a to b, for the heat flow at the face r: the exact steady solution, in the first layer with heat made evenly
    function path(l, a, b, r)
        l == 1 || return log(b / a) / (2π * dz)
        return ((b^2 - a^2) / 4 - r_inner^2 / 2 * log(b / a)) / (π * dz * (r^2 - r_inner^2))
    end
    function resistance(i, k)
        this, next, r = rings[i], rings[i + 1], rings[i].r_2
        this.l == next.l && return path(this.l, node(this), node(next), r) / ((conductivity(i, k) + conductivity(i + 1, k)) / 2)
        return path(this.l, node(this), r, r) / conductivity(i, k) + path(next.l, r, node(next), r) / conductivity(i + 1, k)
    end
    heated = sum(section(r) for r in rings if r.l == 1)
    net_heat(i, k) = Q_flow_r[i, k] - Q_flow_r[i + 1, k] + Q_flow_z[i, k] - Q_flow_z[i, k + 1] + (rings[i].l == 1 ? heat[k] / n_parallel * section(rings[i]) / heated : 0)

    eqs = Equation[T_fuel ~ sum(T[i, k] * section(rings[i]) for i in 1:n_r for k in 1:n if rings[i].l == 1) / heated / n]
    for k in 1:n
        push!(eqs, Q_flow_r[1, k] ~ 0, outer.Q_flow[k] ~ -n_parallel * Q_flow_r[n_r + 1, k])
        push!(eqs, Q_flow_r[n_r + 1, k] ~ (T[n_r, k] - outer.T[k]) * conductivity(n_r, k) / path(rings[n_r].l, node(rings[n_r]), rings[n_r].r_2, rings[n_r].r_2))
        append!(eqs, [Q_flow_r[i + 1, k] ~ (T[i, k] - T[i + 1, k]) / resistance(i, k) for i in 1:(n_r - 1)])
        for i in 1:n_r
            push!(eqs, Q_flow_z[i, k] ~ k == 1 ? 0 : (conductivity(i, k - 1) + conductivity(i, k)) / 2 * section(rings[i]) * (T[i, k - 1] - T[i, k]) / dz)
            capacity = solid_density(rings[i].material) * solid_heat_capacity(rings[i].material, T[i, k]) * section(rings[i]) * dz
            push!(eqs, D(T[i, k]) ~ net_heat(i, k) / capacity)
        end
    end
    append!(eqs, [Q_flow_z[i, n + 1] ~ 0 for i in 1:n_r])
    if given !== nothing
        each = quantity!(q, :heat_given, given isa AbstractVector ? filled(given, n) : given)
        append!(eqs, [heat[k] ~ at(each, k) for k in 1:n])
    end
    balances = [net_heat(i, k) / 10 for i in 1:n_r for k in 1:n] # in units of 10 W, see ADR 5
    return System([q.equations; eqs], t, [q.variables; vars], q.parameters; name, systems = [outer], starting(start, [T => filled(start.T, n_r, n)], balances)...)
end
