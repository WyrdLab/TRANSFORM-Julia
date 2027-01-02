export Box, Cylinder, Sphere, solid_volume

"The shape of a solid in [`Conduction`](@ref): [`Box`](@ref), [`Cylinder`](@ref) or [`Sphere`](@ref), with three directions."
abstract type Solid3D end

"    Box(; x, y = 1, z = 1)\n\nA block with these lengths in m. Directions 1, 2 and 3 are `x`, `y` and `z`."
struct Box <: Solid3D
    x::Float64
    y::Float64
    z::Float64
    Box(; x, y = 1, z = 1) = new(x, y, z)
end

"""
    Cylinder(; r_inner = 0, r_outer, length, angle = 2π)

A cylinder, a tube, or the part of one within `angle`. Direction 1 is the radius, 2 goes around, 3 along the axis.
"""
struct Cylinder <: Solid3D
    r_inner::Float64
    r_outer::Float64
    length::Float64
    angle::Float64
    Cylinder(; r_inner = 0, r_outer, length, angle = 2π) = new(r_inner, r_outer, length, angle)
end

"""
    Sphere(; r_inner = 0, r_outer, angle = 2π, polar = (0, π))

A ball, a shell, or a part of one. Direction 1 is the radius, 2 goes around the axis by `angle`, 3 from pole to pole between the two angles `polar`.
"""
struct Sphere <: Solid3D
    r_inner::Float64
    r_outer::Float64
    angle::Float64
    polar::NTuple{2, Float64}
    Sphere(; r_inner = 0, r_outer, angle = 2π, polar = (0, π)) = new(r_inner, r_outer, angle, polar)
end

limits(g::Box) = ((0.0, g.x), (0.0, g.y), (0.0, g.z))
limits(g::Cylinder) = ((g.r_inner, g.r_outer), (0.0, g.angle), (0.0, g.length))
limits(g::Sphere) = ((g.r_inner, g.r_outer), (0.0, g.angle), g.polar)

# Heat flows along a direction through an area that is, up to a factor for each line of cells, `area_along`
area_along(::Box, d) = one
area_along(::Cylinder, d) = d == 1 ? identity : one
area_along(::Sphere, d) = d == 1 ? abs2 : d == 3 ? (x -> max(0, sin(x))) : one
cos_drop(a, b) = 2 * sin((a + b) / 2) * sin((b - a) / 2) # cos(a) - cos(b), also for a thin slice
# The factor, from the edges of the cell in the other two directions. Around an axis it is exact but for the cells that touch it
line_factor(::Box, d, a, b, c) = prod(x[2] - x[1] for (k, x) in enumerate((a, b, c)) if k != d)
function line_factor(::Cylinder, d, r, angle, z)
    width(x) = x[2] - x[1]
    d == 1 && return width(angle) * width(z)
    d == 2 && return (r[1] > 0 ? log(r[2] / r[1]) : 2.0) * width(z)
    return width(angle) * (r[2]^2 - r[1]^2) / 2
end
function line_factor(::Sphere, d, r, angle, polar)
    width(x) = x[2] - x[1]
    d == 1 && return width(angle) * cos_drop(polar...)
    d == 2 && return width(r) * (any(x -> sin(x) < 1.0e-9, polar) ? width(polar) / sin(sum(polar) / 2) : log(tan(polar[2] / 2) / tan(polar[1] / 2)))
    return width(r) * width(angle)
end

# Gauss points and weights on 0 to 1, in 16 pieces that get smaller towards both ends, where a small area makes the integrals steep
const GAUSS = let x = [0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975363], w = [0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763]
    half = [0.0; 0.5 .* 4.0 .^ (-12:0)]
    pieces = [half; reverse(1 .- half[1:(end - 1)])]
    points = [(a + (b - a) * (1 + s * x) / 2, (b - a) * w / 2) for (a, b) in zip(pieces[1:(end - 1)], pieces[2:end]) for (x, w) in zip(x, w) for s in (-1, 1)]
    (first.(points), last.(points))
end

"""
Resistances of a cell between `x1` and `x2` whose area grows as `area(x)`, for a conductivity of 1: `first`, `cross` and `last`. Between its faces the heat flow changes in step with the volume
passed, from Φ1 to Φ2: that is exact for a steady wall with the same heat source everywhere in the cell. Then the temperature at the first face is
`first * Φ1 + cross * Φ2` above the mean of the cell, and the mean `cross * Φ1 + last * Φ2` above the last face.
"""
function cell_resistances(area, x1, x2)
    x = x1 .+ (x2 - x1) .* GAUSS[1]
    w = (x2 - x1) .* GAUSS[2]
    passed(x) = area === identity ? (x^2 - x1^2) / (x2^2 - x1^2) : area === abs2 ? (x^3 - x1^3) / (x2^3 - x1^3) : area === one ? (x - x1) / (x2 - x1) : cos_drop(x1, x) / cos_drop(x1, x2)
    s, A = passed.(x), area.(x)
    return (first = sum(w .* (1 .- s) .^ 2 ./ A), cross = sum(w .* s .* (1 .- s) ./ A), last = sum(w .* s .^ 2 ./ A))
end

"""
The matrix `G` of a line of cells: the heat flow through face `k` is `sum(G[k, j] * drop[j])`, with `drop[j]` the conductivity times the fall of temperature across face `j`, from the mean of
one cell to that of the next or to the face itself at an end. `closed`: a ring. `open_a`, `open_b`: whether heat can pass the ends. Rows and columns of faces without heat flow are 0.

Between two cells the heat flow is a line in the volume passed, and its slope comes from the faces next to it. Not from a port if there is another: the flow there may jump, and then the cell after the
first would at once move the wrong way, as `parabolicFluxWeights` in TRANSFORM explains.
"""
function line_matrix(area, edges; closed = false, open_a = false, open_b = false)
    n = length(edges) - 1
    cells = [cell_resistances(area, edges[i], edges[i + 1]) for i in 1:n]
    V = [area === identity ? (b^2 - a^2) / 2 : area === abs2 ? (b^3 - a^3) / 3 : area === one ? b - a : cos_drop(a, b) for (a, b) in zip(edges[1:n], edges[2:end])]
    M = zeros(n + 1, n + 1)
    if !closed
        M[1, 1], M[1, 2] = cells[1].first, cells[1].cross
        M[n + 1, n], M[n + 1, n + 1] = cells[n].cross, cells[n].last
    end
    for k in (closed ? 1 : 2):n
        before, after = cells[mod1(k - 1, n)], cells[k]
        V_before, V_after = V[mod1(k - 1, n)], V[k]
        M[k, k] += before.cross + before.last + after.first + after.cross
        # Two faces for the slope: those on both sides, without the ports if one is left
        use_before, use_after = closed || k > 2 || !open_a, closed || k < n || !open_b
        use_before || use_after || (use_before = use_after = true)
        slope = (after.cross * V_after - before.cross * V_before) / (use_before * V_before + use_after * V_after)
        M[k, use_after ? (closed ? mod1(k + 1, n) : k + 1) : k] += slope
        M[k, use_before ? (closed ? mod1(k - 1, n) : k - 1) : k] -= slope
    end
    passes = [k for k in 1:(n + 1) if 1 < k <= n || k == 1 && (open_a || closed) || k == n + 1 && open_b]
    G = zeros(n + 1, n + 1)
    isempty(passes) || (G[passes, passes] = inv(M[passes, passes]))
    far = abs.(G) .< 1.0e-13 .* min.(maximum(abs, G; dims = 1), maximum(abs, G; dims = 2)) # of its row and its column: the cells may differ by orders of magnitude
    G[far] .= 0
    closed && (G[n + 1, :] = G[1, :])
    return G
end

# A number of equal cells, or where their edges are, from any start and in any unit
function cell_edges((a, b), n)
    n isa Integer && return collect(range(a, b; length = n + 1))
    return a .+ (b - a) .* (n .- n[1]) ./ (n[end] - n[1])
end
volumes(g::Solid3D, edges) = [
    line_factor(g, 1, (edges[d][i[d]:(i[d] + 1)] for d in 1:3)...) * (g isa Box ? edges[1][i[1] + 1] - edges[1][i[1]] : g isa Cylinder ? (edges[1][i[1] + 1]^2 - edges[1][i[1]]^2) / 2 : (edges[1][i[1] + 1]^3 - edges[1][i[1]]^3) / 3)
        for i in CartesianIndices(length.(edges) .- 1)
]

"    solid_volume(geometry, n = (1, 1, 1))\n\nThe volume in m³ of each cell of a [`Conduction`](@ref), as an array with three dimensions. Its `sum` is that of the solid."
solid_volume(g::Solid3D, n = (1, 1, 1)) = volumes(g, cell_edges.(limits(g), three(n)))
three(n) = n isa Tuple ? (n..., ntuple(_ -> 1, 3 - length(n))...) : (n, 1, 1)
