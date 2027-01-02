export RodLattice, RodDuct

# Flow along rods. As with a `Shell`, the component that has the rods binds their size and number.
along_rods() = @parameters tube_diameter tube_length n_tubes

"""
    RodLattice(; pitch, length, pattern = :square, roughness = 2.5e-5, height = nothing)

The channel that belongs to one rod in a wide field of rods, `:square` or `:triangular`, with `pitch` from centre to centre. The flow goes up: without a `height` the whole `length` counts.
TRANSFORM: `SquareSubChannel`, `TriangularSubChannel` in the centre; the triangular one there belongs to half a rod.
"""
Base.@kwdef struct RodLattice <: AbstractPipeGeometry
    pitch::Float64
    length::Float64
    pattern::Symbol = :square
    roughness::Float64 = 2.5e-5
    height::Union{Float64, Nothing} = nothing
end
function pipe_geometry(s::RodLattice, n; name)
    s.pattern in (:square, :triangular) || throw(ArgumentError("pattern is :square or :triangular"))
    rods = along_rods()
    own = @parameters pitch = s.pitch
    cell = s.pattern === :square ? pitch^2 : sqrt(3) / 2 * pitch^2
    return channel(s, n, [rods; own], rods[3] * cell, 0; name)
end

"""
    RodDuct(; width, length, shape = :square, n_unheated = 0, wire = 0, roughness = 2.5e-5, height = nothing)

The inside of a duct with rods in it. `shape`: `:square`, `:hexagonal`, both with `width` from wall to wall, or `:round`. `n_unheated` rods without fuel have the size of the others. `wire` is the
diameter of a wire around each fuel rod. Without a `height` the whole `length` counts. TRANSFORM: `CoreSubchannels.Assembly`.
"""
Base.@kwdef struct RodDuct <: AbstractPipeGeometry
    width::Float64
    length::Float64
    shape::Symbol = :square
    n_unheated::Float64 = 0.0
    wire::Float64 = 0.0
    roughness::Float64 = 2.5e-5
    height::Union{Float64, Nothing} = nothing
end
function pipe_geometry(s::RodDuct, n; name)
    haskey(DUCTS, s.shape) || throw(ArgumentError("shape is one of $(keys(DUCTS))"))
    rods = along_rods()
    own = @parameters width = s.width n_unheated = s.n_unheated wire = s.wire
    area, wall = DUCTS[s.shape]
    return channel(s, n, [rods; own], area * width^2, wall * width; name, n_unheated, wire)
end
# Area over width², length of the wall over width
const DUCTS = (square = (1, 4), hexagonal = (sqrt(3) / 2, 2 * sqrt(3)), round = (π / 4, π))

# Takes the rods off an empty space
function channel(s, n, given, empty_area, wall; name, n_unheated = 0, wire = 0)
    tube_diameter, tube_length, n_tubes = given[1:3]
    @parameters length = s.length roughness = s.roughness
    @parameters height = s.height === nothing ? length : s.height
    @parameters dlength = length / n dheight = height / n
    @parameters area = empty_area - π / 4 * ((n_tubes + n_unheated) * tube_diameter^2 + n_tubes * wire^2)
    @parameters diameter = 4 * area / (wall + π * ((n_tubes + n_unheated) * tube_diameter + n_tubes * wire))
    @parameters perimeter = π * tube_diameter * n_tubes * tube_length / length
    return System(Equation[], t, [], [given..., length, roughness, height, area, diameter, perimeter, dlength, dheight]; name)
end
