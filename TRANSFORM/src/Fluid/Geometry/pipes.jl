export AbstractPipeGeometry, StraightPipe, pipe_geometry

"""
    AbstractPipeGeometry

The shape of a pipe. A new shape defines `pipe_geometry(shape, n; name)`: a system for `n` volumes with the parameters
`diameter` (hydraulic), `area` (of the flow), `perimeter` (heated and wetted), `dlength`, `dheight` (rise from inlet to
outlet) and `roughness`, all in m or m², each one value for all volumes or an array of `n`.
"""
abstract type AbstractPipeGeometry end

"""
    StraightPipe(; diameter, length, roughness = 2.5e-5, height = 0)

A round pipe. `height` is how far the outlet is above the inlet.
"""
Base.@kwdef struct StraightPipe <: AbstractPipeGeometry
    diameter::Float64
    length::Float64
    roughness::Float64 = 2.5e-5
    height::Float64 = 0.0
end

function pipe_geometry(s::StraightPipe, n; name)
    @parameters diameter = s.diameter length = s.length roughness = s.roughness height = s.height
    @parameters area = π * diameter^2 / 4 perimeter = π * diameter dlength = length / n dheight = height / n
    return System(Equation[], t, [], [diameter, length, roughness, height, area, perimeter, dlength, dheight]; name)
end
