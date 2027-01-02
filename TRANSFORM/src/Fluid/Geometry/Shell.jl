export Shell

"""
    Shell(; diameter, core = 0, length, roughness = 2.5e-5, height = 0)
    Shell(; area, hydraulic_diameter, length, ...)

The space around the tubes of a [`HeatExchanger`](@ref), for a flow along them. Give the inner `diameter` of the empty shell, and the diameter of a `core` if the
tubes lie around one: the tubes are then taken off. One tube makes an annulus. Or give the `area` and the `hydraulic_diameter` that are left for the fluid. The heated area
is the outside of the tubes, which may be longer than the shell. TRANSFORM: `ShellAndTubeHX`, `ConcentricTubeHX`, `StraightPipeHX`.
"""
Base.@kwdef struct Shell <: AbstractPipeGeometry
    diameter::Union{Float64, Nothing} = nothing
    core::Float64 = 0.0
    area::Union{Float64, Nothing} = nothing
    hydraulic_diameter::Union{Float64, Nothing} = nothing
    length::Float64
    roughness::Float64 = 2.5e-5
    height::Float64 = 0.0
end

function pipe_geometry(s::Shell, n; name)
    # The tubes belong to the exchanger, which binds these three
    @parameters tube_diameter tube_length n_tubes
    @parameters length = s.length roughness = s.roughness height = s.height
    @parameters dlength = length / n dheight = height / n
    around = π * tube_diameter * n_tubes * tube_length / length # outside of all tubes, per length of the shell
    if s.diameter === nothing
        own = @parameters area = s.area diameter = s.hydraulic_diameter
    else
        empty = @parameters shell_diameter = s.diameter core = s.core
        free = π / 4 * (shell_diameter^2 - core^2) - around * tube_diameter / 4
        own = [empty; @parameters area = free diameter = 4 * free / (π * (shell_diameter + core) + around)]
    end
    @parameters perimeter = around
    return System(Equation[], t, [], [tube_diameter, tube_length, n_tubes, length, roughness, height, own..., perimeter, dlength, dheight]; name)
end
