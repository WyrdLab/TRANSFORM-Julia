export PipeWithWall

"""
    PipeWithWall(; name, medium, geometry::StraightPipe, material, thickness, start, heat_transfer, start_wall = FixedStart(T = 298.15),
                 n = 1, n_r = 1, n_parallel = 1, pipe options...)

A [`GenericPipe`](@ref) in a cylindrical wall with `n_r` radial nodes. `heat_port` is the outer face of the wall. The other
keywords are those of `GenericPipe`. Only for a round pipe of one diameter, a [`StraightPipe`](@ref). TRANSFORM: `Fluid.Pipes.GenericPipe_withWall`.
"""
@component function PipeWithWall(;
        name, medium, geometry::StraightPipe, material, thickness, start, heat_transfer = TwoRegionNusselt(), start_wall = FixedStart(T = 298.15),
        n = 1, n_r = 1, n_parallel = 1, options...
    )
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    @named heat_port = HeatPort(; n)
    @named pipe = GenericPipe(; medium, geometry, start, heat_transfer, n, n_parallel, options...)
    @named wall = CylinderWall(;
        material, r_inner = nothing, thickness, length = nothing, n_r, n_z = n, start = start_wall, n_parallel = nothing
    )
    eqs = [
        connect(port_a, pipe.port_a)
        connect(port_b, pipe.port_b)
        connect(pipe.heat_port, wall.inner)
        connect(wall.outer, heat_port)
    ]
    # The wall takes its size from the pipe, so changing the pipe's diameter moves both. `ParentScope` in the call above would
    # be shorter, but ModelingToolkit 11.50 loses a level of a nested name when this component is itself inside another.
    bindings = [
        wall.r_inner => pipe.geometry.diameter / 2
        wall.length => pipe.geometry.length
        wall.n_parallel => pipe.n_parallel
    ]
    return System(eqs, t, [], []; name, systems = [port_a, port_b, heat_port, pipe, wall], bindings)
end
