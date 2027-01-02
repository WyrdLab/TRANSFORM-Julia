export PipeWithWall

"""
    PipeWithWall(; name, medium, geometry::StraightPipe, material, thickness, start, heat_transfer, start_wall = FixedStart(T = 298.15),
                 n = 1, n_r = 1, n_parallel = 1, pipe options...)

A [`GenericPipe`](@ref) in a cylindrical wall with `n_r` radial nodes. `heat_port` is the outer face of the wall. The other
keywords are those of `GenericPipe`. Only for a round pipe of one diameter, a [`StraightPipe`](@ref). TRANSFORM: `Fluid.Pipes.GenericPipe_withWall`.

For a wall of several layers, such as a pipe with insulation, give `material`, `thickness` and if they differ also `n_r` and `start_wall` as tuples, from the inside out:
`material = (SS316(), FiberGlass()), thickness = (0.003, 0.05), n_r = (1, 5)`. The layers are `wall`, `wall_2`, and so on. They touch without a gap, and `Q_gen` is made in the fluid, not in them: for a contact resistance, heat made in the wall or substances in it join a `GenericPipe` to a `Conduction`. TRANSFORM: `GenericPipe_withWallAndInsulation`, `GenericPipe_withWallx2`.
"""
@component function PipeWithWall(;
        name, medium, geometry::StraightPipe, material, thickness, start, heat_transfer = TwoRegionNusselt(), start_wall = FixedStart(T = 298.15),
        n = 1, n_r = 1, n_parallel = 1, options...
    )
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    @named heat_port = HeatPort(; n)
    @named pipe = GenericPipe(; medium, geometry, start, heat_transfer, n, n_parallel, options...)
    each(x, i) = x isa Tuple ? x[i] : x
    layers = [
        CylinderWall(;
            name = i == 1 ? :wall : Symbol(:wall_, i), material = each(material, i), r_inner = nothing, thickness = each(thickness, i), length = nothing, n_r = each(n_r, i), n_z = n, start = each(start_wall, i),
            n_parallel = nothing
        ) for i in 1:(material isa Tuple ? length(material) : 1)
    ]
    eqs = [
        connect(port_a, pipe.port_a)
        connect(port_b, pipe.port_b)
        connect(pipe.heat_port, layers[1].inner)
        [connect(a.outer, b.inner) for (a, b) in zip(layers, layers[2:end])]
        connect(layers[end].outer, heat_port)
    ]
    # The wall takes its size from the pipe, so changing the pipe's diameter moves both. `ParentScope` in the call above would
    # be shorter, but ModelingToolkit 11.50 loses a level of a nested name when this component is itself inside another.
    bindings = []
    r_inner = pipe.geometry.diameter / 2
    for wall in layers
        append!(bindings, [wall.r_inner => r_inner, wall.length => pipe.geometry.length, wall.n_parallel => pipe.n_parallel])
        r_inner += wall.thickness
    end
    return System(eqs, t, [], []; name, systems = [port_a, port_b, heat_port, pipe, layers...], bindings)
end
