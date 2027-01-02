export HeatExchanger

"""
    HeatExchanger(; name, tube, shell, n = 10, n_tubes = 1, n_r = 2, fouling = 0, counter_flow = true, n_parallel = 1)

Two fluids with the wall of round tubes between them, each divided into `n` volumes along its way. TRANSFORM: `HeatExchangers.GenericDistributed_HX`.

- `tube = (; medium, geometry, material, thickness, start, ...)`: the keywords of a [`PipeWithWall`](@ref), for one tube with a [`StraightPipe`](@ref). The wall starts as warm as the
  fluid in the tubes, unless you give `start_wall`.
- `shell = (; medium, geometry, heat_transfer, start, ...)`: the keywords of a [`GenericPipe`](@ref), with a [`Shell`](@ref). Both have `TwoRegionNusselt()` unless you give another `heat_transfer`.
- `port_a_tube` to `port_b_tube`, `port_a_shell` to `port_b_shell`: with `counter_flow` the two flow against each other when both go from a to b.
- `n_tubes` in one shell; `n_parallel` is the number of exchangers. The flows at the ports are those of all of them.
- `n_r`: nodes across the wall. `fouling`: a layer around the tubes, in m²·K/W of their outside. Give it a small value, not 0, if you
  want to change it after compiling.
- `n`: mixed volumes transfer too little heat. Compare the result with that of `2n`.

`Q_flow_tube` and `Q_flow_shell` are the heat flows into the fluids. The parts are `hx.tube.pipe`, `hx.tube.wall` and `hx.shell`, each with its variables and parameters. The shell loses no
heat to the outside, and a flow across the tubes, as between baffles, is not known to the correlations here: give its coefficient as a [`ConstantCoefficient`](@ref).
"""
@component function HeatExchanger(; name, tube, shell, n = 10, n_tubes = 1, n_r = 2, fouling = 0, counter_flow = true, n_parallel = 1)
    medium_tube, medium_shell, fouled = tube.medium, shell.medium, fouling != 0
    start_wall = tube.start isa FixedStart ? FixedStart(T = tube.start.T) : SteadyStart(T = tube.start.T)
    tube = PipeWithWall(; name = :tube, start_wall, tube..., n, n_r, n_parallel = n_tubes * n_parallel)
    shell = GenericPipe(; name = :shell, heat_transfer = TwoRegionNusselt(), shell..., n, n_parallel)
    @named port_a_tube = FluidPort(; medium = medium_tube)
    @named port_b_tube = FluidPort(; medium = medium_tube)
    @named port_a_shell = FluidPort(; medium = medium_shell)
    @named port_b_shell = FluidPort(; medium = medium_shell)
    @named layer = HeatConductance(; UA = fouled ? nothing : Inf, n, counter_flow)
    vars = @variables begin
        Q_flow_tube(t), [description = "Heat flow rate into the fluid in the tubes"]
        Q_flow_shell(t), [description = "Heat flow rate into the fluid in the shell"]
    end
    eqs = [
        connect(port_a_tube, tube.port_a), connect(tube.port_b, port_b_tube),
        connect(port_a_shell, shell.port_a), connect(shell.port_b, port_b_shell),
        connect(tube.heat_port, layer.port_a), connect(layer.port_b, shell.heat_port),
        Q_flow_tube ~ sum(tube.pipe.heat_port.Q_flow[i] for i in 1:n),
        Q_flow_shell ~ sum(shell.heat_port.Q_flow[i] for i in 1:n),
    ]
    # One size for each thing: the shell takes those of the tubes
    outside = tube.pipe.geometry.diameter + 2 * tube.wall.thickness
    bindings = [
        shell.geometry.tube_diameter => outside,
        shell.geometry.tube_length => tube.pipe.geometry.length,
        shell.geometry.n_tubes => tube.pipe.n_parallel / shell.n_parallel,
    ]
    pars = fouled ? (@parameters fouling = fouling [description = "Thermal resistance of the layer around the tubes in m²·K/W"]) : []
    fouled && push!(bindings, layer.UA => π * outside * tube.pipe.geometry.length * tube.pipe.n_parallel / only(pars))
    return System(eqs, t, vars, pars; name, systems = [port_a_tube, port_b_tube, port_a_shell, port_b_shell, tube, shell, layer], bindings)
end
