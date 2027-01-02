export PlateHX, plate_channels, printed_channels

"""
    PlateHX(; name, side_1, side_2, wall, n = 10, n_r = 1, counter_flow = true, n_parallel = 1)

Two fluids in channels of any section on the two sides of a flat wall. TRANSFORM: `GenericDistributed_HX` with the geometries `CompactPlateHX` and `PrintedCircuitHX`.

- `side_1`, `side_2`: the keywords of a [`GenericPipe`](@ref) for one channel, `(; medium, geometry, heat_transfer, start, ...)`, and how many there are in one unit, `n_channels = 1`.
- `wall = (; geometry, material)`: a [`Box`](@ref) with its thickness, its length and all the width between the two sides of one unit. With `start` if it does not start as warm as `side_1`.
- `n`: volumes along each side; mixed volumes transfer too little heat, so compare with `2n`. `n_r`: cells across the wall.
- `n_parallel`: units. The flows at `port_a1`, `port_b1`, `port_a2` and `port_b2` are those of all of them. With `counter_flow` the two flow against each other when both go from a to b.

[`plate_channels`](@ref) and [`printed_channels`](@ref) give the sizes for the usual stacks:

    sizes = plate_channels(height_1 = 0.004, height_2 = 0.006, width = 0.2, length = 0.5, thickness = 5e-4, n_2 = 2)
    PlateHX(side_1 = (; sizes.side_1..., medium, heat_transfer, start), side_2 = (; sizes.side_2..., ...), wall = (; geometry = sizes.wall, material))
"""
@component function PlateHX(; name, side_1, side_2, wall, n = 10, n_r = 1, counter_flow = true, n_parallel = 1)
    ports = [FluidPort(; side.medium, name = Symbol(:port_, face, k)) for (k, side) in enumerate((side_1, side_2)) for face in (:a, :b)]
    channels = map((:channel_1, :channel_2), (side_1, side_2)) do name, side
        options = Base.structdiff(side, NamedTuple{(:n_channels,)})
        GenericPipe(; name, heat_transfer = TwoRegionNusselt(), wall_found = side.start isa SteadyStart, options..., n, n_parallel = get(side, :n_channels, 1) * n_parallel)
    end
    start = side_1.start
    warm_wall = !haskey(wall, :start)
    warm_wall && (wall = (; wall..., start = start isa FixedStart ? FixedStart(T = 300.0) : SteadyStart(T = 300.0)))
    wall = Conduction(; name = :wall, wall..., n = (n_r, n), ports = (:a1, :b1), n_parallel)
    @named facing = HeatConductance(; UA = Inf, n, counter_flow)
    @variables Q_flow(t) [description = "Heat flow rate from side 1 into the wall"]
    eqs = [
        connect(ports[1], channels[1].port_a), connect(channels[1].port_b, ports[2]), connect(ports[3], channels[2].port_a), connect(channels[2].port_b, ports[4]),
        connect(channels[1].heat_port, wall.port_a1), connect(wall.port_b1, facing.port_a), connect(facing.port_b, channels[2].heat_port),
        Q_flow ~ sum(wall.port_a1.Q_flow[i] for i in 1:n),
    ]
    # In place of the 300 K above
    temperatures = [wall.T => [channels[1].T[k] for i in 1:n_r, k in 1:n, j in 1:1]]
    warm = !warm_wall ? (;) : start isa FixedStart ? (; initial_conditions = temperatures) : (; guesses = temperatures)
    return System(eqs, t, [Q_flow], []; name, systems = [ports; channels...; wall; facing], warm...)
end

"""
    plate_channels(; height_1, height_2 = height_1, width, length, thickness, n_1 = 1, n_2 = 1)

Sizes for a [`PlateHX`](@ref) of flat plates with `n_1` and `n_2` channels in turn: as many on both sides, or one more on the side that lies outside. The outer faces of the stack pass no heat.
"""
function plate_channels(; height_1, height_2 = height_1, width, length, thickness, n_1 = 1, n_2 = 1)
    abs(n_1 - n_2) <= 1 || throw(ArgumentError("channels in turn differ by one at most"))
    walls = n_1 + n_2 - 1
    side(height, n) = (; geometry = FlowChannel(CrossSection(:rectangle; width, height); length, heated = walls * width / n), n_channels = n)
    return (side_1 = side(height_1, n_1), side_2 = side(height_2, n_2), wall = Box(x = thickness, y = length, z = walls * width))
end

"""
    printed_channels(; radius_1, radius_2 = radius_1, plate_1 = 2radius_1, plate_2 = 2radius_2, pitch_1 = 2radius_1, pitch_2 = 2radius_2, length, n_1 = 1, n_2 = 1, factor = 1)

Sizes for a [`PlateHX`](@ref) of plates with half-round channels etched into them, bonded in turn: `(n_1, n_2)` is (1, 1), (2, 1) or (1, 2). `plate_1` is the thickness of the plates of side 1 and `pitch_1` the distance of their
channels. The wall is as thick as the metal left between two rows if it were spread evenly, times `factor`, and each channel gives off heat all around.
"""
function printed_channels(; radius_1, radius_2 = radius_1, plate_1 = 2radius_1, plate_2 = 2radius_2, pitch_1 = 2radius_1, pitch_2 = 2radius_2, length, n_1 = 1, n_2 = 1, factor = 1)
    (n_1, n_2) in ((1, 1), (2, 1), (1, 2)) || throw(ArgumentError("the rows are (1, 1), (2, 1) or (1, 2)"))
    side(r, n) = (; geometry = FlowChannel(; area = π * r^2 / 2, perimeter = (2 + π) * r, length), n_channels = n)
    metal(plate, r, pitch) = plate - π * r^2 / 2pitch
    thickness = factor * (metal(plate_1, radius_1, pitch_1) + metal(plate_2, radius_2, pitch_2)) / 2
    return (side_1 = side(radius_1, n_1), side_2 = side(radius_2, n_2), wall = Box(x = thickness, y = length, z = pitch_1 + pitch_2))
end
