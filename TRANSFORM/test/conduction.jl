# The wall against solutions of the heat equation (Nellis & Klein, "Heat Transfer", chapters 1 and 3), written out here
include("setup.jl")

@component function WallBetween(; name, T_inner = nothing, T_outer = nothing, n_z = 1, options...)
    @named wall = CylinderWall(; n_z, options...)
    eqs, systems = Equation[], [wall]
    for (port, T, name) in ((wall.inner, T_inner, :inside), (wall.outer, T_outer, :outside))
        T === nothing && continue # adiabatic
        face = FixedTemperature(; name, T, n = n_z)
        push!(systems, face)
        push!(eqs, connect(face.port, port))
    end
    return System(eqs, t, [], []; name, systems)
end
steel = ConstantSolid(rho = 7990.0, cp = 500.0, lambda = 15.0)
diffusivity = 15.0 / (7990.0 * 500.0)
order(errors) = log2(abs(errors[end - 1] / errors[end]))

@testset "steady heat flow through a cylinder" begin
    exact = 2π * 15.0 * 0.5 * (400 - 300) / log(0.03 / 0.01)
    errors = map((4, 8, 16, 32)) do n_r
        @named m = WallBetween(; T_inner = 400.0, T_outer = 300.0, node_at_inner = false, material = steel, r_inner = 0.01, thickness = 0.02, length = 0.5, n_r, n_parallel = 3)
        sys, sol = simulate(m, 5000.0)
        @test final(sol, sys.wall.outer.Q_flow[1]) ≈ -final(sol, sys.wall.inner.Q_flow[1]) rtol = 1.0e-6
        final(sol, sys.wall.inner.Q_flow[1]) / 3 - exact
    end
    @test abs(errors[end]) < 0.005 * exact
    @test order(errors) > 1.7
end

@testset "plane wall, one face suddenly hot, node at the other: $node_at_inner" for node_at_inner in (true, false)
    # A wall much thinner than its radius; the other face is adiabatic
    thickness, time = 0.02, 40.0
    at(x) = 400 - 400 / π * sum((-1)^k / (2k + 1) * exp(-((2k + 1) * π / 2)^2 * diffusivity * time / thickness^2) * cos((2k + 1) * π / 2 * x / thickness) for k in 0:20)
    errors = map((5, 10, 20, 40)) do n_r
        @named m = WallBetween(; T_outer = 400.0, material = steel, r_inner = 1.0e5 * thickness, thickness, length = 1.0, n_r, node_at_inner, start = FixedStart(T = 300.0))
        sys, sol = simulate(m, time)
        final(sol, sys.wall.T[1, 1]) - at(node_at_inner ? 0.0 : thickness / 2n_r)
    end
    @test abs(errors[end]) < 0.05
    @test order(errors) ≈ 2 atol = 0.1
end

@testset "axial conduction" begin
    # A cosine along an insulated wall keeps its shape and fades; the grid's own rate is known exactly
    n_z, L, time = 8, 0.1, 300.0
    dz = L / n_z
    shape = [cos(π * (k - 0.5) / n_z) for k in 1:n_z]
    rate = 4 * diffusivity / dz^2 * sin(π / (2n_z))^2
    @named m = WallBetween(; n_z, material = steel, r_inner = 0.02, thickness = 0.01, length = L, start = FixedStart(T = reshape(300 .+ 50shape, 1, n_z)))
    sys, sol = simulate(m, time)
    @test [final(sol, sys.wall.T[1, k]) for k in 1:n_z] ≈ 300 .+ 50shape * exp(-rate * time) atol = 1.0e-4
end

@testset "conductivity that changes with temperature" begin
    # Steel 316 between 300 and 900 K: the heat flow follows from the mean conductivity. Started steady.
    exact = 2π * (11.34905 + 0.013 * 600) * (900 - 300) / log(0.03 / 0.01)
    @named m = WallBetween(; T_inner = 900.0, T_outer = 300.0, node_at_inner = false, material = SS316(), r_inner = 0.01, thickness = 0.02, length = 1.0, n_r = 40, start = SteadyStart(T = 500.0))
    sys, sol = simulate(m, 10.0)
    @test sol[sys.wall.inner.Q_flow[1]][1] ≈ exact rtol = 0.005
    @test final(sol, sys.wall.T[20, 1]) ≈ sol[sys.wall.T[20, 1]][1] atol = 1.0e-4
end
