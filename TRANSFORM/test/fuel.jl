# The fuel rod, its materials, and the channels between rods
include("setup.jl")
using TRANSFORM.Fluid: pipe_geometry
@variables x(t)

solid(lambda, rho = 7990.0, cp = 500.0) = ConstantSolid(; rho, cp, lambda)
function cooled(rod, T, n)
    @named surface = FixedTemperature(; T, n)
    return System([connect(rod.outer, surface.port)], t, [], []; name = :m, systems = [rod, surface])
end

@testset "fuel and cladding, against the solution by hand and Dymola" begin # FuelRod_OwnMaterials
    layers = [Layer(solid(8.0, 9000.0, 350.0), 0.004, 20), Layer(solid(16.0, 7000.0, 500.0), 0.001, 4)]
    @named rod = FuelRod(; layers, length = 1.2, n = 4, n_parallel = 2, heat = 3000.0, start = FixedStart(T = 600.0))
    sys, sol = simulate(cooled(rod, 600.0, 4), 240.0; tol = 1.0e-7)
    @test -sol([5.0, 20.0, 240.0]; idxs = sum(sys.rod.outer.Q_flow[k] for k in 1:4)).u ≈ [11705.541, 11999.9629, 12000.0] rtol = 2.0e-3
    per_length = 12000 / 2 / 1.2
    clad = per_length / (2π * 16) * log(5 / 4)
    T(i) = final(sol, sys.rod.T[i, 2]) - 600
    rise(r) = clad + per_length / (4π * 8) * (1 - (r / 0.004)^2)
    @test [T(i) for i in (1, 10, 20)] ≈ [rise(0.0002 * sqrt((i^2 + (i - 1)^2) / 2)) for i in (1, 10, 20)] rtol = 1.0e-5
    @test final(sol, sys.rod.T_fuel) - 600 ≈ clad + per_length / (8π * 8) rtol = 1.0e-5
end

@testset "a rod with $nodes nodes in the fuel: exact" for nodes in (1, 3)
    layers = [Layer(solid(8.0), 0.004, nodes), Layer(solid(0.3), 0.0001), Layer(solid(16.0), 0.0005)]
    @named rod = FuelRod(; layers, length = 1.0, heat = 1000.0, start = SteadyStart(T = 600.0))
    sys, sol = simulate(cooled(rod, 600.0, 1), 10.0)
    outside = 1000 / 2π * (log(4.1 / 4) / 0.3 + log(4.6 / 4.1) / 16)
    @test sol[sys.rod.T_fuel][1] - 600 ≈ outside + 1000 / (8π * 8)
    @test final(sol, sys.rod.T[1, 1]) - 600 ≈ outside + 1000 / (4π * 8) * (1 - 1 / 2nodes^2)
end

@testset "a hole, a gap, and heat along the axis, against the solution by hand and Dymola" begin # FuelPellet_HollowAndUnequal
    @named rod = FuelRod(; layers = [Layer(solid(10.0), 0.003, 20)], r_inner = 0.002, length = 1.0, n = 4, n_parallel = 3, heat = fill(1500.0, 4), start = FixedStart(T = 600.0))
    sys, sol = simulate(cooled(rod, 600.0, 4), 600.0; tol = 1.0e-7)
    density = 6000 / 3 / (π * (0.005^2 - 0.002^2))
    rise(r) = density / 4 / 10 * (0.005^2 - r^2) + density * 0.002^2 / 2 / 10 * log(r / 0.005)
    @test rise(0.002) ≈ 10.3624125 rtol = 3.0e-4 # Dymola, with its own error of few nodes
    @test final(sol, sys.rod.T[1, 2]) - 600 ≈ rise(sqrt((0.002^2 + 0.00215^2) / 2)) rtol = 1.0e-5
    layers = [Layer(solid(10.0), 0.0035, 15), Layer(solid(0.33, 1200.0), 0.0001), Layer(solid(20.0), 0.0006, 2)]
    @named rod = FuelRod(; layers, r_inner = 0.001, length = 1.0, n = 2, n_parallel = 3, heat = 2500.0, start = FixedStart(T = 600.0))
    sys, sol = simulate(cooled(rod, 600.0, 2), 600.0; tol = 1.0e-7)
    @test final(sol, sys.rod.T[1, 1]) - 600 ≈ 30.4860229 rtol = 2.0e-3
    # All heat made in the lower of two pieces and taken from the upper one goes up the rod
    @named rod = FuelRod(; layers = [Layer(solid(100.0), 0.005, 2)], length = 0.1, n = 2, heat = [50.0, 0.0], start = FixedStart(T = 600.0))
    @named taken = FixedHeatFlow(; Q_flow = [0.0, -50.0], n = 2)
    sys, sol = simulate(System([connect(rod.outer, taken.port)], t, [], []; name = :m, systems = [rod, taken]), 1000.0)
    lower, upper = [final(sol, (sys.rod.T[1, k] + sys.rod.T[2, k] * 3) / 4) for k in 1:2] # by the area of the rings
    @test lower - upper ≈ 50 * 0.05 / (100 * π * 0.005^2) rtol = 1.0e-6
end

@testset "materials: values from the sources" begin
    # Popov et al., ORNL/TM-2000/351, tables for 95 % dense fuel; IAEA-THPH for the others
    @test solid_conductivity(UO2(), 1000.0) ≈ 115.8 / (7.5408 + 17.692 + 3.6142) * 0.95 / 1.1 rtol = 1.0e-3
    @test solid_heat_capacity(UO2(), 298.0) ≈ 235 rtol = 0.01
    @test solid_density(UO2()) ≈ 0.95 * 10963 rtol = 1.0e-3
    @test solid_conductivity(ZrNb(), 600.0) ≈ 20.9
    @test solid_conductivity(HeliumGap(), 673.15) ≈ 0.274 rtol = 0.02
end

@testset "channels, as in Dymola" begin # Assembly_DuctShapes, SquareLattice_Channels, TriangularLattice_Channels
    size_of(geometry, diameter, rods) = (
        g = pipe_geometry(geometry, 2; name = :g);
        sys = mtkcompile(System([D(x) ~ 0], t, [x], [], ; name = :m, systems = [g], initial_conditions = [x => 0.0], bindings = [g.tube_diameter => diameter, g.tube_length => geometry.length, g.n_tubes => rods]));
        prob = ODEProblem(sys, [], (0.0, 1.0)); [prob.ps[y] for y in (sys.g.area, sys.g.diameter, sys.g.perimeter)]
    )
    for (shape, area, wetted) in ((:square, 0.00229893811, 0.30053097), (:hexagonal, 0.00196400168, 0.27373606), (:round, 0.00176243344, 0.257610589))
        @test size_of(RodDuct(; width = 0.05, length = 1.0, shape, n_unheated = 1), 0.008, 3) ≈ [area, 4 * area / wetted, 3π * 0.008] rtol = 1.0e-7
    end
    bare, wired = [size_of(RodDuct(; width = 0.05, length = 1.0, wire), 0.008, 19) for wire in (0.0, 0.001)]
    @test wired[1:2] ≈ [bare[1] - 19π / 4 * 0.001^2, 4 * (bare[1] - 19π / 4 * 0.001^2) / (4 * bare[1] / bare[2] + 19π * 0.001)]
    @test wired[3] ≈ bare[3] # no heat from the wire
    @test size_of(RodLattice(pitch = 0.012, length = 2.0), 0.01, 1) ≈ [0.012^2 - π / 4 * 0.01^2, 4 * (0.012^2 - π / 4 * 0.01^2) / (π * 0.01), π * 0.01]
    @test size_of(RodLattice(pitch = 0.012, length = 2.0, pattern = :triangular), 0.01, 1)[1] ≈ sqrt(3) / 2 * 0.012^2 - π / 4 * 0.01^2
end
