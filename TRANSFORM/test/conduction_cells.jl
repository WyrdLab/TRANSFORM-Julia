# `Conduction` against exact solutions of the heat equation (Carslaw & Jaeger, "Conduction of Heat in Solids"), written out here, and Dymola's results of TRANSFORMTest.HeatAndMassTransfer
include("setup.jl")

steel = ConstantSolid(lambda = 20.0, rho = 8000.0, cp = 500.0)
# The cells with something at each of their ports: `faces = (b1 = FixedTemperature => (; T = 300.0), ...)`
function cells_between(tspan; faces = (;), geometry, n, options...)
    @named cells = Conduction(; geometry, n, ports = Tuple(unique(Symbol(last(split(string(port), '_'))) for port in keys(faces))), options...)
    parts, eqs = [cells], Equation[]
    for (port, (Source, settings)) in pairs(faces)
        at_port = getproperty(cells, contains(string(port), '_') ? port : Symbol(:port_, port))
        level = getproperty(at_port, Source in (FixedTemperature, FixedHeatFlow) ? :T : :C)
        push!(parts, Source(; name = Symbol(:at_, port), n = length(level), settings...))
        push!(eqs, connect(at_port, parts[end].port))
    end
    @named m = System(eqs, t, [], []; systems = parts)
    sys = mtkcompile(m)
    sol = solve(ODEProblem(sys, [], (0.0, tspan)), FBDF(); initializealg = newton_start(), reltol = 1.0e-9, abstol = 1.0e-9)
    @test sol.retcode == ReturnCode.Success
    return sys.cells, sol
end
held(T) = FixedTemperature => (; T)
last_of(sol, x) = sol[x][end]
mean_of(sol, sys, V) = sum(V .* last_of(sol, sys.T)) / sum(V)

@testset "steady walls are exact for any number of cells" begin
    start = FixedStart(T = 300.0)
    for n in (1, 2, [0, 1, 1.5, 4]), (geometry, part) in ((Box(x = 0.1), 3), (Cylinder(r_outer = 0.1, length = 0.5), 8), (Sphere(r_outer = 0.1), 15))
        sys, sol = cells_between(1.0e6; faces = (b1 = held(300.0),), geometry, n, material = steel, start, q = 1.0e5)
        @test mean_of(sol, sys, solid_volume(geometry, n)) ≈ 300 + 1.0e5 * 0.1^2 / (part * 20) rtol = 1.0e-9
        @test last_of(sol, sys.port_b1.Q_flow[1]) ≈ -1.0e5 * sum(solid_volume(geometry)) rtol = 1.0e-7
    end
    # Seven thick shells with a source, between 400 and 300 K: TRANSFORMTest...ParabolicFlux_Heated
    sys, sol = cells_between(1.0e7; faces = (a1 = held(400.0), b1 = held(300.0)), geometry = Cylinder(r_inner = 1, r_outer = 4.75, length = 1), n = 3, material = steel, start, q = 500, n_parallel = 7)
    @test last_of(sol, sys.port_a1.Q_flow[1]) ≈ 7 * 2π * (250 - (-2000 + 500 * (4.75^2 - 1) / 4) / log(4.75)) rtol = 1.0e-5
    sys, sol = cells_between(1.0e7; faces = (a1 = held(400.0), b1 = held(300.0)), geometry = Sphere(r_inner = 1, r_outer = 3), n = 2, material = steel, start)
    @test last_of(sol, sys.port_a1.Q_flow[1]) ≈ 4π * 20 * 100 / (1 - 1 / 3) rtol = 1.0e-5
end

@testset "bodies that cool down" begin
    a, L, time = 20.0 / (8000 * 500), 0.1, 400.0
    Fo = a * time / L^2
    zeros_J0 = (2.404825557695773, 5.520078110286311, 8.653727912911013)
    exact = (
        (Box(x = L), sum(8 / ((2k + 1) * π)^2 * exp(-((2k + 1) * π / 2)^2 * Fo) for k in 0:20)),
        (Cylinder(r_outer = L, length = 1), sum(4 / x^2 * exp(-x^2 * Fo) for x in zeros_J0)),
        (Sphere(r_outer = L), sum(6 / (k * π)^2 * exp(-(k * π)^2 * Fo) for k in 1:20)),
    )
    for (geometry, part) in exact
        errors = map((12, 48)) do n # falls with the square of the cell size; in round bodies it changes its sign on the way
            sys, sol = cells_between(time; faces = (b1 = held(300.0),), geometry, n, material = steel, start = FixedStart(T = 400.0))
            (mean_of(sol, sys, solid_volume(geometry, n)) - 300) / 100 - part
        end
        @test abs(errors[1]) < 4.0e-4
        @test abs(errors[2]) < 3.0e-5
    end
end

@testset "two and three directions" begin
    # A rod whose heat source has the shape of a sine along the axis: TRANSFORMTest...ParabolicFlux_2D3D, there 390.463226 W
    R, L, n_z = 0.05, 0.1, 5
    b = π / L
    besseli(k, x) = sum((x / 2)^(2i + k) / (factorial(i) * factorial(i + k)) for i in 0:15)
    source = [1.0e6 * (cos(b * L * (k - 1) / n_z) - cos(b * L * k / n_z)) / (b * L / n_z) for i in 1:3, j in 1:1, k in 1:n_z]
    exact = 2π * R * 2 * 1.0e6 / b^2 * besseli(1, b * R) / besseli(0, b * R) # `2 / b` is the integral of the sine
    faces = (b1 = held(300.0), a3 = held(300.0), b3 = held(300.0))
    sys, sol = cells_between(1.0e5; faces, geometry = Cylinder(r_outer = R, length = L), n = (3, 1, n_z), material = steel, start = FixedStart(T = 300.0), q = source)
    surface = -sum(last_of(sol, sys.port_b1.Q_flow))
    @test surface ≈ exact rtol = 0.02
    @test surface ≈ 390.463226 rtol = 0.02
    @test surface - sum(last_of(sol, sys.port_a3.Q_flow)) - sum(last_of(sol, sys.port_b3.Q_flow)) ≈ sum(source .* solid_volume(Cylinder(r_outer = R, length = L), (3, 1, n_z))) rtol = 1.0e-7
    # Bodies with a cosine of the temperature along their surface: T = 300 + 100 r cos(angle) inside. Around the axis of a tube and a rod, from pole to pole of a shell, and a shell between two
    # cones. The error falls with the square of the cell size; slower around an axis, where the cells have no slope, unlike this field
    part(f, x) = [(f(x[i + 1]) - f(x[i])) / (x[i + 1] - x[i]) for i in 1:(length(x) - 1)]
    around(n) = part(sin, range(0, 2π, n + 1))
    polar(n, e = range(0, π, n + 1)) = [(sin(b)^2 - sin(a)^2) / 2 / (cos(a) - cos(b)) for (a, b) in zip(e[1:n], e[2:end])]
    sine(n, e = range(π / 4, 3π / 4, n + 1)) = [((b - a) / 2 - (sin(2b) - sin(2a)) / 4) / (cos(a) - cos(b)) for (a, b) in zip(e[1:n], e[2:end])]
    mean_r(n, e = range(0.5, 1, n + 1)) = [2 * (b^3 - a^3) / 3 / (b^2 - a^2) for (a, b) in zip(e[1:n], e[2:end])] # on the cones
    for (geometry, n, T, cones, heat, order) in (
            (Cylinder(r_inner = 0.5, r_outer = 1, length = 1), k -> (2k, 6k), k -> around(6k), nothing, 2000 * π, 1.7),
            (Cylinder(r_outer = 1, length = 1), k -> (2k, 6k), k -> around(6k), nothing, 2000 * π, 1.2),
            (Sphere(r_inner = 0.5, r_outer = 1), k -> (2k, 1, 6k), k -> polar(6k), nothing, 2000 * 4π / 3, 1.7),
            (Sphere(r_inner = 0.5, r_outer = 1, polar = (π / 4, 3π / 4)), k -> (2k, 6k, 2k), k -> vec(around(6k) * sine(2k)'), k -> sqrt(0.5) .* vec(mean_r(2k) * around(6k)'), 2000 * π * 5 / 3 * sqrt(0.5), 1.7),
        )
        errors = map((1, 2)) do k
            faces = (; b1 = held(300 .+ 100 .* T(k)))
            geometry.r_inner > 0 && (faces = (; faces..., a1 = held(300 .+ 50 .* T(k))))
            cones === nothing || (faces = (; faces..., a3 = held(300 .+ 100 .* cones(k)), b3 = held(300 .+ 100 .* cones(k))))
            sys, sol = cells_between(1.0e8; faces, geometry, n = n(k), material = steel, start = FixedStart(T = 300.0))
            Q_flow = last_of(sol, sys.port_b1.Q_flow)
            @test abs(sum(Q_flow)) < 1.0e-4 * heat
            sum(Q_flow .* T(k)) / heat - 1
        end
        @test abs(errors[2]) < 0.03
        @test order < log2(errors[1] / errors[2]) < 2.3
    end
    @test_throws ArgumentError Conduction(; name = :rod, material = steel, geometry = Cylinder(r_outer = 1, length = 1), start = FixedStart(T = 300.0)) # no port at the axis
end

@testset "fuel in a pulse of power, and a moving strip" begin
    # TRANSFORMTest...FixedMass_UO2Pulse
    fuel = Cylinder(r_outer = 4.1e-3, length = 1)
    sys, sol = cells_between(0.1; faces = (b1 = FixedHeatFlow => (; Q_flow = 0),), geometry = fuel, n = 5, material = UO2(), start = FixedStart(T = 600.0), q = 4.0e10)
    @test last_of(sol, sys.T)[1] ≈ 1806.66956 rtol = 1.0e-3
    # Fuel that conducts less the warmer it is: between 1200 and 600 K flows the integral of its conductivity
    sys, sol = cells_between(1.0e4; faces = (a1 = held(1200.0), b1 = held(600.0)), geometry = Box(x = 0.01), n = 20, material = UO2(), start = FixedStart(T = 600.0))
    @test last_of(sol, sys.port_a1.Q_flow[1]) ≈ sum(solid_conductivity(UO2(), 600 + 600 * (k - 0.5) / 2000) for k in 1:2000) * 0.3 / 0.01 rtol = 2.0e-3
    # FixedMass_HeatBalance: steel of 1100 K that is drawn through cells and cooled on the way, in both directions. Averages over the fifth and the last tenth. The reference is TRANSFORM
    # with 80 cells in OpenModelica. With ten it has 671.30 and 442.23 K there, as its simple differences say; its stored result, 671.54 and 445.72 K, is of another version
    for (v, hot, cold, n, rtol) in ((0.002, :a1, :b1, 10, 5.0e-3), (0.002, :a1, :b1, 80, 4.0e-3), (-0.002, :b1, :a1, 10, 5.0e-3))
        @named strip = Conduction(; geometry = Box(x = 0.2, y = 0.1, z = 0.005), n, material = SS304_TRACE(), ports = (:a1, :b1, :cells), start = FixedStart(T = 600.0), velocity = (v, 0, 0))
        @named enters = FixedTemperature(T = 1100.0)
        @named leaves = FixedTemperature(T = 300.0)
        @named cooling = HeatConductance(; UA = 0.04 * 200, n)
        @named air = FixedTemperature(; T = 300.0, n)
        eqs = [connect(enters.port, getproperty(strip, Symbol(:port_, hot))), connect(leaves.port, getproperty(strip, Symbol(:port_, cold))), connect(strip.port_cells, cooling.port_a), connect(cooling.port_b, air.port)]
        @named m = System(eqs, t, [], []; systems = [strip, enters, leaves, cooling, air])
        sys, sol = simulate(m, 1000.0)
        tenths = vec(sum(reshape(last_of(sol, sys.strip.T), n ÷ 10, 10); dims = 1)) ./ (n ÷ 10)
        @test (v > 0 ? tenths : reverse(tenths))[[5, 10]] ≈ [676.369693, 436.394343] rtol = rtol
    end
end

@testset "substances" begin
    # Two substances into and out of three slabs: TRANSFORMTest.HeatAndMassTransfer.Resistances.MassPlane_Slab
    slab = (; geometry = Box(x = 0.01, y = 0.1), n = 20, material = steel, start = FixedStart(T = 400.0), diffusing = (a = 2.0e-8, b = T -> 6.0e-8 * (T / 300)), C_start = (a = 2, b = 5), n_parallel = 3)
    sys, sol = cells_between(300.0; faces = (; a_a1 = FixedConcentration => (; C = 8), b_a1 = FixedConcentration => (; C = 3)), slab...)
    series(C_start, C, D, time) = C + (C_start - C) * sum(8 / ((2k + 1) * π)^2 * exp(-((2k + 1) * π / 2)^2 * D * time / 1.0e-4) for k in 0:50)
    for (x, C_start, C, D, dymola) in ((sys.C_a, 2, 8, 2.0e-8, 3.65403605), (sys.C_b, 5, 3, 8.0e-8, 3.89832091))
        @test sum(last_of(sol, x)) / 20 ≈ series(C_start, C, D, 300.0) rtol = 5.0e-4
        @test sum(last_of(sol, x)) / 20 ≈ dymola rtol = 2.0e-3 # of plain differences
    end
    gradient = 2 * (8 - 2) / 0.01 * sum(exp(-((2k + 1) * π / 2)^2 * 2.0e-8 * 300 / 1.0e-4) for k in 0:50)
    @test last_of(sol, sys.a_a1.n_flow[1]) ≈ 3 * 0.1 * 2.0e-8 * gradient rtol = 2.0e-3 # Dymola: 8.31371017e-6
    # One that decays into the other while the material moves. Steady: D C'' - v C' - k C = 0
    D_a, v, k = 1.0e-4, 1.0e-3, 1.0e-3
    zero_at = FixedConcentration => (; C = 0)
    sys, sol = cells_between(
        1.0e5; faces = (; a_a1 = FixedConcentration => (; C = 2), a_b1 = zero_at, b_a1 = zero_at, b_b1 = zero_at), geometry = Box(x = 1, y = 0.1, z = 0.1), n = 80, material = steel,
        start = FixedStart(T = 300.0), diffusing = (a = D_a, b = D_a), source = (a = C -> -k * C.a, b = C -> k * C.a), velocity = (v, 0, 0)
    )
    r = [(v + s * sqrt(v^2 + 4 * D_a * k)) / 2D_a for s in (1, -1)]
    c = [1 1; exp(r[1]) exp(r[2])] \ [2, 0]
    sum_r = [0, v / D_a] # of a and b together nothing decays, and nothing but 0 holds at the second end
    c_sum = [1 1; 1 exp(v / D_a)] \ [2, 0]
    C_a, C_b = vec(last_of(sol, sys.C_a)), vec(last_of(sol, sys.C_b))
    middle = (0.5:80) ./ 80
    @test C_a[20] ≈ sum(c .* exp.(r .* middle[20])) rtol = 0.01
    into, out = [last_of(sol, x.n_flow[1]) for x in (sys.a_a1, sys.b_a1)], [-last_of(sol, x.n_flow[1]) for x in (sys.a_b1, sys.b_b1)]
    @test sum(into) ≈ sum(out) rtol = 1.0e-6
    @test sum(into) ≈ 2v * 0.01 / (1 - exp(-v / D_a)) rtol = 0.01
    @test C_a[20] + C_b[20] ≈ sum(c_sum .* exp.(sum_r .* middle[20])) rtol = 0.01
end

@testset "what moves, what starts, what is thin" begin
    unit = ConstantSolid(rho = 1, cp = 1, lambda = 1)
    start = FixedStart(T = 300.0)
    ends(T_a, T_b, C_a, C_b) = (; a1 = held(T_a), b1 = held(T_b), s_a1 = FixedConcentration => (; C = C_a), s_b1 = FixedConcentration => (; C = C_b))
    # The flows at the ports balance although the material moves, either way. One cell by hand, half a cell of resistance on each side: what enters is 2 (400 - T) + 400 v
    for (v, T, C) in ((1, 350 + 50 / 13, 4 / 7), (-1, 350 - 50 / 13, 3 / 7))
        sys, sol = cells_between(100.0; faces = ends(400.0, 300.0, 1, 0), geometry = Box(x = 1), n = 1, material = unit, start, velocity = (v, 0, 0), diffusing = (s = 0.5,))
        @test last_of(sol, sys.port_a1.Q_flow[1]) ≈ -last_of(sol, sys.port_b1.Q_flow[1]) rtol = 1.0e-7
        @test last_of(sol, sys.s_a1.n_flow[1]) ≈ -last_of(sol, sys.s_b1.n_flow[1]) rtol = 1.0e-7
        @test last_of(sol, sys.T[1, 1, 1]) ≈ T rtol = 1.0e-6
        @test last_of(sol, sys.C_s[1, 1, 1]) ≈ C rtol = 1.0e-6
    end
    # Heat capacity that rises with the temperature: what 1 kg/s brings is the integral, 56 700 W, and conduction 2700 W
    sys, sol = cells_between(1.0e-9; faces = (; a1 = held(1200.0)), geometry = Box(x = 1), n = 1, material = Solid(1, T -> (T / 100)^2, 1), start, velocity = (1, 0, 0))
    @test (sol(1.0e-9; idxs = sys.T[1, 1, 1]) - 300) / 1.0e-9 * 9 ≈ 56700 + 3 * 900 rtol = 1.0e-4
    @test solid_enthalpy(UO2(), 1500.0) ≈ sum(solid_heat_capacity(UO2(), 298.15 + 1201.85 * (k - 0.5) / 20000) for k in 1:20000) * 1201.85 / 20000 rtol = 1.0e-6
    # A sudden heat does not cool the next cell, and nothing falls below 0: three cells, the exact solution is 1.3e-4 in the second
    sys, sol = cells_between(0.05; faces = (; a1 = held(400.0), s_a1 = FixedConcentration => (; C = 1)), geometry = Box(x = 3), n = 3, material = unit, start, diffusing = (s = 1,))
    @test all(x -> all(>=(-1.0e-9), x), sol[sys.C_s]) && all(x -> all(>=(300 - 1.0e-6), x), sol[sys.T])
    # Also in a ball with a thick shell outside, where the cells differ most: with the flow at the port in the slope of the next face a cell got 31 K colder
    sys, sol = cells_between(0.05; faces = (; b1 = held(400.0)), geometry = Sphere(r_outer = 3), n = [0, 0.5, 1, 4], material = unit, start)
    @test all(x -> all(>=(300 - 0.01), x), sol[sys.T])
    # A peak of the heat capacity, 1 K wide: more heat never means a lower temperature, and seven cells each 100 times as thick as the one before still conduct
    peak = Solid(1, T -> 500 + 1.0e5 * exp(-(T - 1350)^2), 1)
    @test issorted([solid_enthalpy(peak, T) for T in 290:0.5:1500])
    @test solid_enthalpy(peak, 1500.0) ≈ 500 * 1201.85 + 1.0e5 * sqrt(π) rtol = 1.0e-4
    @test sum(TRANSFORM.HeatAndMassTransfer.line_matrix(one, cumsum([0; 100.0 .^ (0:6)]); open_a = true, open_b = true); dims = 1)[7] != 0
    # A steady start finds the temperatures and keeps the concentrations given. Nothing diffuses: all stays
    sys, sol = cells_between(10.0; faces = (; a1 = held(400.0), b1 = held(300.0)), geometry = Box(x = 1), n = 3, material = unit, start = SteadyStart(T = 300.0), diffusing = (s = 0,), C_start = [0.1, 0.2, 0.3])
    @test vec(sol[sys.C_s][1]) ≈ [0.1, 0.2, 0.3]
    @test vec(sol[sys.C_s][end]) ≈ [0.1, 0.2, 0.3]
    @test vec(sol[sys.T][1]) ≈ 400 .- 100 .* [1, 3, 5] ./ 6 rtol = 1.0e-7
    # A thin slice at a pole, and a hole of half a micrometre
    @test solid_volume(Sphere(r_outer = 1.0), (1, 1, [0, 1.0e-9, π]))[1] ≈ 2π / 3 * 0.5e-18 rtol = 1.0e-9
    ball = Sphere(r_inner = 0.5e-6, r_outer = 2.0e-6)
    sys, sol = cells_between(1.0; faces = (; a1 = held(400.0), b1 = held(300.0)), geometry = ball, n = 2, material = unit, start)
    @test last_of(sol, sys.port_a1.Q_flow[1]) ≈ 100 * 4π / (1 / 0.5e-6 - 1 / 2.0e-6) rtol = 1.0e-5
    # Around a part of a shell between two cones: the integral of 1 / sin(angle)
    sys, sol = cells_between(1.0e3; faces = (; a2 = held(400.0), b2 = held(300.0)), geometry = Sphere(r_inner = 1, r_outer = 2, angle = π / 2, polar = (π / 4, 3π / 4)), n = (1, 2, 1), material = unit, start)
    @test last_of(sol, sys.port_a2.Q_flow[1]) ≈ 100 / (π / 2) * 2 * log(tan(3π / 8)) rtol = 1.0e-6
end

@testset "a foil that only its edge warms" begin # the search for the steady start must not stop at the 300 K it begins with
    @named foil = Conduction(; material = ConstantSolid(rho = 8000.0, cp = 500.0, lambda = 20.0), geometry = Box(x = 1.0, y = 1.0, z = 1.0e-6), ports = (:a1,), start = SteadyStart(T = 300.0))
    @named edge = FixedTemperature(; T = 400.0, n = 1)
    sys, sol = simulate(System([connect(edge.port, foil.port_a1)], t, [], []; systems = [foil, edge], name = :m), 1.0; tol = 1.0e-6)
    @test sol[sys.foil.T[1, 1, 1]][1] ≈ 400 rtol = 1.0e-3
end
