# Resistances, fins and what joins them, against hand calculations and the results of TRANSFORMTest.HeatAndMassTransfer, which were checked outside Modelica
include("setup.jl")

@testset "fins" begin
    # FinEfficiency_BesselFins, FinEfficiency_PinFin: the textbook formulas
    @test fin_efficiency(PinFin(L = 0.05, D = 0.005, profile = :triangular), 50, 200) ≈ 0.9259 atol = 5.0e-5
    @test fin_efficiency(PinFin(L = 0.05, D = 0.005), 50, 200) ≈ 0.8611 atol = 5.0e-5
    @test fin_efficiency(StraightFin(L = 0.03, th = 0.004, profile = :triangular), 50, 200) ≈ 0.9477 atol = 5.0e-5
    @test fin_efficiency(AnnularFin(r_inner = 0.01, r_outer = 0.03, th = 0.001), 50, 200) ≈ 0.8921 atol = 5.0e-5
    # Against the fin divided into cells: dT/dx at the wall. A(x) is the cross-section and P the perimeter
    function divided(A, P, L, alpha, lambda; n = 4000)
        # T = 1 at the wall, shooting from the tip
        h = L / n
        T, q = 1.0, 0.0
        for i in n:-1:1
            x = (i - 0.5) * h
            T_half = T + q * h / 2 / (lambda * A(x + h / 4))
            q += alpha * P(x) * T_half * h
            T = T_half + q * h / 2 / (lambda * A(x - h / 4))
        end
        return q / (alpha * sum(P((i - 0.5) * h) * h for i in 1:n) * T)
    end
    thin = (L = 0.05, th = 1.0e-4)
    @test fin_efficiency(StraightFin(; thin..., profile = :triangular), 50, 200) ≈ divided(x -> 1.0e-4 * (1 - x / 0.05), x -> 2, 0.05, 50, 200) rtol = 2.0e-3
    @test fin_efficiency(StraightFin(; thin..., profile = :parabolic), 50, 200) ≈ divided(x -> 1.0e-4 * (1 - x / 0.05)^2, x -> 2, 0.05, 50, 200) rtol = 2.0e-3
    @test fin_efficiency(PinFin(L = 0.05, D = 1.0e-3, profile = :triangular), 50, 200) ≈ divided(x -> π / 4 * (1.0e-3 * (1 - x / 0.05))^2, x -> π * 1.0e-3 * (1 - x / 0.05), 0.05, 50, 200) rtol = 2.0e-3
    @test fin_efficiency(AnnularFin(r_inner = 0.02, r_outer = 0.05 - 5.0e-5, th = 1.0e-4), 50, 200) ≈ divided(x -> 2π * (0.02 + x) * 1.0e-4, x -> 4π * (0.02 + x), 0.03, 50, 200) rtol = 2.0e-3
    tip = UniformFin(L = 0.05, perimeter = 0.1, cross_area = 4.0e-4, tip = true)
    m = sqrt(50 * 0.1 / (20 * 4.0e-4))
    @test fin_efficiency(tip, 50, 20) * 50 * fin_area(tip) ≈ sqrt(50 * 0.1 * 20 * 4.0e-4) * (sinh(0.05m) + 50 / (20m) * cosh(0.05m)) / (cosh(0.05m) + 50 / (20m) * sinh(0.05m)) # Incropera, table 3.4
    for fin in (StraightFin(L = 0.05, th = 0.01), StraightFin(L = 0.05, th = 0.01, profile = :triangular), PinFin(L = 0.05, D = 0.01, profile = :triangular), AnnularFin(r_inner = 0.02, r_outer = 0.04, th = 0.001))
        @test fin_efficiency(fin, 0, 100) ≈ 1
        small, large = fin_efficiency.((fin,), (0.999999e-6, 1.000001e-6) .* (100 * 0.01 / (2 * 0.05^2)), 100) # where the series ends
        @test 1 > small ≥ large > 0.99999 && small - large < 1.0e-9
        @test 0 < fin_efficiency(fin, 1.0e9, 1) < 0.01
    end
    @test fin_area(StraightFin(L = 0.05, th = 0.02, profile = :parabolic)) ≈ 2 * sum(hypot(1, 0.02 / 0.05 * (1 - x)) for x in 0.0005:0.001:1) * 0.05 * 0.001 rtol = 1.0e-5
    @test fin_area(StraightFin(L = 0.03, th = 0.004, width = 2)) ≈ 0.12
end

@testset "heat" begin
    @test conductance(Box(x = 0.1, y = 2, z = 3), 5) ≈ 300
    @test conductance(Cylinder(r_inner = 0.02, r_outer = 0.05, length = 0.3, angle = π), 15) ≈ π * 15 * 0.3 / log(2.5)
    @test conductance(Cylinder(r_outer = 0.05, length = 0.3), 15) ≈ 4π * 15 * 0.3
    @test conductance(Sphere(r_inner = 1, r_outer = 2), 15) ≈ 4π * 15 * 2
    @test conductance(Sphere(r_outer = 2), 15) ≈ 8π * 15 * 2
    # Collector_Matrix: six temperatures behind resistances, joined
    @named sources = FixedTemperature(T = [300.0, 310, 320, 330, 340, 350], n = 6)
    @named paths = HeatConductance(UA = 1 ./ [1, 2, 4, 5, 8, 10], n = 6)
    @named joined = Collector(n = 6)
    @named load = FixedHeatFlow(Q_flow = 20t)
    @named m = System([connect(sources.port, paths.port_a), connect(paths.port_b, joined.port_a), connect(joined.port_b, load.port)], t; systems = [sources, paths, joined, load])
    sys, sol = simulate(m, 1.0)
    @test [sol[sys.load.port.T[1]][end], sol[sys.sources.port.Q_flow[6]][end]] ≈ [321.149414, -2.88505745] rtol = 1.0e-6
    # Radiation
    @named hot = FixedTemperature(T = 900.0, n = 2)
    @named cold = FixedTemperature(T = 300.0, n = 2)
    @named gap = Radiation(epsilon = 0.4, A = 3, n = 2)
    @named m = System([connect(hot.port, gap.port_a), connect(gap.port_b, cold.port)], t; systems = [hot, cold, gap])
    sys, sol = simulate(m, 1.0)
    @test sol[sys.gap.port_b.Q_flow[2]][end] ≈ -5.670374e-8 * 0.4 * 1.5 * (900^4 - 300^4) rtol = 1.0e-6
end

@testset "zones along a wall" begin
    # VariableArea_Balance: zones and wall each behind a resistance
    function heats(zones, areas, T_zones, T_wall)
        n, k = length(zones), length(areas)
        @named hot = FixedTemperature(T = T_zones, n = n)
        @named zone = HeatConductance(UA = 200 .* zones, n = n)
        @named shared = SharedArea(; zones, areas)
        @named wall = HeatConductance(UA = 1000 .* areas, n = k)
        @named cold = FixedTemperature(T = T_wall, n = k)
        @named m = System([connect(hot.port, zone.port_a), connect(zone.port_b, shared.port_a), connect(shared.port_b, wall.port_a), connect(wall.port_b, cold.port)], t; systems = [hot, zone, shared, wall, cold])
        sys, sol = simulate(m, 1.0)
        into_wall, from_zones = sol([0, 0.5, 1]; idxs = sys.wall.port_a.Q_flow).u, sol([0, 0.5, 1]; idxs = sys.hot.port.Q_flow).u
        return [into_wall[i][j] for i in 1:3, j in 1:k], sum.(from_zones)
    end
    both(x) = hcat(x...)
    @test both(heats([0.3 + 0.4t, 0.7 - 0.4t], fill(0.25, 4), [500.0, 400], [300.0, 310, 320, 330])) ≈
        [8377.73242 4279.37158 3254.78149 3254.78149 -19166.666; 8125.0 8125.0 3125.0 3125.0 -22500.0; 7995.21875 7995.21875 6970.62842 2872.26782 -25833.334] rtol = 1.0e-6
    @test both(heats([0.1 + 0.05t, 0.2, 0.3 - 0.05t, 0.4], [0.5, 0.5], [500.0, 450, 400, 350], [300.0, 320])) ≈
        [11627.9072 3372.09302 -15000.0; 12055.6436 3361.02319 -15416.667; 12482.6387 3350.69434 -15833.333] rtol = 1.0e-6
    empty = both(heats([0.5 - 0.5t, 0.5 + 0.5t], [0.5, 0.5], [500.0, 400], [300.0, 320])) # the first zone vanishes
    @test empty[3, :] ≈ [7500, 7500, -15000] rtol = 1.0e-6 # the other covers both: 90 K / (1 / 200 + 1 / 1000)
end

@testset "solubility at the surface of a metal" begin
    # SolubilityInterface_Speed: gas passes through a layer, with a limited speed at both surfaces. And without this limit: the same pressure on both sides of each surface
    K_gas, A, p_out = 1 / (8.314462618 * 700), 0.2, 3.0
    function flow(K_a, K_b, exponent, D_layer, ks; p_in)
        @named before = FixedConcentration(C = p_in * K_a)
        @named entry = SolubilityInterface(; K_a, K_b, exponent, kA = ks === nothing ? nothing : ks[1] * A)
        @named layer = MassConductance(KA = conductance(Box(x = 5.0e-4, y = A), D_layer))
        @named leaving = SolubilityInterface(; K_a, K_b, exponent, kA = ks === nothing ? nothing : ks[2] * A)
        @named behind = FixedConcentration(C = p_out * K_a)
        @named m = System([connect(before.port, entry.port_a), connect(entry.port_b, layer.port_a), connect(layer.port_b, leaving.port_b), connect(leaving.port_a, behind.port)], t; systems = [before, entry, layer, leaving, behind])
        sys = mtkcompile(m)
        sol = solve(ODEProblem(sys, [], (0.0, 6.0); guesses = [sys.entry.port_b.C[1] => K_b * sqrt(1.0e3), sys.layer.port_b.C[1] => K_b * 2]), FBDF(); reltol = 1.0e-9, abstol = 1.0e-12)
        return [sol(x; idxs = sys.entry.port_a.n_flow[1]) for x in (0, 3, 6)]
    end
    @test log10.(flow(K_gas, 0.06, 2, 3.0e-9, (4.0e-9, 1.0e-9); p_in = exp10(1 + t))) ≈ [-8.95639706, -5.93429899, -3.79365945] rtol = 1.0e-5
    @test log10.(flow(0.002, 0.004, 1, 7.0e-9, (2.0e-8, 5.0e-9); p_in = exp10(1 + t))) ≈ [-8.28177547, -5.12700367, -2.12687325] rtol = 1.0e-5
    @test flow(K_gas, 0.06, 2, 3.0e-9, nothing; p_in = exp10(1 + t)) ≈ [3.0e-9 * A / 5.0e-4 * 0.06 * (sqrt(p) - sqrt(3)) for p in (1.0e1, 1.0e4, 1.0e7)] rtol = 1.0e-6
    # A thin layer that fills from the gas, and one that empties into a vacuum
    for (p, C_start, values) in ((400, 0, [1.19406569, 1.19998527]), (0, 1.5, [0.315789491, 0.176470593]))
        @named gas = FixedConcentration(C = p * K_gas)
        @named surface = SolubilityInterface(; K_a = K_gas, K_b = 0.06, exponent = 2, kA = 3.0e-7 * A)
        @named layer = Conduction(; geometry = Box(x = 1.0e-4, y = A), material = ConstantSolid(rho = 8000.0, cp = 500.0, lambda = 1.0), ports = (:cells,), start = FixedStart(T = 700.0), diffusing = (gas = 1.0,), C_start)
        @named m = System([connect(gas.port, surface.port_a), connect(surface.port_b, layer.gas_cells)], t; systems = [gas, surface, layer])
        sys = mtkcompile(m)
        sol = solve(ODEProblem(sys, [], (0.0, 6.0)), FBDF(); reltol = 1.0e-9, abstol = 1.0e-9)
        @test [sol(x; idxs = sys.layer.C_gas[1, 1, 1]) for x in (3, 6)] ≈ values rtol = 1.0e-5
    end
end

@testset "nothing in between, and empty zones" begin
    # Resistances_NoResistance: a layer without thickness, also where rounding makes it negative
    @test conductance(Cylinder(r_inner = 0.1 + 0.2, r_outer = 0.3, length = 0.3), 2.0) == conductance(Sphere(r_inner = 0.1 + 0.2, r_outer = 0.3), 2.0) == conductance(Box(x = 0), 2.0) == Inf
    for first in (MassConductance(KA = Inf, name = :first), MassConductance(R = 0, name = :first))
        @named a = FixedConcentration(C = 5)
        @named b = FixedConcentration(C = 1)
        @named second = MassConductance(KA = 2 / 3)
        sys, sol = simulate(System([connect(a.port, first.port_a), connect(first.port_b, second.port_a), connect(second.port_b, b.port)], t, [], []; systems = [a, b, first, second], name = :m), 1.0)
        @test sol(1.0; idxs = [sys.first.port_b.C[1], sys.second.port_a.n_flow[1]]) ≈ [5, 8 / 3]
    end
    # A contact that becomes perfect at 1 s
    @named a = FixedTemperature(T = 400.0)
    @named b = FixedTemperature(T = 300.0)
    @named contact = HeatConductance(R = max(0, 1 - t))
    @named wall = HeatConductance(UA = 1.0)
    sys, sol = simulate(System([connect(a.port, contact.port_a), connect(contact.port_b, wall.port_a), connect(wall.port_b, b.port)], t, [], []; systems = [a, b, contact, wall], name = :m), 2.0)
    @test sol([0.5, 1.0, 2.0]; idxs = sys.wall.port_a.Q_flow[1]).u ≈ [100 / 1.5, 100, 100] rtol = 1.0e-6
    # `R` is that of both elements together, or one value for each
    for (R, heat) in ((0.5, [100.0, 100.0]), ([1.0, 0.25], [100.0, 400.0]))
        @named a = FixedTemperature(T = 400.0, n = 2)
        @named b = FixedTemperature(T = 300.0, n = 2)
        @named wall = HeatConductance(; R, n = 2)
        sys, sol = simulate(System([connect(a.port, wall.port_a), connect(wall.port_b, b.port)], t, [], []; systems = [a, b, wall], name = :m), 1.0)
        @test sol(1.0; idxs = [sys.wall.port_a.Q_flow[i] for i in 1:2]) ≈ heat
    end
    # Without any resistance, or none that lets heat pass, for one element of two
    for (given, heat) in ((; UA = [Inf, 1.0]) => [100.0, 50.0], (; UA = [Inf, Inf]) => [100.0, 100.0], (; R = [Inf, 1.0]) => [0.0, 50.0], (; R = Inf) => [0.0, 0.0])
        @named a = FixedTemperature(T = 400.0, n = 2)
        @named b = FixedTemperature(T = 300.0, n = 2)
        @named first = HeatConductance(; given..., n = 2)
        @named second = HeatConductance(; UA = [1.0, 1.0], n = 2)
        sys, sol = simulate(System([connect(a.port, first.port_a), connect(first.port_b, second.port_a), connect(second.port_b, b.port)], t, [], []; systems = [a, b, first, second], name = :m), 1.0)
        @test sol(1.0; idxs = [sys.first.port_a.Q_flow[i] for i in 1:2]) ≈ heat
    end
    # Hydrogen from a gas film into a metal, from nothing up: 1 - p = sqrt(p) at the end
    @named gas = FixedConcentration(C = t)
    @named film = MassConductance(KA = 1)
    @named surface = SolubilityInterface(exponent = 2, kA = 1.0e6)
    @named metal = MassConductance(KA = 1)
    @named vacuum = FixedConcentration(C = 0)
    eqs = [connect(gas.port, film.port_a), connect(film.port_b, surface.port_a), connect(surface.port_b, metal.port_a), connect(metal.port_b, vacuum.port)]
    sys, sol = simulate(System(eqs, t, [], []; systems = [gas, film, surface, metal, vacuum], name = :m), 1.0)
    @test sol(1.0; idxs = sys.film.port_a.n_flow[1]) ≈ (sqrt(5) - 1) / 2 rtol = 1.0e-5
    # A fin in air whose coefficient changes: tanh(mL) / (mL)
    for fin in (StraightFin(L = 0.02, th = 0.001), PinFin(L = 0.02, D = 0.002), UniformFin(L = 0.02, perimeter = 2.0, cross_area = 0.001))
        @variables y(t)
        sys, sol = simulate(System([y ~ fin_efficiency(fin, 50 + t, 200.0)], t; name = :m), 10.0)
        @test sol(10.0; idxs = y) ≈ tanh(sqrt(60 * 2000 / 200) * 0.02) / (sqrt(60 * 2000 / 200) * 0.02) rtol = 1.0e-9
    end
    @variables y(t)
    sys, sol = simulate(System([y ~ fin_efficiency(AnnularFin(r_inner = 0.01, r_outer = 0.02, th = 0.001), 50 + t, 200.0)], t; name = :m), 10.0)
    @test sol(10.0; idxs = y) ≈ fin_efficiency(AnnularFin(r_inner = 0.01, r_outer = 0.02, th = 0.001), 60.0, 200.0)
    # Heat into an empty zone goes to the area where it begins, as in VariableArea_EmptyZone; a thin one covers only its own area
    for (zones, areas, T_a, heat) in (([0.5, 0, 0.5], [0.5, 0.5], [300, 400, 400], [0, 100]), ([1.0, 0, 0], [0.5, 0.5], [350, 400, 400], [0, 100]), ([0, 0, 1.0], [0.5, 0.5], [300, 300, 350], [100, 0]), ([0.5, 2.0e-9, 0.5 - 2.0e-9], [0.5, 0.5], [300, 400, 400], [0, 100]))
        @named shared = SharedArea(; zones, areas)
        @named into = FixedHeatFlow(Q_flow = [0.0, 100, 0], n = 3)
        @named wall = FixedTemperature(T = [300.0, 400], n = 2)
        sys, sol = simulate(System([connect(into.port, shared.port_a), connect(wall.port, shared.port_b)], t, [], []; systems = [shared, into, wall], name = :m), 1.0)
        @test sol(1.0; idxs = [sys.shared.port_a.T[i] for i in 1:3]) ≈ T_a rtol = 1.0e-6
        @test sol(1.0; idxs = [-sys.shared.port_b.Q_flow[j] for j in 1:2]) ≈ heat atol = 1.0e-4
    end
    # Hydrogen on a metal from nothing on: both sides stay in balance; and with a limited speed for two elements, one of them below 0
    for (C, exponent, at_end) in ((t^2, 2, 1.0), (t, 2, 1.0), (1.0e-12, 2, 1.0e-6), (t, 1, 1.0))
        @named gas = FixedConcentration(; C)
        @named surface = SolubilityInterface(; exponent)
        @named metal = MassConductance(KA = 1.0)
        @named vacuum = FixedConcentration(C = 0)
        sys, sol = simulate(System([connect(gas.port, surface.port_a), connect(surface.port_b, metal.port_a), connect(metal.port_b, vacuum.port)], t, [], []; systems = [gas, surface, metal, vacuum], name = :m), 1.0)
        @test sol(1.0; idxs = sys.metal.port_a.n_flow[1]) ≈ at_end rtol = 1.0e-4
    end
    @named gas = FixedConcentration(C = 1, n = 2)
    @named surface = SolubilityInterface(; exponent = 2, kA = 6.0, n = 2)
    @named metal = FixedConcentration(C = [0.5, -0.5], n = 2)
    sys, sol = simulate(System([connect(gas.port, surface.port_a), connect(surface.port_b, metal.port)], t, [], []; systems = [gas, surface, metal], name = :m), 1.0)
    @test sol(1.0; idxs = [sys.surface.port_a.n_flow[i] for i in 1:2]) ≈ [3 * 0.75, 3 * 1.25]
end

@testset "two elements with a function" begin
    # 10 K: as much for one element as for two, in all four forms
    forms = (; UA = 2, R = 0.5), (; UA = (a, b) -> 2, R = (a, b) -> 0.5)
    for n in (1, 2), form in forms, key in (:UA, :R)
        @named hot = FixedTemperature(; T = 310.0, n)
        @named cold = FixedTemperature(; T = 300.0, n)
        @named path = HeatConductance(; n, (key => form[key],)...)
        sys, sol = simulate(System([connect(hot.port, path.port_a), connect(path.port_b, cold.port)], t, [], []; systems = [hot, cold, path], name = :m), 1.0)
        @test final(sol, sum(sys.path.port_a.Q_flow[i] for i in 1:n)) ≈ 20
    end
end
