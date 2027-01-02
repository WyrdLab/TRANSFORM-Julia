# The exchanger made of tubes in a shell
include("setup.jl")

like_dymola = LinearLiquid(rho_ref = 995.586) # ConstantPropertyLiquidWater
steel = ConstantSolid(rho = 7990.0, cp = 500.0, lambda = 20.0)
# Off until 20 s, then on within 20 s, as in TRANSFORMTest.HeatExchangers.Distributed_FluidsAtRest
struct Rising <: AbstractHeatTransfer
    alpha::Float64
end
TRANSFORM.Fluid.heat_transfer_coefficient(::Rising, p, f) = p.alpha * min(1, max(0, (t - 20) / 20))

function exchange_detailed(hx, media, into_tube, into_shell; p = (2.0e5, 2.0e5), back = (350.0, 300.0))
    @named in_1 = MassFlowSource(; medium = media[1], m_flow = into_tube[1], T = into_tube[2])
    @named in_2 = MassFlowSource(; medium = media[2], m_flow = into_shell[1], T = into_shell[2])
    @named out_1 = PressureBoundary(; medium = media[1], p = p[1], T = back[1])
    @named out_2 = PressureBoundary(; medium = media[2], p = p[2], T = back[2])
    eqs = [
        connect(in_1.port, hx.port_a_tube), connect(hx.port_b_tube, out_1.port),
        connect(in_2.port, hx.port_a_shell), connect(hx.port_b_shell, out_2.port),
    ]
    return System(eqs, t, [], []; name = :m, systems = [in_1, in_2, out_1, out_2, hx])
end
function steel_exchanger(; n_r = 2, diameter = 0.02, heat_transfer = ConstantCoefficient, n = 3, start_wall = FixedStart(T = 350.0), options...)
    return HeatExchanger(;
        name = :hx, n, n_r, n_tubes = 4, n_parallel = 2, options...,
        tube = (;
            medium = like_dymola, geometry = StraightPipe(; diameter, length = 3.0), material = steel, thickness = 0.003,
            heat_transfer = heat_transfer(3000.0), start = FixedStart(p = 2.0e5, T = 350.0), start_wall,
        ),
        shell = (;
            medium = like_dymola, geometry = Shell(area = π / 4 * 0.05^2, hydraulic_diameter = 0.05, length = 3.0),
            heat_transfer = heat_transfer(2000.0), start = FixedStart(p = 2.0e5, T = 300.0),
        ),
    )
end
# By hand: 3 pairs of volumes, 8 tubes of 20 mm with a wall of 3 mm, 1 m each; `layer` is the resistance of fouling in m²·K/W
function by_hand(; layer = 0, diameter = 0.02, counter_flow = true)
    outer = diameter + 0.006
    g = 8 / (1 / (3000 * π * diameter) + log(outer / diameter) / (2π * 20) + layer / (π * outer) + 1 / (2000 * π * outer))
    C_1, C_2 = 4184.0, 1.5 * 4184
    counter_flow || return (s = 1 / C_1 + 1 / C_2; 70 * (1 - (1 + g * s)^-3) / s)
    d = cumprod([1.0; fill((1 + g / C_2) / (1 + g / C_1), 2)])
    return 70 * g * sum(d) / (d[1] * (1 + g / C_1) + g / C_2 * sum(d))
end
media = (like_dymola, like_dymola)

@testset "flow and heat transfer that begin, as in Dymola" begin
    running = min(1, max(0, (t - 20) / 20))
    sys, sol = simulate(exchange_detailed(steel_exchanger(; heat_transfer = Rising, start_wall = FixedStart(T = [350.0 350.0 350.0; 300.0 300.0 300.0])), media, (running, 370.0), (1.5 * running, 300.0)), 500.0)
    # Not closer: TRANSFORM has its two nodes at the faces of the wall, here the outer one lies inside
    times = [50.0, 70.0, 100.0, 500.0]
    @test sol(times; idxs = sys.hx.Q_flow_shell).u ≈ [83134.9844, 84382.9844, 84447.4141, 84448.1406] rtol = 5.0e-3
end

@testset "steady, by hand, with a fine wall" begin
    for (options, hand) in (
            ((;), (;)), ((; counter_flow = false), (; counter_flow = false)), ((; fouling = 2.0e-4), (; layer = 2.0e-4)),
        )
        sys, sol = simulate(exchange_detailed(steel_exchanger(; n_r = 8, options...), media, (1.0, 370.0), (1.5, 300.0)), 500.0; tol = 1.0e-7)
        @test final(sol, sys.hx.Q_flow_shell) ≈ by_hand(; hand...) rtol = 1.0e-3
        @test final(sol, sys.hx.Q_flow_tube) ≈ -final(sol, sys.hx.Q_flow_shell) rtol = 1.0e-5
    end
end

@testset "wider tubes without compiling again, and a stream that turns around" begin
    sys = mtkcompile(exchange_detailed(steel_exchanger(; n_r = 8), media, (1.0, 370.0), (1.5 * max(-1, 1 - t / 20), 300.0)))
    wider = ODEProblem(sys, [sys.hx.tube.pipe.geometry.diameter => 0.025], (0.0, 500.0))
    sol = solve(wider, FBDF(); initializealg = newton_start(), reltol = 1.0e-7, abstol = 1.0e-7)
    @test SciMLBase.successful_retcode(sol)
    @test final(sol, sys.hx.Q_flow_shell) ≈ by_hand(; diameter = 0.025, counter_flow = false) rtol = 1.0e-3
end

@testset "the wall starts as warm as the fluid in it, and a layer that is cleaned away" begin
    given = (; medium = like_dymola, geometry = StraightPipe(diameter = 0.02, length = 3.0), material = steel, thickness = 0.003, heat_transfer = ConstantCoefficient(3000.0))
    shell = (; medium = like_dymola, geometry = Shell(diameter = 0.1, length = 3.0), heat_transfer = ConstantCoefficient(2000.0), start = FixedStart(p = 2.0e5, T = 300.0))
    for start in (FixedStart(p = 2.0e5, T = [350.0, 330.0]), FixedStart(p = 2.0e5, h = enthalpy.(Ref(like_dymola), 2.0e5, [350.0, 330.0])), SteadyStart(p = 2.0e5, T = [350.0, 330.0]))
        hx = HeatExchanger(; name = :hx, n = 2, n_tubes = 4, fouling = 1.0e-4, tube = (; given..., start), shell)
        sys = mtkcompile(exchange_detailed(hx, media, (1.0, 370.0), (1.5, 300.0)))
        first_of(problem) = (s = solve(problem, FBDF(); initializealg = newton_start(), reltol = 1.0e-6, abstol = 1.0e-6); @test SciMLBase.successful_retcode(s); s)
        sol = first_of(ODEProblem(sys, [], (0.0, 200.0)))
        start isa SteadyStart && (@test sol[sys.hx.Q_flow_tube][1] ≈ -sol[sys.hx.Q_flow_shell][1] rtol = 1.0e-4; continue)
        @test sol[sys.hx.tube.wall.T][1] ≈ [350.0 330.0; 350.0 330.0]
        if start.h === nothing
            warmer = first_of(ODEProblem(sys, [sys.hx.tube.pipe.T_start => [360.0, 340.0], sys.hx.fouling => 0.0], (0.0, 200.0)))
            @test warmer[sys.hx.tube.wall.T][1] ≈ [360.0 340.0; 360.0 340.0]
            @test final(warmer, sys.hx.Q_flow_shell) > 1.03 * final(sol, sys.hx.Q_flow_shell)
        end
    end
end

@testset "shell with its tubes, by hand" begin
    hx(geometry, n_tubes) = HeatExchanger(;
        name = :hx, n = 2, n_tubes,
        tube = (; medium = like_dymola, geometry = StraightPipe(diameter = 0.02, length = 4.0), material = steel, thickness = 0.002, start = FixedStart(p = 2.0e5, T = 350.0)),
        shell = (; medium = like_dymola, geometry, heat_transfer = ConstantCoefficient(1000.0), start = FixedStart(p = 2.0e5, T = 300.0))
    )
    area, perimeter = π / 4 * (0.1^2 - 7 * 0.024^2), π * (0.1 + 7 * 0.024)
    for (geometry, n_tubes, expected) in (
            (Shell(diameter = 0.05, length = 4.0), 1, (π / 4 * (0.05^2 - 0.024^2), 0.05 - 0.024, π * 0.024)), # an annulus
            (Shell(diameter = 0.1, length = 4.0), 7, (area, 4area / perimeter, 7π * 0.024)),
            (Shell(diameter = 0.1, length = 2.0), 7, (π / 4 * (0.1^2 - 14 * 0.024^2), 4 * π / 4 * (0.1^2 - 14 * 0.024^2) / (π * (0.1 + 14 * 0.024)), 14π * 0.024)),
        )
        sys, sol = simulate(exchange_detailed(hx(geometry, n_tubes), media, (0.1, 370.0), (0.2, 300.0)), 1.0; tol = 1.0e-6)
        (; area, diameter, perimeter) = sys.hx.shell.geometry
        @test [sol.ps[area], sol.ps[diameter], sol.ps[perimeter]] ≈ collect(expected)
    end
end

@testset "water that boils in the tubes" begin
    water = Water()
    hx = HeatExchanger(;
        name = :hx, n = 10, n_tubes = 20,
        tube = (; medium = water, geometry = StraightPipe(diameter = 0.015, length = 6.0), material = SS316(), thickness = 0.002, heat_transfer = BoilingTube(), start = FixedStart(p = 1.0e6, T = 440.0)),
        shell = (; medium = water, geometry = Shell(diameter = 0.15, length = 6.0), start = FixedStart(p = 1.5e7, T = 560.0), heat_transfer = TwoRegionNusselt())
    )
    sys, sol = simulate(exchange_detailed(hx, (water, water), (0.3, 440.0), (5.0, 570.0); p = (1.0e6, 1.5e7), back = (440.0, 560.0)), 500.0; tol = 1.0e-6)
    Q, h_1, h_2 = (final(sol, x) for x in (sys.hx.Q_flow_tube, sys.hx.tube.pipe.h, sys.hx.shell.h))
    @test h_1[end] > 1.0e6 # J/kg: water begins to boil at 0.763e6
    @test Q ≈ 0.3 * (h_1[end] - enthalpy(water, 1.0e6, 440.0)) rtol = 1.0e-4
    @test Q ≈ 5.0 * (enthalpy(water, 1.5e7, 570.0) - h_2[end]) rtol = 1.0e-3
end

@testset "no heat transfer in the shell, started steady" begin
    side(alpha, geometry, T) = (; medium = like_dymola, geometry, heat_transfer = ConstantCoefficient(alpha), start = SteadyStart(; p = 2.0e5, T))
    tube = (; side(3000.0, StraightPipe(diameter = 0.02, length = 3.0), 350.0)..., material = steel, thickness = 0.003)
    hx = HeatExchanger(; name = :hx, n = 2, tube, shell = side(0.0, Shell(area = 0.002, hydraulic_diameter = 0.05, length = 3.0), 300.0))
    sys, sol = simulate(exchange_detailed(hx, (like_dymola, like_dymola), (0.5, 350.0), (0.5, 300.0)), 10.0)
    @test final(sol, sys.hx.tube.pipe.T[2]) ≈ 350 rtol = 1.0e-6
end
