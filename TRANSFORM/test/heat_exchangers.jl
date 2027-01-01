include("setup.jl")

# Two streams through an exchanger; each `into` is a mass flow rate and a temperature
function exchange(hx, media, into_1, into_2; p = (2.0e5, 2.0e5), back = (370.0, 300.0))
    @named in_1 = MassFlowSource(; medium = media[1], m_flow = into_1[1], T = into_1[2])
    @named in_2 = MassFlowSource(; medium = media[2], m_flow = into_2[1], T = into_2[2])
    @named out_1 = PressureBoundary(; medium = media[1], p = p[1], T = back[1])
    @named out_2 = PressureBoundary(; medium = media[2], p = p[2], T = back[2])
    eqs = [
        connect(in_1.port, hx.port_a1), connect(hx.port_b1, out_1.port),
        connect(in_2.port, hx.port_a2), connect(hx.port_b2, out_2.port),
    ]
    return System(eqs, t, [], []; name = :m, systems = [in_1, in_2, out_1, out_2, hx])
end
like_dymola = LinearLiquid(rho_ref = 995.586) # ConstantPropertyLiquidWater

@testset "heat transfer that begins, as in Dymola" begin # TRANSFORMTest.HeatExchangers.SimpleHX_NoHeatTransfer
    @named hx = SimpleHX(;
        medium_1 = like_dymola, medium_2 = like_dymola, n = 3, V_1 = 0.005, V_2 = 0.005, UA = 6000 * min(1, max(0, (t - 20) / 20)),
        start_1 = FixedStart(p = 2.0e5, T = 370.0), start_2 = FixedStart(p = 2.0e5, T = 300.0)
    )
    sys, sol = simulate(exchange(hx, (like_dymola, like_dymola), (1.0, 370.0), (1.5, 300.0)), 500.0)
    times = [20.0, 25.0, 30.0, 40.0, 50.0, 100.0, 500.0]
    @test sol(times; idxs = sys.hx.Q_flow).u ≈ [0, 84346.2969, 125410.969, 166561.438, 161229.0, 161199.781, 161199.781] rtol = 1.0e-4
end

@testset "steady, by hand: n = $n" for n in (1, 4, 40) # the oil cooler of Incropera and DeWitt, example 11.1
    oil, water = LinearLiquid(rho_ref = 995.586, cp = 2131.0), LinearLiquid(rho_ref = 995.586, cp = 4178.0)
    C_1, C_2, UA = 0.1 * 2131, 0.2 * 4178, 38.1 * 5.178
    for counter_flow in (true, false)
        @named hx = SimpleHX(;
            medium_1 = oil, medium_2 = water, n, V_1 = 0.001, V_2 = 0.001, UA, counter_flow,
            start_1 = SteadyStart(p = 1.0e5, T = 350.0), start_2 = SteadyStart(p = 1.0e5, T = 310.0)
        )
        sys, sol = simulate(exchange(hx, (oil, water), (0.1, 373.15), (0.2, 303.15)), 1.0)
        Q = final(sol, sys.hx.Q_flow)
        # From one pair of volumes to the next the difference of the temperatures changes by a constant factor
        g = UA / n
        if counter_flow
            d = cumprod([1.0; fill((1 + g / C_2) / (1 + g / C_1), n - 1)]) # T_1 - T_2 in each pair, from the inlet of fluid 1 on
            @test Q ≈ 70 * g * sum(d) / (d[1] * (1 + g / C_1) + g / C_2 * sum(d)) rtol = 1.0e-5
            NTU, c = UA / C_1, C_1 / C_2
            n == 40 && @test Q ≈ C_1 * 70 * (1 - exp(-NTU * (1 - c))) / (1 - c * exp(-NTU * (1 - c))) rtol = 0.01 # without mixing
        else
            s = 1 / C_1 + 1 / C_2
            @test Q ≈ 70 * (1 - (1 + g * s)^-n) / s rtol = 1.0e-5
            n == 1 && @test Q ≈ 6387.87061 rtol = 1.0e-5 # Simple_HX_A_oneVolume in Dymola
            n == 4 && @test Q ≈ 7599.9126 rtol = 1.0e-5 # Simple_HX_parallelFlow in Dymola
        end
    end
end

@testset "pressure loss, and a stream that flows backward" begin
    exchanger(counter_flow) = SimpleHX(;
        name = :hx, medium_1 = like_dymola, medium_2 = like_dymola, n = 2, V_1 = 0.001, V_2 = 0.001, UA = 800.0, R_1 = 5.0e3, R_2 = 4.0e3, counter_flow,
        start_1 = FixedStart(p = 2.0e5, T = 360.0), start_2 = FixedStart(p = 2.0e5, T = 300.0)
    )
    media = (like_dymola, like_dymola)
    sys, sol = simulate(exchange(exchanger(true), media, (0.3, 360.0), (0.4, 300.0)), 100.0)
    @test final(sol, sys.hx.Q_flow) ≈ 26118.7402 rtol = 1.0e-5 # TRANSFORMTest.HeatExchangers.Simple_HX_ReversedStart in Dymola
    @test final(sol, sys.hx.port_a1.p - sys.hx.port_b1.p) ≈ 1500
    @test final(sol, sys.hx.port_a2.p - sys.hx.port_b2.p) ≈ 1600
    # Fluid 2 turns around: then the volumes are those of parallel flow, which has a solution by hand
    sys, sol = simulate(exchange(exchanger(true), media, (0.3, 360.0), (0.4 * max(-1, 1 - t / 10), 290.0)), 200.0)
    s = (1 / 0.3 + 1 / 0.4) / 4184
    @test final(sol, sys.hx.Q_flow) ≈ 60 * (1 - (1 + 400 * s)^-2) / s rtol = 1.0e-5
end

@testset "no flow: both become equally warm" begin
    @named hx = SimpleHX(;
        medium_1 = like_dymola, medium_2 = like_dymola, n = 3, V_1 = 0.002, V_2 = 0.001, UA = 2000.0,
        start_1 = FixedStart(p = 2.0e5, T = 370.0), start_2 = FixedStart(p = 2.0e5, T = 300.0)
    )
    sys, sol = simulate(exchange(hx, (like_dymola, like_dymola), (0.0, 370.0), (0.0, 300.0)), 100.0)
    @test final(sol, sys.hx.side_1.T) ≈ fill((2 * 370 + 300) / 3, 3) rtol = 1.0e-5
    @test final(sol, sys.hx.side_2.T) ≈ fill((2 * 370 + 300) / 3, 3) rtol = 1.0e-5
end

@testset "steam that condenses" begin
    water = Water()
    @named hx = SimpleHX(;
        medium_1 = water, medium_2 = water, V_1 = 0.01, V_2 = 0.002, UA = 1500.0,
        start_1 = FixedStart(p = 1.0e6, T = 500.0), start_2 = FixedStart(p = 2.0e5, T = 300.0)
    )
    sys, sol = simulate(exchange(hx, (water, water), (0.05, 500.0), (1.0, 300.0); p = (1.0e6, 2.0e5), back = (500.0, 300.0)), 1000.0; tol = 1.0e-7)
    Q, h_1, h_2 = (final(sol, x) for x in (sys.hx.Q_flow, sys.hx.side_1.h, sys.hx.side_2.h))
    @test Q ≈ 0.05 * (enthalpy(water, 1.0e6, 500.0) - h_1[end]) rtol = 1.0e-4
    @test Q ≈ h_2[end] - enthalpy(water, 2.0e5, 300.0) rtol = 1.0e-4
    @test h_1[end] < 762.7e3 # all of it is water: 762.7 kJ/kg at the boiling point, from the steam tables
    @test any(T -> isapprox(T, 453.03; atol = 0.05), final(sol, sys.hx.side_1.T))
end
