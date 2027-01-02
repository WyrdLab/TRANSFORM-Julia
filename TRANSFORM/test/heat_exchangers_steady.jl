# The exchanger that stores nothing, and the sizing
include("setup.jl")
using TRANSFORM.Media: ForwardDiff

function exchange_steady(hx, media, (m_1, T_a1, T_b1), (m_2, T_a2, T_b2); h_2 = nothing)
    @named a_1 = MassFlowSource(; medium = media[1], m_flow = m_1, T = T_a1)
    a_2 = MassFlowSource(; name = :a_2, medium = media[2], m_flow = m_2, (h_2 === nothing ? (; T = T_a2) : (; h = h_2))...)
    @named b_1 = PressureBoundary(; medium = media[1], p = 1.0e5, T = T_b1)
    @named b_2 = PressureBoundary(; medium = media[2], p = 1.0e5, T = T_b2)
    eqs = [
        connect(a_1.port, hx.port_a1), connect(hx.port_b1, b_1.port),
        connect(a_2.port, hx.port_a2), connect(hx.port_b2, b_2.port),
    ]
    return System(eqs, t, [], []; name = :m, systems = [a_1, a_2, b_1, b_2, hx])
end
oil_and_water = (LinearLiquid(rho_ref = 995.586, cp = 2100.0), LinearLiquid(rho_ref = 995.586, cp = 4200.0))

@testset "every arrangement, while the smaller rate changes sides, as in Dymola" begin # EffectivenessNTU_HX_Arrangements
    for (arrangement, m_oil, expected) in (
            (CounterFlow(), 0.5, [29033.3145, 36641.0977, 48870.8867, 57580.9727]),
            (ParallelFlow(), 0.5, [24759.3555, 30170.0742, 38360.6133, 44128.3672]),
            (ShellPasses(), 0.5, [26648.4883, 32938.4414, 42631.1289, 49411.6445]),
            (ShellPasses(2), 0.5, [28386.9844, 35604.3477, 47055.1211, 55187.9023]),
            (CrossFlow(), 0.5, [27657.1465, 34460.0703, 45670.9961, 54174.9492]),
            (CrossFlow(mixed = :max), 1.0, [29981.9844, 38549.5898, 53848.8711, 66989.8594]),
            (CrossFlow(mixed = :min), 1.0, [30301.084, 38994.9453, 54407.8555, 67404.6562]),
        )
        @named hx = EffectivenessHX(; medium_1 = oil_and_water[1], medium_2 = oil_and_water[2], UA = 900 + 1500t, arrangement)
        sys, sol = simulate(exchange_steady(hx, oil_and_water, (m_oil, 370.0, 370.0), (0.15 + 0.25t, 300.0, 300.0)), 1.0)
        @test sol([0.0, 0.2, 0.6, 1.0]; idxs = sys.hx.Q_flow).u ≈ expected rtol = 1.0e-5
    end
end

@testset "streams that stop and turn around, as in Dymola" begin # EffectivenessNTU_HX_RestAndReversal
    s, times = 1 - t, [0.0, 0.5, 1.5, 2.0]
    for (arrangement, UA, one, two, expected) in (
            (CounterFlow(), 400.0, (0.2s, 380.0, 360.0), (0.15, 300.0, 310.0), [17757.7012, 13329.2344, 8704.47559, 12028.3135]),
            (CounterFlow(), 500.0, (0.25, 290.0, 360.0), (0.12s, 375.0, 350.0), [-21547.8613, -16631.2695, -9674.23926, -13221.2568]),
            (CounterFlow(), 450.0, (-0.2, 380.0, 360.0), (-0.2 + 0.1s, 300.0, 310.0), [10862.0693, 11820.5557, 12610.666, 12809.9619]),
            (ParallelFlow(), 300.0, (0.2s, 380.0, 360.0), (0.15, 300.0, 310.0), [14029.8193, 10724.3877, 8880.7832, 11250.2969]),
            (ShellPasses(), 400.0, (0.2 * (max(s, 0) + min(s + 0.1, 0)), 380.0, 360.0), (0.15, 300.0, 310.0), [16837.5117, 12378.2695, 8083.08887, 12180.5049]),
        )
        @named hx = EffectivenessHX(; medium_1 = oil_and_water[1], medium_2 = oil_and_water[2], UA, arrangement)
        sys, sol = simulate(exchange_steady(hx, oil_and_water, one, two), 2.0)
        (; hx) = sys
        @test sol(times; idxs = hx.Q_flow).u ≈ expected rtol = 1.0e-5
        # What leaves through the port carries the heat, whichever way it goes
        for (i, medium, a, b, T_out, T_in, sign) in ((1, oil_and_water[1], hx.port_a1, hx.port_b1, hx.T_out_1, hx.T_in_1, -1), (2, oil_and_water[2], hx.port_a2, hx.port_b2, hx.T_out_2, hx.T_in_2, 1))
            for time in times
                m, Q, arriving, leaving, h_a, h_b = sol(time; idxs = [hx.m_flow[i], hx.Q_flow, T_in, T_out, a.h_outflow, b.h_outflow])
                @test abs(m) * ((m >= 0 ? h_b : h_a) - enthalpy(medium, 1.0e5, arriving)) ≈ sign * Q rtol = 1.0e-5
                @test abs(m) * medium.cp * (leaving - arriving) ≈ sign * Q rtol = 1.0e-5
            end
        end
        @test all(isfinite, sol(1.0; idxs = [hx.Q_flow, hx.T_out_1, hx.T_out_2, hx.port_b1.h_outflow, hx.port_b2.h_outflow]))
    end
    water = Water()
    @named hx = EffectivenessHX(; medium_1 = oil_and_water[1], medium_2 = water, UA = 400 - 100s, cp_2 = 1.0e10)
    sys, sol = simulate(exchange_steady(hx, (oil_and_water[1], water), (0.2, 420.0, 360.0), (0.02, 300.0, 350.0); h_2 = 6.0e5), 2.0)
    # The oil approaches the boiling point that IAPWS-IF97 gives for 1 bar (table 36). That of Dymola is 1.7 mK higher, which is all of the difference
    by_hand = [420 * (1 - exp(-(400 - 100 * (1 - time)) / 420)) * (420 - 372.755919) for time in times]
    @test sol(times; idxs = sys.hx.Q_flow).u ≈ by_hand rtol = 1.0e-6
    @test by_hand ≈ [10128.4121, 11218.5889, 13045.6094, 13808.376] rtol = 5.0e-5
end

@testset "a stream turned around in two shells, and a fluid that could not leave so cold" begin
    c = LinearLiquid(cp = 1000.0)
    @named hx = EffectivenessHX(; medium_1 = c, medium_2 = c, UA = 5000.0, arrangement = ShellPasses(2), cp_1 = 1000.0)
    sys, sol = simulate(exchange_steady(hx, (c, c), (1.0, 350.0, 350.0), (-1.0, 300.0, 300.0)), 1.0)
    one = effectiveness(ShellPasses(), 2.5, 1.0) # both streams through the first shell, then both through the second
    @test final(sol, sys.hx.Q_flow) ≈ 1000 * 50 * (one + (1 - 2one) * one) rtol = 1.0e-5
    @test haskey(ModelingToolkit.initial_conditions(sys), sys.hx.cp_1) # can be changed after compiling
    water = Water()
    @named hx = EffectivenessHX(; medium_1 = water, medium_2 = water, UA = 1.0e4)
    sys, sol = simulate(exchange_steady(hx, (water, water), (1.0, 370.0, 300.0), (2.4, 300.0, 300.0)), 1.0)
    @test final(sol, sys.hx.port_a1.h_outflow) ≈ enthalpy(water, 1.0e5, 300.0) rtol = 1.0e-3
end

@testset "as the log mean exchanger in Dymola" begin # LMTD_HX_parallelFlow: oil and water
    media = (LinearLiquid(rho_ref = 995.586, cp = 2131.0), LinearLiquid(rho_ref = 995.586, cp = 4178.0))
    UA = 38.1 * 5.178
    @named hx = EffectivenessHX(; medium_1 = media[1], medium_2 = media[2], UA, arrangement = ParallelFlow())
    sys, sol = simulate(exchange_steady(hx, media, (0.1, 373.15, 333.15), (0.2, 303.15, 313.35)), 1.0)
    (; Q_flow, T_in_1, T_in_2, T_out_1, T_out_2) = sys.hx
    @test sol(1.0; idxs = [Q_flow, T_out_1, T_out_2]) ≈ [8166.72021, 334.826569, 312.923492] rtol = 1.0e-5
    @test UA * log_mean(final(sol, T_in_1 - T_in_2), final(sol, T_out_1 - T_out_2)) ≈ final(sol, Q_flow) rtol = 1.0e-5
end

@testset "between two volumes" begin
    liquid = LinearLiquid()
    @named hx = EffectivenessHX(; medium_1 = liquid, medium_2 = liquid, UA = 500.0)
    parts = [MixingVolume(; name = Symbol(:v_, i), medium = liquid, V = 0.1, start = FixedStart(p = p, T = T)) for (i, p, T) in ((1, 3.0e5, 370.0), (2, 2.0e5, 350.0), (3, 2.0e5, 300.0), (4, 2.5e5, 310.0))]
    ports = [hx.port_a1, hx.port_b1, hx.port_a2, hx.port_b2]
    @named m = System([connect(v.port_1, port) for (v, port) in zip(parts, ports)], t, [], []; systems = [parts; hx])
    sys = mtkcompile(m)
    sol = solve(ODEProblem(sys, [sys.hx.R_1 => 1.0e4, sys.hx.R_2 => 1.0e4], (0.0, 200.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    energy = sum(v.rho * v.h * 0.1 - v.p * 0.1 for v in (sys.v_1, sys.v_2, sys.v_3, sys.v_4))
    @test sol(200.0; idxs = energy) ≈ sol(0.0; idxs = energy) rtol = 1.0e-7
    @test abs(final(sol, sys.hx.m_flow[1])) < 1.0e-5
end

@testset "sizing" begin
    # Cengel, Heat and Mass Transfer, example 11-8: geothermal water heats water from 20 to 80 °C in a double pipe; the book finds 108 m
    C_1, C_2 = 2 * 4310.0, 1.2 * 4180.0
    NTU = transfer_units(CounterFlow(), 60 / 140, C_2 / C_1)
    @test NTU * C_2 / 640 / (π * 0.015) ≈ 108 rtol = 0.01
    hot_out = 160 - 60 * C_2 / C_1
    @test NTU ≈ 60 / log_mean(160 - 80, hot_out - 20)
    @test log_mean(-80.0, -20.0) ≈ -60 / log(4) && log_mean(30.0, 30.0) == 30 && log_mean(30.0, 30.0 * (1 + 1.0e-4)) ≈ 30.0015 && log_mean(5.0, -3.0) == 0
    for a in (CounterFlow(), ParallelFlow(), ShellPasses(), ShellPasses(3), CrossFlow(), CrossFlow(mixed = :max), CrossFlow(mixed = :min)), NTU in (0.3, 2.0, 4.0)
        @test effectiveness(a, NTU, 0.0) ≈ 1 - exp(-NTU) rtol = 1.0e-5 # a fluid that boils: then the arrangement does not matter
        @test effectiveness(a, NTU, 1.0) ≈ effectiveness(a, NTU, 1 - 1.0e-5) rtol = 1.0e-4
        for c in (0.0, 0.3, 1 - 5.0e-7, 1.0)
            @test transfer_units(a, effectiveness(a, NTU, c), c) ≈ NTU rtol = 1.0e-8
            # The slope a solver sees, also for equal rates and for one stream at rest
            at(x) = effectiveness(a, NTU, x)
            @test ForwardDiff.derivative(at, c) ≈ (at(c + 1.0e-5) - at(c - 1.0e-5)) / 2.0e-5 rtol = 1.0e-5
        end
    end
    @test [effectiveness(ShellPasses(n), 5.0, c) for (n, c) in ((2, 0.7), (3, 0.7), (2, 1.0))] ≈ [0.831793487, 0.877545118, 0.727389455] rtol = 1.0e-6 # ShellAndTube_ShellPasses in Dymola
    # At and near the most that an arrangement reaches
    @test transfer_units(ParallelFlow(), 0.5, 1.0) == transfer_units(CounterFlow(), 1.0, 0.0) == transfer_units(ShellPasses(), 0.6, 1.0) == Inf
    @test transfer_units(CounterFlow(), 0.999999, 1.0) ≈ 999999 && transfer_units(CrossFlow(mixed = :max), 0.9999999, 0.0) ≈ log(1.0e7)
    @test log_mean(1.0e-15, 100.0) == log_mean(100.0, 1.0e-15) ≈ 100 / log(1.0e17)
end
