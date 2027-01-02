# `PlateHX` against heat balances by hand and Dymola's results of TRANSFORMTest.HeatExchangers.{PlateChannels_Layouts, PlateWall_Exchangers, PrintedCircuit_Layouts, PrintedCircuit_Wall}
include("setup.jl")

water = LinearLiquid(rho_ref = 995.586, cp = 4184.0, mu = 1.0e-3, lambda = 0.598) # ConstantPropertyLiquidWater
function plates(sizes, alpha; m_flow, material = ConstantSolid(rho = 7990.0, cp = 500.0, lambda = 20.0), T_start = 350.0, n = 3, t_end = 1000.0, sign = 1, Start = FixedStart, options...)
    side(k, T) = (; sizes[k]..., medium = water, heat_transfer = ConstantCoefficient(alpha[k]), start = Start(; p = 2.0e5, T))
    @named hx = PlateHX(; side_1 = side(1, T_start), side_2 = side(2, 300.0), wall = (; geometry = sizes.wall, material), n, n_r = 2, options...)
    @named in_1 = MassFlowSource(medium = water, m_flow = sign * m_flow, T = 350.0)
    @named in_2 = MassFlowSource(medium = water, m_flow = sign * m_flow, T = 300.0)
    @named out_1 = PressureBoundary(medium = water, p = 2.0e5, T = 350.0)
    @named out_2 = PressureBoundary(medium = water, p = 2.0e5, T = 300.0)
    eqs = [connect(in_1.port, hx.port_a1), connect(hx.port_b1, out_1.port), connect(in_2.port, hx.port_a2), connect(hx.port_b2, out_2.port)]
    @named m = System(eqs, t, [], []; systems = [hx, in_1, in_2, out_1, out_2])
    sys, sol = simulate(m, t_end)
    hx = sys.hx
    dp(a, b) = final(sol, a.p) - final(sol, b.p)
    return (; Q = final(sol, hx.Q_flow), Q_2 = final(sol, sum(hx.channel_2.heat_port.Q_flow[i] for i in 1:n)), dp_1 = dp(hx.port_a1, hx.port_b1), dp_2 = dp(hx.port_a2, hx.port_b2), hx, sol)
end
# Mixed volumes, the first of one fluid next to the last of the other, in between `UA`
function by_hand(sizes, alpha; m_flow, lambda = 20.0, n = 3, n_parallel = 1, counter_flow = true)
    area(side) = side.n_channels * side.geometry.heated * side.geometry.length * n_parallel / n
    wall = sizes.wall
    UA = 1 / (1 / (alpha[1] * area(sizes.side_1)) + wall.x / (lambda * wall.y * wall.z * n_parallel / n) + 1 / (alpha[2] * area(sizes.side_2)))
    C, A, b = m_flow * 4184, zeros(2n, 2n), zeros(2n)
    for side in (0, n), i in 1:n
        k, other = side + i, n - side + (counter_flow ? n + 1 - i : i)
        A[k, k], A[k, other] = C + UA, -UA
        i == 1 ? (b[k] = C * (side == 0 ? 350 : 300)) : (A[k, k - 1] = -C)
    end
    return C * (350 - (A \ b)[n])
end

@testset "started at rest" begin
    # The start alone gives the heat by hand. With the temperature of each wall cell taken from its neighbour it failed from 3 volumes on, and with the heat of the fluid as an unknown at 28 of 80 sizes
    sizes = plate_channels(height_1 = 0.004, width = 0.1, length = 0.5, thickness = 0.0005)
    for n in (1, 4, 20), sign in (1, -1)
        x = plates(sizes, (3000.0, 2000.0); m_flow = 0.1, n, sign, Start = SteadyStart, t_end = 10.0)
        @test x.sol[x.hx.Q_flow][1] ≈ by_hand(sizes, (3000, 2000); m_flow = 0.1, n) rtol = 1.0e-5
        @test x.sol[x.hx.Q_flow][1] ≈ x.Q rtol = 1.0e-5
    end
end

@testset "no heat transfer on one side, started steady" begin
    sizes = plate_channels(height_1 = 0.004, width = 0.1, length = 0.5, thickness = 0.0005)
    for alpha in ((3000.0, 0.0), (0.0, 2000.0))
        x = plates(sizes, alpha; m_flow = 0.1, n = 2, Start = SteadyStart, t_end = 10.0)
        @test abs(x.Q) < 1.0e-3
    end
end

@testset "flat plates" begin
    flat = (height_1 = 0.004, height_2 = 0.006, width = 0.2, length = 0.5, thickness = 1.0e-5)
    for (n_1, n_2, Q, dp_1, dp_2) in ((2, 1, 37.3208809, 8.16416168, nothing), (1, 2, 37.3201637, nothing, 2.46667504), (3, 3, 92.639946, 5.4427743, 1.64444995))
        sizes = plate_channels(; flat..., n_1, n_2)
        x = plates(sizes, (15.0, 5.0); m_flow = 0.05)
        @test x.Q ≈ by_hand(sizes, (15, 5); m_flow = 0.05) rtol = 1.0e-4
        @test x.Q ≈ Q rtol = 2.0e-4
        dp_1 === nothing || @test x.dp_1 ≈ dp_1 rtol = 2.0e-3
        dp_2 === nothing || @test x.dp_2 ≈ dp_2 rtol = 2.0e-3
    end
    @test_throws ArgumentError plate_channels(; flat..., n_1 = 3)
    # A wall that counts, and starts cold
    sizes = plate_channels(height_1 = 0.004, height_2 = 0.006, width = 0.1, length = 0.5, thickness = 0.0005, n_2 = 2)
    x = plates(sizes, (3000.0, 2000.0); m_flow = 0.1, T_start = 300.0, n_parallel = 2, t_end = 500.0)
    @test x.Q ≈ by_hand(sizes, (3000, 2000); m_flow = 0.1, n_parallel = 2) rtol = 1.0e-3
    @test x.Q ≈ 6685.89062 rtol = 2.0e-3
    @test x.Q ≈ x.Q_2 rtol = 1.0e-6
    x = plates(sizes, (3000.0, 2000.0); m_flow = 0.1, n_parallel = 2, t_end = 500.0, counter_flow = false)
    @test x.Q ≈ by_hand(sizes, (3000, 2000); m_flow = 0.1, n_parallel = 2, counter_flow = false) rtol = 1.0e-3
    # In counter flow with many volumes: the effectiveness of an exchanger with equal flows. Also when both flows turn round
    UA = 1 / 0.00429166667
    for sign in (1, -1)
        x = plates(sizes, (3000.0, 2000.0); m_flow = 0.1, n_parallel = 2, n = 20, t_end = 500.0, sign)
        sign == 1 && @test x.Q ≈ effectiveness(CounterFlow(), UA / 418.4, 1) * 418.4 * 50 rtol = 0.02
        @test x.Q ≈ by_hand(sizes, (3000, 2000); m_flow = 0.1, n_parallel = 2, n = 20) rtol = 1.0e-3
        @test abs(x.Q - x.Q_2) < 1.0e-3 * abs(x.Q)
    end
end

@testset "printed circuits" begin
    for (n, Q, dp) in (((2, 1), 9.38807964, (1.35329318, 1.46094787)), ((1, 2), 12.6021833, (nothing, 0.730473936)))
        sizes = printed_channels(; radius_1 = 0.015, radius_2 = 0.0175, length = 0.5, n_1 = n[1], n_2 = n[2], factor = 0.001)
        x = plates(sizes, (15.0, 5.0); m_flow = 0.02, material = SS316())
        @test x.Q ≈ Q rtol = 2.0e-4
        dp[1] === nothing || @test x.dp_1 ≈ dp[1] rtol = 2.0e-3
        @test x.dp_2 ≈ dp[2] rtol = 2.0e-3
    end
    for (n, alpha, plate, pitch, Q) in (((1, 1), 10000.0, 0.0032, 0.0025, 310.369843), ((2, 1), 3000.0, 0.0016, 0.0035, 204.875656), ((1, 2), 3000.0, 0.0016, 0.0035, 204.875656))
        sizes = printed_channels(; radius_1 = 0.001, plate_1 = plate, plate_2 = plate, pitch_1 = 0.0025, pitch_2 = pitch, length = 0.5, n_1 = n[1], n_2 = n[2])
        x = plates(sizes, (alpha, alpha); m_flow = 0.01, T_start = 300.0, t_end = 500.0)
        @test x.Q ≈ by_hand(sizes, (alpha, alpha); m_flow = 0.01) rtol = 2.0e-3
        @test x.Q ≈ Q rtol = 2.0e-3
    end
end
