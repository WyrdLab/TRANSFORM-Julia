include("setup.jl")
using TRANSFORM.Fluid: cone_loss, grid_loss, friction_factor
water = Water()

# Fittings in a row between a flow and a pressure
function in_a_row(fittings, medium, m_flow, T_a, p_b, T_b)
    @named source = MassFlowSource(; medium, m_flow, T = T_a)
    @named sink = PressureBoundary(; medium, p = p_b, T = T_b)
    ports = [source.port; reduce(vcat, [[f.port_a, f.port_b] for f in fittings]); sink.port]
    eqs = [connect(ports[i], ports[i + 1]) for i in 1:2:length(ports)]
    return System(eqs, t, [], []; systems = [source; sink; fittings], name = :m)
end

@testset "bends, cones and plates, as in Dymola" begin
    # TRANSFORMTest.Fluid.FittingsAndResistances.Bends_Cones_Plates: 1.2 to -0.8 kg/s
    diameter = 0.03
    losses = (
        elbow = Bend(; diameter, radius = 0.075, angle = deg2rad(75), roughness = 3.0e-5), miter = FixedLoss(miter_bend_loss(deg2rad(60)); diameter),
        orifice = FixedLoss(orifice_loss(0.6^2); diameter), holes = FixedLoss(orifice_loss(30 * (4 / 30)^2); diameter),
        plate = FixedLoss(orifice_loss(0.4); diameter), cone = Cone(diameter_a = 0.03, diameter_b = 0.05, half_angle = deg2rad(6), roughness = 3.0e-5),
    )
    fittings = [Fitting(; name, medium = water, loss) for (name, loss) in pairs(losses)]
    sys, sol = simulate(in_a_row(fittings, water, 1.2 - 2t, 300.0, 4.0e6, 350.0), 1.0)
    records = (
        0.0 => (317.232635, 765.030762, 16188.4277, 4576.43164, 11882.2598, 130.713593),
        0.5 => (11.2580528, 21.2511635, 449.684906, 127.123878, 330.064056, 4.00955296),
        0.75 => (-21.4802189, -48.9339371, -1035.46521, -292.721191, -760.02002, -3.50097013),
        1.0 => (-139.422226, -347.977203, -7363.33545, -2081.57837, -5404.58691, -22.8329124),
    )
    for (time, record) in records, (name, expected) in zip(keys(losses), record)
        @test sol(time; idxs = getproperty(sys, name).dp) ≈ expected rtol = 2.0e-4
    end
    # The coefficients of cones of 10° to 170°, widening to 9 and 2 times the area and narrowing to half of it
    d(area) = sqrt(4area / π)
    for (time, wide, little, narrowing) in (
            (0.0, 0.129449084, 0.0559789166, 0.034399312), (0.1, 0.490324199, 0.176889449, 0.035904862), (0.25, 0.807032049, 0.294064254, 0.0668794513),
            (0.5, 0.815181971, 0.276250005, 0.141075313), (1.0, 0.808835983, 0.253378659, 0.32258001),
        )
        angle = deg2rad(5 + 80time)
        @test cone_loss(5.0e4, d(1.0e-4), d(9.0e-4), angle, 2.0e-5) ≈ wide rtol = 1.0e-4
        @test cone_loss(5.0e4, d(2.0e-4), d(4.0e-4), angle, 2.0e-5) ≈ little rtol = 1.0e-4
        @test cone_loss(5.0e4, d(4.0e-4), d(2.0e-4), angle, 2.0e-5) ≈ narrowing rtol = 1.0e-4
    end
    @test cone_loss(5.0e4, 0.1, 0.1, 0.2, 0.0) == 0
end

@testset "a sudden change and a spacer grid, as in Dymola" begin
    # SuddenChange_Turbulent: 0.6 kg/s either way, water of constant density
    medium = LinearLiquid(rho_ref = 995.586, kappa_T = 1.0e-15)
    fitting = Fitting(; name = :change, medium, loss = SuddenChange(diameter_a = 0.02, diameter_b = 0.02 / sqrt(0.4)))
    sys, sol = simulate(in_a_row([fitting], medium, 0.6 * cos(π * t), 300.0, 1.0e5, 300.0), 1.0)
    for (time, expected) in ((0.0, 659.472168), (0.1, 596.498169), (0.3, 227.842041), (1.0, -624.420898))
        @test sol(time; idxs = sys.change.dp) ≈ expected rtol = 1.0e-4
    end
    # SpacerGrid_Blockage
    fitting = Fitting(; name = :grid, medium = water, loss = SpacerGrid(blockage = 0.45, area = 2.0e-3, diameter = 0.011))
    sys, sol = simulate(in_a_row([fitting], water, 1.55 + 13.95t, 300.0, 1.0e6, 300.0), 1.0)
    for (time, expected) in ((0.0, 602.459595), (0.1, 1973.18518), (0.3, 6728.64258), (1.0, 42709.0625))
        @test sol(time; idxs = sys.grid.dp) ≈ expected rtol = 2.0e-4
    end
end

@testset "a pressure that swings through zero" begin
    # Hot water comes from a, cold from b. By hand: dp = K rho v² / 2 with the density before the fitting
    losses = (FixedLoss(2.0; K_back = 5.0, area = 1.0e-3), Bend(diameter = 0.03, roughness = 1.0e-5), Cone(diameter_a = 0.05, diameter_b = 0.03, half_angle = 0.2), SpacerGrid(blockage = 0.3, area = 1.0e-3, diameter = 0.01))
    for loss in losses, tol in (1.0e-6, 1.0e-8)
        @named a = PressureBoundary(; medium = water, p = 5.0e5 + 2.0e3 * sin(2π * t), T = 400.0)
        @named b = PressureBoundary(; medium = water, p = 5.0e5, T = 300.0)
        @named fitting = Fitting(; medium = water, loss)
        @named m = System([connect(a.port, fitting.port_a), connect(fitting.port_b, b.port)], t, [], []; systems = [a, b, fitting])
        sys, sol = simulate(m, 2.0; tol)
        @test all(sol[sys.fitting.dp] .* sol[sys.fitting.m_flow] .> -1.0e-6)
        if loss isa FixedLoss
            hot, cold = (fluid_state(water, 5.0e5, enthalpy(water, 5.0e5, T)).rho for T in (400.0, 300.0))
            @test sol(0.25; idxs = sys.fitting.m_flow) ≈ 1.0e-3 * sqrt(2hot * 2.0e3 / 2) rtol = 1.0e-5
            @test sol(0.75; idxs = sys.fitting.m_flow) ≈ -1.0e-3 * sqrt(2cold * 2.0e3 / 5) rtol = 1.0e-5
        end
    end
end

@testset "inertia with a check, by hand" begin
    # A pressure that swings by 1 bar against 1e5 Pa for each kg/s. The flow goes forward only: m' L / A = p - R m from rest at each start
    L, A, R = 1.0e3, 0.01, 1.0e5
    medium = LinearLiquid()
    @named a = PressureBoundary(; medium, p = 3.0e5 - 1.0e5 * cos(t), T = 300.0)
    @named b = PressureBoundary(; medium, p = 3.0e5, T = 300.0)
    @named inertia = FluidInertia(; medium, length = L, area = A, check = true)
    @named pipe = Valve(; medium, flow = LinearFlow(R))
    @named m = System([connect(a.port, inertia.port_a), connect(inertia.port_b, pipe.port_a), connect(pipe.port_b, b.port)], t, [], []; systems = [a, b, inertia, pipe])
    sys, sol = simulate(m, 10.0)
    flow(time) = sol(time; idxs = sys.inertia.m_flow)
    r = R * A / L # forward from t = pi / 2 on: m' = -(A / L) 1e5 cos(t) - r m
    forced(t) = -(r * cos(t) + sin(t)) / (1 + r^2) * 1.0e5 * A / L
    for time in (2.0, 3.0, 4.0)
        @test flow(time) ≈ forced(time) - forced(π / 2) * exp(-r * (time - π / 2)) rtol = 1.0e-3
    end
    @test abs(flow(1.0)) < 1.0e-6 && abs(flow(7.5)) < 1.0e-6
    @test minimum(sol[sys.inertia.m_flow]) > -1.0e-5
    @test flow(9.0) ≈ flow(9.0 - 2π) rtol = 1.0e-3
end

@testset "inertia with a check that starts backward, and a short push" begin
    medium = LinearLiquid()
    for (push, start, tstops, expected) in ((0.0, -0.1, [], 0.0), (1.0e5 * (2exp(-((t - 5) / 0.2)^2) - 1), 0.0, [5.0], 0.20649))
        @named a = PressureBoundary(; medium, p = 3.0e5 + push, T = 300.0)
        @named b = PressureBoundary(; medium, p = 3.0e5, T = 300.0)
        @named inertia = FluidInertia(; medium, length = 1.0e3, area = 0.01, check = true, m_flow_start = start)
        @named m = System([connect(a.port, inertia.port_a), connect(inertia.port_b, b.port)], t, [], []; systems = [a, b, inertia])
        sys = mtkcompile(m)
        sol = solve(ODEProblem(sys, [], (0.0, 100.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops)
        @test SciMLBase.successful_retcode(sol)
        @test maximum(sol[sys.inertia.m_flow]) ≈ expected rtol = 1.0e-3
        @test minimum(sol[sys.inertia.m_flow]) > -1.0e-6
    end
end

@testset "thin steam through a narrow hole, by hand" for open in (0.01, 1.0e-6)
    fitting = Fitting(; name = :hole, medium = water, loss = FixedLoss(orifice_loss(open); area = 0.001))
    @named a = PressureBoundary(; medium = water, p = 1.0e5 + 100cos(t), T = 450.0)
    @named b = PressureBoundary(; medium = water, p = 1.0e5, T = 450.0)
    @named m = System([connect(a.port, fitting.port_a), connect(fitting.port_b, b.port)], t, [], []; systems = [a, b, fitting])
    sys, sol = simulate(m, 3.0)
    rho = sol(0.0; idxs = sys.b.p) / (461.526 * 450) # an ideal gas, within 1.5 %
    @test sol(0.0; idxs = sys.hole.m_flow) ≈ 0.001 * sqrt(2rho * 100 / orifice_loss(open)) rtol = 1.5e-2
    @test sol(3.0; idxs = sys.hole.m_flow) ≈ -0.001 * sqrt(-2rho * 100cos(3.0) / orifice_loss(open)) rtol = 1.5e-2
end

@testset "fittings without loss" begin
    for loss in (Cone(diameter_a = 0.05, diameter_b = 0.05, half_angle = 0.2), SuddenChange(diameter_a = 0.05, diameter_b = 0.05), Bend(diameter = 0.05, angle = 0.0))
        fitting = Fitting(; name = :none, medium = water, loss)
        sys, sol = simulate(in_a_row([fitting], water, cos(t), 300.0, 2.0e5, 300.0), 5.0)
        @test all(abs.(sol[sys.none.dp]) .< 1)
    end
end

@testset "height, by hand" begin
    # 3 m up to equal pressure on the way: standing water weighs rho g h, and each kg that rises loses g h of its enthalpy
    medium = LinearLiquid(rho_ref = 1000.0, kappa_T = 1.0e-15)
    for (extra, m_flow) in ((0.0, 0.0), (1.0e3, 1.0), (-1.0e3, -1.0))
        @named a = PressureBoundary(; medium, p = 2.0e5 + 3.0e3 * 9.80665 + extra, h = 1.0e5)
        @named b = PressureBoundary(; medium, p = 2.0e5, h = 1.0e5)
        @named rise = Fitting(; medium, loss = FixedLoss(2.0e0; area = 1.0e-3), dheight = 3.0)
        @named m = System([connect(a.port, rise.port_a), connect(rise.port_b, b.port)], t, [], []; systems = [a, b, rise])
        sys, sol = simulate(m, 1.0)
        @test final(sol, sys.rise.m_flow) ≈ m_flow atol = 1.0e-6
        @test final(sol, sys.rise.port_b.h_outflow) ≈ 1.0e5 - 3 * 9.80665
        @test final(sol, sys.rise.port_a.h_outflow) ≈ 1.0e5 + 3 * 9.80665
    end
end

@testset "a flow that its friction slows down, by hand" begin
    # Fanning and Sumner (2020), TRANSFORM's PumpTripCoastdown: m_flow = m_flow_start / (1 + t / t_half)
    medium = LinearLiquid(rho_ref = 1000.0, kappa_T = 1.0e-15)
    @named a = PressureBoundary(; medium, p = 2.0e5, T = 300.0)
    @named b = PressureBoundary(; medium, p = 2.0e5, T = 300.0)
    @named inertia = FluidInertia(; medium, length = 80.0, area = 0.02, m_flow_start = 40.0)
    @named friction = Fitting(; medium, loss = FixedLoss(5.0; area = 0.01))
    @named m = System([connect(a.port, inertia.port_a), connect(inertia.port_b, friction.port_a), connect(friction.port_b, b.port)], t, [], []; systems = [a, b, inertia, friction])
    sys, sol = simulate(m, 20.0)
    t_half = (80 / 0.02) * 2 * 1000 * 0.01^2 / (5 * 40)
    for time in (1.0, 4.0, 20.0)
        @test sol(time; idxs = sys.inertia.m_flow) ≈ 40 / (1 + time / t_half) rtol = 1.0e-5
    end
end

@testset "flow by the difference of density alone, as in Dymola" begin
    # TRANSFORMTest.Fluid.FittingsAndResistances.Buoyancy_Reversal: 1 m up or down, 325 K at a and 300 to 350 K at b
    T_b = 325 + 25 * sinpi(t)
    round = (; diameter = 0.05)
    cases = (
        (1, PipeLoss(; length = 1.0, diameter = 0.05, roughness = 2.5e-5, K = 1.0), (0.0, 0.594842374, 0.685127378)),
        (-1, FixedLoss(0.02 * 1 / 0.05 + 1; round...), (0.846967936, 0.0, 0.0)),
    )
    for (dheight, loss, record) in cases
        @named a = PressureBoundary(; medium = water, p = 1.0e5, T = 325.0)
        @named b = PressureBoundary(; medium = water, p = 1.0e5, T = T_b)
        @named fitting = Fitting(; medium = water, loss, dheight, buoyant = true)
        @named m = System([connect(a.port, fitting.port_a), connect(fitting.port_b, b.port)], t, [], []; systems = [a, b, fitting])
        sys, sol = simulate(m, 2.0; tstops = [0.5, 1.0, 1.25, 1.5])
        for (time, expected) in zip((0.5, 1.25, 1.5), record)
            @test sol(time; idxs = sys.fitting.m_flow) ≈ expected rtol = 2.0e-3
        end
    end
end
