include("setup.jl")
using TRANSFORM.Fluid: step_loss, baffle_areas

@testset "formulas, as OpenModelica evaluates those of TRANSFORM" begin
    near(x) = y -> isapprox(y, x; rtol = 1.0e-9)
    # f and the limits of laminar and turbulent flow in a bundle
    bundle = wire_wrap_friction(rod = 8.0e-3, wire = 1.0e-3, pitch = 9.1e-3, lead = 0.2, wall = 9.3e-3, channels = (96, 24, 6))
    bare = wire_wrap_friction(rod = 8.0e-3, wire = 0, pitch = 8.5e-3, wall = 8.6e-3)
    for (f, C_laminar, C_turbulent) in ((bundle, 75.74995782944971, 0.16638950692082824), (bare, 68.4890625, 0.14731124999999992))
        @test f(100, 0) ≈ C_laminar / 100 rtol = 1.0e-12
        @test f(1.0e5, 0) ≈ C_turbulent / 1.0e5^0.18 rtol = 1.0e-12
    end
    (; areas, perimeters) = wire_wrap_channels(rod = 8.0e-3, wire = 1.0e-3, pitch = 9.1e-3, lead = 0.2, wall = 9.3e-3)
    @test areas ≈ [1.0328436715237547e-5, 2.270065487154286e-5, 7.707987352050873e-6] rtol = 1.0e-12
    @test perimeters ≈ [0.014152786213314348, 0.02325278621331435, 0.010837508257848148] rtol = 1.0e-12
    @test laminar_friction(:rectangle; ratio = 3) ≈ 68.35867423788856 rtol = 1.0e-12
    @test laminar_friction(:ellipse; ratio = 3) ≈ 70.72594003157 rtol = 1.0e-12
    @test laminar_friction(:triangle; angle = 0.6) ≈ 52.53578046559451 rtol = 1.0e-12
    @test serghides(5.0e3, 0.005) ≈ 1.065321176017282e6 / 5.0e3^2 rtol = 1.0e-12
    @test serghides(1.0e6, 0.005) ≈ 3.0465025820875034e10 / 1.0e6^2 rtol = 1.0e-12
    circle = CrossSection(:circle; diameter = 0.02)
    for (Re, fRe2) in ((1.0e3, 64000.0), (3.0e3, 283124.6358788939), (1.0e5, 3.15601314915496e8))
        @test circle(Re, 0.005) ≈ fRe2 / Re^2 rtol = 1.0e-12
    end
    @test two_phase_multiplier(0.2, 2.8e-4, 1.2e-5, 958, 0.6) ≈ 209.36315213042582 rtol = 1.0e-12
    # Small over large area; narrowing and widening at these Reynolds numbers
    for (ratio, narrowing, widening) in (
            (0.15, [4.63, 0.91666666667, 0.475, 0.5625, 0.6125, 0.65, 0.585, 0.45338234495, 0.44262322546], [3.14, 1.4833333333, 1.31, 0.906552821, 0.775, 0.72279800731, 0.7225, 0.7225, 0.7225]),
            (0.45, [4.55, 0.63, 0.245, 0.315, 0.355, 0.385, 0.386, 0.29506852047, 0.3193316915], [3.02, 0.83333333333, 0.6309505667, 0.37328645571, 0.323, 0.30279800731, 0.3025, 0.3025, 0.3025]),
            (0.58, [4.524, 0.50666666667, 0.18, 0.25, 0.29, 0.32, 0.3024, 0.23149314348, 0.26085968898], [2.948, 0.57, 0.44221123047, 0.26162344819, 0.20467103021, 0.17659072468, 0.1764, 0.1764, 0.1764]),
            (0.8, [2.6876080799, 0.29135574318, 0.10108260478, 0.1427048538, 0.1664889961, 0.18432710283, 0.17243503168, 0.1317659938, 0.14953487812], [0.735, 0.13333333333, 0.10429510153, 0.061703643441, 0.04827146939, 0.040915913643, 0.04, 0.04, 0.04]),
        )
        Re = [12, 300, 2200, 2900, 3300, 3600, 7000, 9800, 5.0e4]
        @test step_loss.(Re, 1.0, sqrt(ratio)) ≈ narrowing rtol = 1.0e-9
        @test step_loss.(Re, sqrt(ratio), 1.0) ≈ widening rtol = 1.0e-9
        losses = [step_loss(R, sqrt(ratio), 1.0) * R^2 for R in 10:5:2.0e4]
        @test all(>(0), diff(losses)) # one flow for each loss
    end
    # Tees: straight and branch, dividing and joining. Diameter of the branch in a run of 50 mm, angle, share of the branch
    for (branch, degrees, share, K) in (
            (0.05, 90, 0.2, [-0.048, 1.024144, 0.27, -0.1728]), (0.05, 90, 0.45, [-0.0405, 1.1251905625, 0.495, 0.328625]), (0.05, 90, 0.7, [0.0588, 1.315609, 0.595, 0.7205]),
            (0.028, 90, 0.2, [0.016, 1.4067315702, 0.27, 0.12673157018]), (0.028, 90, 0.45, [0.081, 3.059078574, 0.495, 2.454078574]), (0.028, 90, 0.7, [0.196, 5.9824617347, 0.595, 5.8024617347]),
            (0.045, 45, 0.2, [-0.048, 0.62636444833, 0.29037037037, -0.20783758573]), (0.045, 45, 0.45, [-0.0405, 0.38176647501, 0.345, 0.19312808642]), (0.045, 45, 0.7, [0.0588, 0.31480650218, 0.057037037037, 0.39263092516]),
            (0.028, 35, 0.2, [0.016, 0.34741898783, 0.15209183673, -0.081176593086]), (0.028, 35, 0.45, [0.081, 0.60196642479, -0.35503507653, 1.4015434975]), (0.028, 35, 0.7, [0.196, 1.9767030207, -1.636875, 3.2555867347]),
        )
        (; dividing, joining) = tee_coefficients(TeeLosses(; diameter = 0.05, branch, angle = deg2rad(degrees)), share)
        @test [dividing..., joining...] ≈ K rtol = 1.0e-9
    end
    @test tee_coefficients(TeeLosses(; diameter = 0.04, branch = 0.03, angle = deg2rad(70)), 0.75).joining[1] ≈ 0.210833 rtol = 1.0e-5 # between the last value of the table and 75°
end

@testset "sections, as in Dymola" begin
    # PipeLoss_Shapes and PipeSections_Factors
    factors(shape; sizes...) = (s = CrossSection(shape; sizes...); (s.laminar, s.turbulent))
    @test all(factors(:rectangle; width = 0.03, height = 0.015) .≈ (0.98, 1.03))
    @test factors(:triangle; height = 0.005, angle = deg2rad(176))[1] ≈ 0.752
    @test factors(:annulus; inner = 0.01, outer = 0.02, offset = 0.0025)[1] ≈ 1.12323308 rtol = 1.0e-6
    for (time, annulus, pointed, perimeter) in ((0, 1.16693008, 0.98, 0.0858634263), (0.5, 1.31019902, 0.9875, 0.0971123427), (1, 1.49867821, 1.0, 0.113761224))
        @test factors(:annulus; outer = 0.05, inner = 0.05 * exp10(-3 + 2.9time))[1] ≈ annulus rtol = 1.0e-6
        angle = 2 * deg2rad(60 + 30time)
        @test factors(:sector; radius = 0.03, angle)[2] ≈ pointed
        time < 1 && @test factors(:triangle; height = 0.01, angle)[2] ≈ pointed
        @test CrossSection(:trapezoid; top = 0.03, bottom = 0.012 + 0.03time, height = 0.02).perimeter ≈ perimeter rtol = 1.0e-6
        @test standard_pipe("8", "30").diameter + time * standard_pipe("12", "40").diameter ≈ (0.205008, 0.356621, 0.508234)[1 + Int(2time)] rtol = 1.0e-6
    end
    # Sides and axes in either order; the exact laminar solution for the ellipse, by hand for the others
    @test CrossSection(:rectangle; width = 1, height = 3) == CrossSection(:rectangle; width = 3, height = 1)
    @test 64 * factors(:ellipse; width = 1, height = 3)[1] ≈ laminar_friction(:ellipse; ratio = 3) rtol = 1.0e-4
    @test 64 * factors(:rectangle; width = 1, height = 3)[1] ≈ laminar_friction(:rectangle; ratio = 3) rtol = 0.02
    duct = CrossSection(:duct; width = 3, height = 2, inner_width = 1, inner_height = 0.5)
    @test (duct.area, duct.perimeter) == (5.5, 13)
    half = CrossSection(:sector; radius = 2, angle = π)
    @test (half.area, half.perimeter) == (2π, 4 + 2π)
end

water = Water()
# Between a flow and a pressure
function with_flow(part, medium, m_flow, T, p; m_flow_end = 1.0, changes = [])
    @named source = MassFlowSource(; medium, m_flow, T)
    @named sink = PressureBoundary(; medium, p, T)
    return simulate(System([connect(source.port, part.port_a), connect(part.port_b, sink.port)], t, [], []; systems = [source, sink, part], name = :m), m_flow_end; changes)
end

@testset "pipes without a volume, as in Dymola" begin
    # PipeLoss_Shapes, with a flow that swings
    section = CrossSection(:rectangle; width = 0.02, height = 0.002)
    for (amplitude, records) in ((0.01, (0.3 => 840.478882, 0.6 => 988.042114)), (0.2, (0.3 => 117347.906, 0.6 => 158376.875)))
        @named slot = Fitting(; medium = water, loss = PipeLoss(; section, length = 1.5, roughness = 1.0e-5))
        sys, sol = with_flow(slot, water, amplitude * sin(π * t), 300.0, 4.0e6; m_flow_end = 2.0)
        for (time, dp) in records
            @test sol(time; idxs = sys.slot.dp) ≈ dp rtol = 1.0e-3 # the viscosities differ by 0.07 %
            @test sol(time + 1; idxs = sys.slot.dp) ≈ -dp rtol = 1.0e-3 # by symmetry
        end
    end
    # A coefficient for each direction on top of laminar friction, by hand: 64 / Re L / D + K
    @named tube = Fitting(; medium = water, loss = PipeLoss(; diameter = 0.02, length = 1.0))
    @named narrow = Fitting(; medium = water, loss = PipeLoss(; diameter = 0.01, length = 1.0))
    sys, sol = with_flow(tube, water, 0.005, 300.0, 2.0e5)
    changed, sol_changed = with_flow(tube, water, 0.005, 300.0, 2.0e5; changes = [sys.tube.loss.diameter => 0.01])
    built, sol_built = with_flow(narrow, water, 0.005, 300.0, 2.0e5)
    @test final(sol_changed, changed.tube.dp) ≈ final(sol_built, built.narrow.dp) ≈ 16 * final(sol, sys.tube.dp) # laminar
    @named tube = Fitting(; medium = water, loss = PipeLoss(; diameter = 0.02, length = 3.0, K = 5, K_back = 9))
    sys, sol = with_flow(tube, water, 0.02 * (1 - 2t), 300.0, 1.0e5)
    f = fluid_state(water, 1.0e5, enthalpy(water, 1.0e5, 300.0))
    for (time, K) in ((0.0, 5), (1.0, 9), (0.45, 5), (0.5001, 9))
        m_flow = 0.02 * abs(1 - 2time)
        Re = 4 * m_flow / (π * 0.02 * f.mu)
        @test abs(sol(time; idxs = sys.tube.dp)) ≈ (64 / Re * 150 + K) * (4 * m_flow / (π * 0.02^2))^2 / 2f.rho rtol = 1.0e-4 atol = 1.0e-3
    end
end

@testset "friction laws in a pipe" begin
    # Friction_WireWrappedRodBundle: 61 rods in sodium
    sizes = (; rod = 4.419e-3, wire = 1.244e-3, pitch = 5.664e-3, lead = 0.1524, wall = 5.7888e-3)
    channels = (96, 24, 6)
    for (kind, records) in ((1, 0, 0) => (0.851089835, 0.0579375885, 0.0248372797), (0, 1, 0) => (0.994847536, 0.0535008498, 0.0194425862), (0, 0, 1) => (0.959601998, 0.0528613888, 0.0196006205), channels => (0.872028291, 0.0543314256, 0.0220557675))
        @test wire_wrap_friction(; sizes..., channels = kind).(exp10.([2, 3.5, 5]), 0) ≈ collect(records) rtol = 1.0e-7
    end
    (; areas, perimeters) = wire_wrap_channels(; sizes...)
    sodium = LinearLiquid(rho_ref = 863.0, cp = 1251.0, mu = 2.9957e-4, lambda = 71.016, kappa_T = 1.0e-10)
    for n in (1, 2, 5), law in (wire_wrap_friction(; sizes..., channels),)
        geometry = FlowChannel(; area = sum(areas .* channels), perimeter = sum(perimeters .* channels), length = 1.7)
        @named bundle = GenericPipe(; medium = sodium, n, geometry, friction = WallFriction(law), start = FixedStart(p = 2.0e5, T = 650.0))
        sys, sol = with_flow(bundle, sodium, 0.02 + 7.98t, 650.0, 2.0e5)
        for (time, dp) in ((0.5, 203470.391), (1.0, 715158.375))
            @test sol(time; idxs = sys.bundle.port_a.p - sys.bundle.port_b.p) ≈ dp rtol = 1.0e-3
        end
    end
    # A law of one's own, and the built-in one in another form: flow through zero, two cells of unequal size. By hand for each half
    blasius(Re, Delta) = 0.316 / Re^0.25
    for law in (blasius, serghides)
        geometry = FlowChannel(; area = [1, 1] * π / 4 * 0.02^2, perimeter = π * 0.02, length = [1.0, 2.0])
        @named pipe = GenericPipe(; medium = water, n = 2, geometry, friction = WallFriction(law), start = FixedStart(p = 2.0e5, T = 300.0))
        sys, sol = with_flow(pipe, water, 0.5 * cos(π * t), 300.0, 2.0e5)
        w = fluid_state(water, 2.0e5, enthalpy(water, 2.0e5, 300.0))
        for (time, sign) in ((0.1, 1), (0.25, 1), (1.0, -1))
            m_flow = 0.5 * abs(cos(π * time))
            dp = law(4 * m_flow / (π * 0.02 * w.mu), 2.5e-5 / 0.02) * 3 / 0.02 * (4 * m_flow / (π * 0.02^2))^2 / 2w.rho
            @test sol(time; idxs = sys.pipe.port_a.p) - 2.0e5 ≈ sign * dp rtol = 1.0e-3
        end
    end
end

@testset "sections that change along a pipe" begin
    # Laminar, 1 m of 40 mm and 1 m of 10 mm: Hagen and Poiseuille, exactly, in either order and direction
    thin = LinearLiquid(rho_ref = 1000.0, mu = 1.0e-3, kappa_T = 1.0e-12)
    # Two widths with the same area
    @named pipe = GenericPipe(; medium = thin, n = 2, geometry = FlowChannel(; area = 1.0e-4, perimeter = [0.04, 0.1], length = [1.0, 3.0]), start = FixedStart(p = 2.0e5, T = 300.0))
    sys, sol = with_flow(pipe, thin, 0.001, 300.0, 2.0e5)
    @test final(sol, sys.pipe.port_a.p) - 2.0e5 ≈ 32 * 1.0e-3 * 0.01 * (1 / 0.01^2 + 3 / 0.004^2) rtol = 1.0e-3
    for diameters in ([0.04, 0.01], [0.01, 0.04]), at_a in (true, false), m_flow in (0.01, -0.01)
        @named pipe = GenericPipe(; medium = thin, n = 2, geometry = FlowChannel(; area = π / 4 * diameters .^ 2, perimeter = π * diameters, length = [1.0, 1.0]), pressure_at_a = at_a, start = FixedStart(p = 2.0e5, T = 300.0))
        sys, sol = with_flow(pipe, thin, m_flow, 300.0, 2.0e5)
        @test final(sol, sys.pipe.port_a.p) - final(sol, sys.pipe.port_b.p) ≈ sum(128 * 1.0e-3 * m_flow / (π * 1000 * d^4) for d in diameters) rtol = 1.0e-4
    end
    # By hand: the loss of each half with its own section, and the mass
    wide, narrow = CrossSection(:annulus; inner = 0.02, outer = 0.04), CrossSection(:circle; diameter = 0.015)
    geometry = FlowChannel(; area = [wide.area, narrow.area], perimeter = [wide.perimeter, narrow.perimeter], heated = [π * 0.02, 0.0], length = [2.0, 1.0], height = [1.0, -0.5], roughness = [1.0e-5, 1.0e-4])
    @named pipe = GenericPipe(; medium = water, n = 2, geometry, heat_transfer = ConstantCoefficient(1000.0), start = SteadyStart(p = 2.0e5, T = 300.0))
    @named wall = FixedTemperature(; T = 350.0, n = 2)
    @named source = MassFlowSource(; medium = water, m_flow = 0.2, T = 300.0)
    @named sink = PressureBoundary(; medium = water, p = 2.0e5, T = 300.0)
    sys, sol = simulate(System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(wall.port, pipe.heat_port)], t, [], []; systems = [source, sink, pipe, wall], name = :m), 1.0)
    value(x) = sol(1.0; idxs = x)
    @test value(sys.pipe.Q_flow[1]) ≈ 1000 * π * 0.02 * 2 * (350 - value(sys.pipe.T[1])) rtol = 1.0e-8
    @test value(sys.pipe.Q_flow[2]) ≈ 0 atol = 1.0e-8
    # What each half loses with its own section: the friction factor of the whole flow in it, and its weight
    halves = map(((wide, 2.0, 1.0, 1.0e-5, 1), (narrow, 1.0, -0.5, 1.0e-4, 2))) do (section, length, height, roughness, i)
        diameter, rho = 4 * section.area / section.perimeter, value(sys.pipe.rho[i])
        Re = 0.2 * diameter / (section.area * value(sys.pipe.mu[i]))
        (TRANSFORM.Fluid.friction_factor(Re, roughness / diameter) * length / diameter * (0.2 / section.area)^2 / 2rho, rho * 9.80665 * height)
    end
    @test value(sys.pipe.p[1]) - 2.0e5 - sum(last, halves) ≈ sum(first, halves) rtol = 0.1 # the friction factor is that of one pipe in place of two
    # Energy: what the water takes up is heat and height
    @test 0.2 * (value(sys.pipe.h[2]) - enthalpy(water, value(sys.pipe.p[1]), 300.0) + 9.80665 * 0.5) ≈ value(sys.pipe.Q_flow[1]) rtol = 1.0e-4
end

@testset "a shell with baffles" begin
    sizes = (; tube_diameter = 0.025, hole_diameter = 0.026, across = 0.032, along = 0.0277)
    # BaffledShell_Losses: other ends, tight holes with a narrow row, tubes in line; loss and coefficient at 5, 3 and 8 kg/s times s
    shells = (
        BaffledShell(;
            sizes..., diameter = 0.31, baffle_diameter = 0.307, cut = 0.076, n_baffles = 4, spacing = 0.184, spacing_a = 1.25 * 0.184, spacing_b = 1.6 * 0.184, n_tubes = 66, n_window = 25, bundle_diameter = 0.285,
            gap = 0.0125, n_gaps = 8, n_rows = 5, n_rows_end = 7.5, n_rows_window = 2.5, n_strips = 1, nozzle_a = 0.2, nozzle_b = 0.15
        ),
        BaffledShell(
            diameter = 0.2002, baffle_diameter = 0.2002, cut = 0.05, n_baffles = 9, spacing = 0.048, spacing_a = 0.067, tube_diameter = 0.012, hole_diameter = 0.01224, across = 0.018, along = 0.0115, n_tubes = 85, n_window = 22,
            bundle_diameter = 0.177, gap = 0.0131, n_gaps = 9, n_rows = 7, n_rows_end = 9, n_rows_window = 2, nozzle_a = 0
        ),
        BaffledShell(
            diameter = 0.4, baffle_diameter = 0.396, cut = 0.1, n_baffles = 5, spacing = 0.2, spacing_a = 0.24, staggered = false, tube_diameter = 0.02, hole_diameter = 0.0205, across = 0.03, along = 0.028, n_tubes = 96, n_window = 36,
            bundle_diameter = 0.36, gap = 0.025, n_gaps = 11, n_rows = 7, n_rows_end = 10, n_rows_window = 1, nozzle_a = 0.12
        ),
    )
    for (time, losses, alpha) in (
            (0.0, (-1347.99316, -14767.4033, -1315.75916), 4045.67725), (0.5, (-25.2456989, -268.65799, -20.7515049), 1009.18103),
            (0.9, (-0.0182151608, -0.155706912, -0.00861561857), 80.7827682), (2.0, (1301.42078, 14211.1816, 1289.9646), 3206.82983),
        )
        rho, mu, mu_wall, s = 976 - 10time, 0.38e-3 * (1 + 0.2time), 0.6e-3 * (1 - 0.1time), (time - 1)^3
        for (shell, m_flow, dp) in zip(shells, (5s, 3s, 8s), losses)
            @test baffled_shell_loss(shell, m_flow, rho, mu, mu_wall) ≈ dp rtol = (time == 0.9 ? 1.0e-5 : 1.0e-6)
        end
        half = π / 2 * 0.025
        @test baffled_shell_nusselt(shells[1], 5 * abs(s) * half / (0.31 * 0.184 * mu), 2.4, 4.0) * 0.66 / half ≈ alpha rtol = (time == 0.9 ? 1.0e-5 : 1.0e-6)
    end
    # BaffledShell_Volumes: in an exchanger, with a flow of 16 kg/s that turns back. Loss and coefficient do not depend on the number of volumes
    baffles = BaffledShell(;
        sizes..., diameter = 0.597, baffle_diameter = 0.59, cut = 0.1345, n_baffles = 8, spacing = 0.25, spacing_a = 0.315, n_tubes = 258, n_window = 82, bundle_diameter = 0.56, gap = 0.029,
        n_gaps = 16, n_rows = 11, n_rows_end = 15.5, n_rows_window = 4.5, nozzle_a = 0.21, nozzle_b = 0.17
    )
    medium = LinearLiquid(rho_ref = 995.586, cp = 4184.0, mu = 1.0e-3, lambda = 0.598, kappa_T = 1.0e-9)
    for n in (1, 4)
        @named hx = HeatExchanger(;
            n, n_tubes = 258,
            tube = (; medium, geometry = StraightPipe(diameter = 0.021, length = 2.38), material = SS316(), thickness = 0.002, heat_transfer = ConstantCoefficient(3000.0), start = FixedStart(p = 2.0e5, T = 300.0)),
            shell = (; medium, geometry = Shell(diameter = 0.597, length = 2.38), friction = baffles, heat_transfer = baffles, start = FixedStart(p = 2.0e5, T = 330.0)),
        )
        @named tube_in = MassFlowSource(; medium, m_flow = 30.0, T = 300.0)
        @named tube_out = PressureBoundary(; medium, p = 2.0e5, T = 300.0)
        @named shell_in = MassFlowSource(; medium, m_flow = 16 * cos(π * t / 100), T = 330.0)
        @named shell_out = PressureBoundary(; medium, p = 2.0e5, T = 330.0)
        eqs = [connect(tube_in.port, hx.port_a_tube), connect(hx.port_b_tube, tube_out.port), connect(shell_in.port, hx.port_a_shell), connect(hx.port_b_shell, shell_out.port)]
        sys, sol = simulate(System(eqs, t, [], []; systems = [tube_in, tube_out, shell_in, shell_out, hx], name = :m), 100.0; tol = 1.0e-6)
        for (time, dp, alpha) in ((30.0, 1239.68127, 1871.33398), (70.0, -1259.07886, 1871.33398), (100.0, -3451.84253, 2648.24292))
            @test sol(time; idxs = sys.hx.port_a_shell.p - sys.hx.port_b_shell.p) ≈ dp rtol = 1.0e-3
            @test sol(time; idxs = sys.hx.shell.alpha[1]) ≈ alpha rtol = 1.0e-3
        end
    end
end

@testset "a wye that divides and joins, as in Dymola" begin
    # Tees_Losses: 50°, 40 and 30 mm; water of 300 K from the straight leg and of 360 K from the branch
    losses = TeeLosses(diameter = 0.04, branch = 0.03, angle = deg2rad(50))
    @named wye = MixingVolume(; medium = water, n = 3, V = 1.0e-5, losses, start = FixedStart(p = 2.0e6, T = 300.0))
    @named bend = Fitting(; medium = water, loss = FixedLoss(0.5; diameter = 0.04)) # so that the volume may set the pressure
    @named sink = PressureBoundary(; medium = water, p = 2.0e6, T = 300.0)
    @named run = MassFlowSource(; medium = water, m_flow = -3 + 5t, T = 300.0)
    @named branch = MassFlowSource(; medium = water, m_flow = -1 + 1.5t, T = 360.0)
    sys, sol = simulate(System([connect(sink.port, bend.port_a), connect(bend.port_b, wye.port_1), connect(run.port, wye.port_2), connect(branch.port, wye.port_3)], t, [], []; systems = [wye, bend, sink, run, branch], name = :m), 1.5; tol = 1.0e-7)
    for (time, straight, side, T) in ((0.1, -225.93689, 1883.35925, 300.0), (0.3, -89.0031281, 687.635132, 300.0), (1.0, -536.731018, 350.127594, 312.011))
        @test sol(time; idxs = sys.wye.port_1.p - sys.wye.port_2.p) ≈ straight rtol = 2.0e-3
        @test sol(time; idxs = sys.wye.port_1.p - sys.wye.port_3.p) ≈ side rtol = 2.0e-3
        @test sol(time; idxs = sys.wye.T) ≈ T atol = 0.03
    end
end
