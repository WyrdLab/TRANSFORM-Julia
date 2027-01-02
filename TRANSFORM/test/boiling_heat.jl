include("setup.jl")
using TRANSFORM.Media: Media
using TRANSFORM.HeatAndMassTransfer: chen_parts

# Each number on its own: `≈` between arrays compares their lengths, in which the small numbers have no weight
close(a, b; options...) = all(isapprox.(a, b; options...))
# The expected numbers of Dymola are the records of TRANSFORM-UnitTests, at the times given.

# Water as in Modelica.Media, which has an older formula for the conductivity (IAPS 1985, for industrial use). With it the
# correlations can be compared closely; with ours film boiling differs by up to 5 %.
struct ModelicaWater <: AbstractMedium end
function modelica_conductivity(T, rho)
    T, r = T / 647.25, rho / 317.7
    dT = abs(T - 1) + 0.00308976
    Q = 2 + 0.0822994 / dT^0.6
    S = T >= 1 ? 1 / dT : 10.0932 / dT^0.6
    return sqrt(T) * evalpoly(T, (0.0102811, 0.0299621, 0.0156146, -0.00422464)) - 0.39707 + 0.400302r +
        1.06exp(-0.171587 * (r + 2.39219)^2) + (0.0701309 / T^10 + 0.011852) * r^1.8 * exp(0.642857 * (1 - r^2.8)) +
        0.00169937S * r^Q * exp(Q / (1 + Q) * (1 - r^(1 + Q))) - 1.02exp(-4.11717T^1.5 - 6.17937 / r^5)
end
function Media.fluid_state(::ModelicaWater, p::PlainReal, h::PlainReal)
    s = fluid_state(Water(), p, h)
    return FluidState(s.T, s.rho, s.rho_p, s.rho_h, s.cp, s.mu, isnan(s.cp) ? s.lambda : modelica_conductivity(s.T, s.rho))
end
Media.enthalpy(::ModelicaWater, p::PlainReal, T::PlainReal) = enthalpy(Water(), p, T)
Media.saturation_pressure(::ModelicaWater, T::PlainReal) = saturation_pressure(Water(), T)
function Media.saturation_state(::ModelicaWater, p::PlainReal)
    s = saturation_state(Water(), p)
    return merge(s, (; lambda_l = modelica_conductivity(s.T, s.rho_l), lambda_v = modelica_conductivity(s.T, s.rho_v)))
end

mixture(s, x) = (1 - x) * s.h_l + x * s.h_v
coefficient(p, h, G, D, T_wall; medium = Water(), ends = ((p, h), (p, h)), q_dryout = 5.0e5, dx_dryout = 0.1, critical_flux = Inf) =
    TRANSFORM.Fluid.boiling_tube_coefficient(medium, [p, h, G, D, T_wall, ends[1]..., ends[2]..., 4.36, q_dryout, dx_dryout, critical_flux])

@testset "correlations, as in Dymola" begin
    # Chen_Boiling: quality 0 to 0.95, and the same with the wall too cold to boil
    chen = (; rho_l = 740.0, mu_l = 91.0e-6, lambda_l = 0.57, cp_l = 5400.0, sigma = 0.0176, rho_v = 36.5, mu_v = 19.0e-6, h_l = 0.0, h_v = 1.505e6)
    for (time, F, S, alpha, alpha_cold) in (
            (0.0, 0.999988794, 0.287721723, 36262.8555, 12845.5459), (0.1, 1.8439697, 0.156482622, 34604.9844, 21869.0586),
            (0.6, 7.87898636, 0.0503097177, 55617.8125, 51523.168), (1.0, 50.4792938, 0.0416157246, 62413.5078, 59026.457),
        )
        parts = chen_parts(chen, 0.012, 1000, 0.95time, 10, 1.0e6)
        @test close([parts.F, parts.S, parts.alpha], [F, S, alpha]; rtol = 1.0e-7)
        @test chen_boiling(chen, 0.012, -1000, 0.95time, -5, -5.0e5) ≈ alpha_cold rtol = 1.0e-7
    end
    # Condensation_Tube
    low, high = (; mu_l = 1.502e-4, lambda_l = 0.673, cp_l = 4405.0), (; mu_l = 6.83e-5, lambda_l = 0.458, cp_l = 8950.0)
    for (time, expected...) in (
            (0.0, 2142.54468, 10700.7021, 300.0, 210.0, 9000.0), (0.3, 10926.0928, 24818.7793, 1337.06543, 750.0, 8478.60254),
            (0.5, 16202.5908, 32727.127, 7962.93457, 1457.14282, 4650.0), (1.0, 21589.998, 38503.4766, 9000.0, 2788.23535, 300.0),
        )
        x, T = -0.1 + 1.2time, 453
        @test close(
            [
                shah_condensation(low, 0.02, -150, x, 10.0e5 / 220.64e5), shah_condensation(high, 0.01, 600, x, 155.0e5 / 220.64e5),
                condensing_wall(300, 9000, 200, T, T, T + 1 - 5time, 0.05), condensing_wall(210, 9000, 200, T + 60, T, T + 5 - 30time, 0.05),
                condensing_wall(300, 9000, 200, T, T, T - 10, 0.95 + 0.06time),
            ], [expected...]; rtol = 1.0e-6
        )
    end
    # FilmBoiling_GroeneveldDelorme: wall temperature at three pressures, quality, and flow that stops at 0.5 and turns around
    function film(p, G, x, dT)
        s = saturation_state(ModelicaWater(), p)
        return groeneveld_delorme_film(ModelicaWater(), s, p, 0.01, G, x, s.T + dT)
    end
    for (time, expected...) in (
            (0.0, 555.001587, 3250.62476, 10176.6709, 459.974091, 2092.54248, 4816.73828),
            (0.25, 360.72934, 2169.39624, 5122.36426, 990.437378, 937.703308, 4816.73828),
            (0.75, 482.006165, 2040.36169, 3898.49731, 2950.11938, 937.703308, 3041.7312),
            (1.0, 542.451477, 2057.33105, 3793.70312, 4341.51025, 2092.54248, 2557.59131),
        )
        dT = 20 + 480time
        @test close(
            [
                film(5.0e5, 300, 0.8, dT), film(7.0e6, 1000, 0.6, dT), film(1.6e7, 2000, 0.3, dT), film(7.0e6, 1000, -0.1 + 1.2time, 200),
                film(7.0e6, 1000 - 2000time, 0.6, 200), film(7.0e6, 1000, 0.6, -50 + 100time),
            ], [expected...]; rtol = 1.0e-3
        )
    end
    @test 0 <= film(7.0e6, 0, 0.6, 200) < 1.0e-3
end

@testset "quality at dryout, against measured points" begin
    # DryoutQuality_Konkov: 20 points drawn from 7949 measured ones
    D = [0.00776, 0.00811, 0.01, 0.008, 0.00811, 0.0152, 0.00803, 0.0151, 0.0082, 0.00578, 0.0082, 0.00801, 0.01001, 0.00787, 0.0108, 0.01001, 0.0146, 0.00801, 0.01075, 0.00801]
    p = 1.0e5 * [20.4, 30.1, 32.07, 49, 50.2, 50.21, 68.6, 68.6, 98, 98, 117.6, 137.3, 140, 147.1, 147.1, 156.9, 156.9, 176.5, 176.5, 176.5]
    G = [473, 3017.3, 345, 999, 2008.2, 3030, 990, 517, 1010, 2118, 2799, 500, 2808, 1508, 995, 1539, 830, 501, 992, 2000]
    x = [0.913, 0.374, 0.858, 0.784, 0.525, 0.643, 0.795, 0.88, 0.636, 0.365, 0.307, 0.521, 0.228, 0.336, 0.372, 0.296, 0.363, 0.567, 0.43, 0.249]
    error = min.(0.9, konkov_dryout_quality.(p, G, D, 5.0e5)) .- x
    @test sum(error) / 20 ≈ -0.0269430336 rtol = 1.0e-6 # Dymola
    @test sqrt(sum(abs2, error) / 20) < 0.1
end

@testset "the coefficient of a tube" begin
    p = 7.0e6
    s = saturation_state(ModelicaWater(), p)
    # Chen_Boiling, with the wall 10 K above saturation and no dryout before 0.9
    for (time, alpha) in ((0.0, 37833.7305), (0.05, 35428.9844), (0.3, 43745.0781), (0.6, 55741.6523))
        @test coefficient(p, mixture(s, 0.95time), 1000, 0.012, s.T + 10; medium = ModelicaWater(), q_dryout = 1, dx_dryout = 0.02) ≈ alpha rtol = 3.0e-4
    end
    # Condensation_Tube, with the wall 12 K below saturation
    for (time, alpha) in ((0.0, 30062.5762), (0.3, 27032.248), (0.8, 15985.7012), (1.0, 9195.42578))
        @test coefficient(p, mixture(s, 0.95 - 0.9time), 400, 0.015, s.T - 12; medium = ModelicaWater()) ≈ alpha rtol = 1.0e-4
    end
    # One phase
    for (p, h) in ((7.0e6, 1.0e6), (7.0e6, 3.4e6), (25.0e6, 1.0e6), (25.0e6, 3.4e6))
        f = fluid_state(Water(), p, h)
        @test coefficient(p, h, 500, 0.012, f.T + 5) ≈ f.lambda / 0.012 * TRANSFORM.nusselt_two_region(500 * 0.012 / f.mu, f.mu * f.cp / f.lambda, 4.36)
    end
    # Drops are left in the steam if either end of the pipe is wet, each end at its own pressure
    wet, dry = (7.0e6, 1.2e6), (7.0e6, 3.0e6)
    h = mixture(s, 1.05)
    after(ends) = coefficient(p, h, 1000, 0.012, 800.0; ends)
    @test after((wet, dry)) == after((dry, wet)) == after((wet, wet)) < 0.8 * after((dry, dry))
    @test after(((15.0e6, 2.62e6), dry)) == after((dry, dry)) # 2.62 MJ/kg is dry at 15 MPa, but not at 7 MPa
    @test after(((16.6e6, 1.0e6), dry)) == after((wet, dry)) # liquid where nothing boils
    # Without flow only nucleate boiling is left, by hand from Forster and Zuber, or else conduction
    w = saturation_state(Water(), 1.0e5)
    dp = saturation_pressure(w.T + 1) - 1.0e5
    pool = 0.00122 * w.lambda_l^0.79 * w.cp_l^0.45 * w.rho_l^0.49 / (w.sigma^0.5 * w.mu_l^0.29 * (w.h_v - w.h_l)^0.24 * w.rho_v^0.24) * dp^0.75
    @test coefficient(1.0e5, mixture(w, 0.5), 0, 0.012, w.T + 1) ≈ pool rtol = 1.0e-3
    w = saturation_state(Water(), 1.0e3)
    @test coefficient(1.0e3, mixture(w, 0.8), 0, 0.012, w.T - 3) ≈ 4.36 * w.lambda_l / 0.012
    # A wider change to the dry wall lowers the coefficient before dryout
    @test coefficient(p, mixture(s, 0.5), 1000, 0.012, 600.0; dx_dryout = 0.3) < 0.9 * coefficient(p, mixture(s, 0.5), 1000, 0.012, 600.0)
    @test_throws ArgumentError BoilingTube(dx_dryout = 0)
    @test isnan(coefficient(p, h, 1000, 0.012, 600.0; dx_dryout = 1))
    # Slow flow, Re = 0.25: the value of TRANSFORM's equations
    w = saturation_state(Water(), 1.0e3)
    @test coefficient(1.0e3, mixture(w, 0.7), 0.1, 0.012, w.T + 1) ≈ 256.61 rtol = 1.0e-4
    # Liquid, boiling, dried out and steam follow without a jump, and there is always a number. Each steep place is halved until
    # only a jump would be left.
    function jump(f, a, b)
        fa, fb = f(a), f(b)
        for _ in 1:22
            m = (a + b) / 2
            fm = f(m)
            abs(fm - fa) > abs(fb - fm) ? ((b, fb) = (m, fm)) : ((a, fa) = (m, fm))
        end
        return abs(fb - fa) / max(fa, fb)
    end
    function largest_jump(f, xs)
        values = f.(xs)
        @assert all(isfinite, values) && all(>(0), values)
        return maximum(i -> isapprox(values[i], values[i + 1]; rtol = 0.05) ? 0.0 : jump(f, xs[i], xs[i + 1]), 1:(length(xs) - 1))
    end
    for p in (1.0e5, 7.0e6, 16.5e6), G in (0, 1, 1000), hs_end in ((1.0e5, 3.0e6), (2.9e6, 3.5e6))
        ends = map(h -> (p, h), hs_end)
        s = saturation_state(Water(), p)
        for dT in (-50, 0, 20, 300)
            hs = [range(1.0e5, 3.6e6, 200); s.h_l; s.h_v]
            @test largest_jump(h -> coefficient(p, h, G, 0.012, s.T + dT; ends), sort(hs)) < 1.0e-4
        end
        for x in (-0.01, 0, 0.5, 0.97, 1, 1.1)
            @test largest_jump(T_wall -> coefficient(p, mixture(s, x), G, 0.012, T_wall; ends), range(s.T - 60, s.T + 500, 200)) < 1.0e-4
        end
    end
end

@testset "steam that enters dry above the known boiling line stays dry" begin
    at_outlet(p_first) = coefficient(1.0e7, 2.8e6, 1000, 0.012, 800.0; ends = ((p_first, 2.59e6), (1.0e7, 2.8e6)))
    @test at_outlet(16529165.0) ≈ at_outlet(16529164.0) rtol = 1.0e-3
    # And below the lowest boiling pressure
    low(p_last) = coefficient(1.0e3, 2.7e6, 0.1, 0.012, 450.0; ends = ((1.0e3, 2.7e6), (p_last, 2.8e6)))
    @test low(611.0) ≈ low(612.0) rtol = 1.0e-3
end

@testset "derivatives of the coefficient" begin
    for p in (1.0e5, 7.0e6, 16.5e6), G in (0, 1.0e-3, 1000), x in (-0.5, -0.04, -0.01, 0, 0.5, 0.9, 1, 1.1, 1.3)
        s = saturation_state(Water(), p)
        h = max(1.0e5, mixture(s, x))
        for T_wall in s.T .+ (-20, -2, -1.0e-9, 0, 1.0e-9, 1, 300)
            slopes = Media.ForwardDiff.gradient(v -> coefficient(v[1], v[2], v[3], 0.012, v[4]; ends = ((p, h), (p, h))), [p, h, G, T_wall])
            @test all(isfinite, slopes)
        end
    end
    v = [7.0e6, 2.5e6, 1000.0, 650.0]
    f(v) = coefficient(v[1], v[2], v[3], 0.012, v[4]; ends = ((7.0e6, 1.0e6), (7.0e6, 2.5e6)))
    steps = [(w = zeros(4); w[i] = 1.0e-5 * v[i]; w) for i in 1:4]
    @test close(Media.ForwardDiff.gradient(f, v), [(f(v + w) - f(v - w)) / 2sum(w) for w in steps]; rtol = 1.0e-4)
end

function heated(; n, h, m_flow, Q_flow, start, geometry = StraightPipe(diameter = 0.03, length = 20.0), heat_transfer = BoilingTube())
    @named source = MassFlowSource(; medium = Water(), m_flow, h)
    @named pipe = GenericPipe(; medium = Water(), geometry, n, heat_transfer, start)
    @named sink = PressureBoundary(; medium = Water(), p = 7.0e6, h)
    @named heat = FixedHeatFlow(; Q_flow = Q_flow / n, n)
    @named m = System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(heat.port, pipe.heat_port)], t, [], []; systems = [source, pipe, sink, heat])
    return m
end

@testset "liquid to steam and steam to liquid, as in Dymola" begin
    # Boiling_WaterFromTables: the outlet, the wall in the middle and at the end, and the mass. Its medium has the same
    # conductivity as ours and IAPWS-95 for the rest, which is the other formulation of the same water.
    ramp = min(1, t / 50)
    sys, sol = simulate(heated(; n = 10, h = 1.0e6, m_flow = 1.0, Q_flow = 2.1e6 * ramp, start = FixedStart(p = 7.0e6, h = 1.0e6)), 200.0; tol = 1.0e-7)
    mass = sum(sys.pipe.rho[i] for i in 1:10) * pi / 4 * 0.03^2 * 2
    for (time, expected...) in (
            (10.0, 542.314331, 550.101379, 557.433838, 11.1334057), (50.0, 626.994812, 589.30365, 837.276184, 2.19936156),
            (200.0, 651.737793, 594.417664, 877.042053, 2.15433359),
        )
        now = sol(time; idxs = [sys.pipe.T[10], sys.pipe.heat_port.T[5], sys.pipe.heat_port.T[10], mass])
        @test now[1:3] ≈ [expected[1:3]...] atol = 0.08
        @test now[4] ≈ expected[4] rtol = 1.0e-3
    end
    # By hand: the heat goes into the water
    @test final(sol, sys.pipe.h[10]) ≈ 3.1e6 rtol = 1.0e-7

    sys, sol = simulate(heated(; n = 10, h = 3.0e6, m_flow = 1.0, Q_flow = -2.1e6 * ramp, start = FixedStart(p = 7.0e6, h = 3.0e6)), 200.0; tol = 1.0e-7)
    for (time, expected...) in ((10.0, 559.123779, 557.852478), (30.0, 559.035828, 550.008972), (50.0, 497.177612, 538.393982), (200.0, 483.277374, 538.411316))
        @test sol(time; idxs = [sys.pipe.T[10], sys.pipe.heat_port.T[5]]) ≈ [expected...] atol = 0.1
    end
end

@testset "condensing in a wall that cools down, as in Dymola" begin
    # Condensing_ConstantInputs: upward flow; the outlet flow over the inlet flow, and the wall in volumes 2, 3, 5, 8 and 10.
    # The first 20 s differ: TRANSFORM weighs the fluid at the outlet with the density upstream, so that there cold water
    # falls in from the boundary at the start, with 7 times the inlet flow.
    n, D, L = 10, 0.01, 8.0
    m_flow = 300 * pi / 4 * D^2
    @named source = MassFlowSource(; medium = ModelicaWater(), m_flow, T = 700.0)
    @named sink = PressureBoundary(; medium = ModelicaWater(), p = 7.0e6, T = 540.0)
    @named pipe = GenericPipe(;
        medium = ModelicaWater(), geometry = StraightPipe(diameter = D, length = L, height = L), n, heat_transfer = BoilingTube(),
        friction = WallFriction(properties = :mean), start = FixedStart(p = range(7.07e6, 7.0e6, n), T = range(700.0, 701.0, n))
    )
    @named wall = HeatCapacitor(; C = 8000 * 500 * pi * (0.006^2 - 0.005^2) * L / n, start = FixedStart(T = 710.0), n)
    @named cooling = FixedHeatFlow(; Q_flow = -2.0e5 * min(1, max(0, (t - 20) / 100)) * pi * D * L / n, n)
    eqs = [connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(wall.port, pipe.heat_port, cooling.port)]
    @named m = System(eqs, t, [], []; systems = [source, sink, pipe, wall, cooling])
    sys, sol = simulate(m, 200.0; tol = 1.0e-7)
    for (time, outlet, walls...) in (
            (40.0, 0.993034959, 659.556396, 651.62738, 639.176514, 627.151489, 622.352112),
            (60.0, 0.989472628, 605.955627, 585.185913, 557.489014, 555.934692, 555.744751),
            (100.0, 0.948197961, 554.965332, 552.908325, 552.471252, 550.136169, 546.082275),
            (120.0, 0.843344986, 551.753845, 551.408447, 549.991333, 542.86322, 500.239655),
            (200.0, 1.0, 551.703796, 551.407166, 549.965271, 542.465759, 483.636658),
        )
        @test sol(time; idxs = sys.pipe.m_flow[n + 1]) / m_flow ≈ outlet atol = 5.0e-4
        @test sol(time; idxs = [sys.wall.T[i] for i in (2, 3, 5, 8, 10)]) ≈ [walls...] atol = 0.06
    end
end

@testset "flow that stops and turns around in a heated pipe" begin
    for n in (1, 4)
        # From 1 to -1 kg/s in 40 s; the fluid at the closed middle of that boils
        flow(last) = 1 + (last - 1) * min(1, max(0, (t - 20) / 40))
        start = FixedStart(p = 7.0e6, h = 1.2e6)
        sys, sol = simulate(heated(; n, h = 1.2e6, m_flow = flow(-1), Q_flow = 1.2e5, start), 150.0; tol = 1.0e-6)
        @test maximum(sol[sys.pipe.h[1]]) > 1.5e6
        @test final(sol, sys.pipe.h[1]) ≈ 1.32e6 rtol = 1.0e-5 # by hand, as all heat leaves at the other end now
        # The wall then is as hot as the heat flux over Chen's coefficient says
        w = saturation_state(Water(), final(sol, sys.pipe.p[1]))
        x, dT = (1.32e6 - w.h_l) / (w.h_v - w.h_l), final(sol, sys.pipe.heat_port.T[1]) - w.T
        alpha = chen_boiling(w, 0.03, 1 / (pi / 4 * 0.03^2), x, dT, saturation_pressure(w.T + dT) - saturation_pressure(w.T))
        @test alpha * dT ≈ 1.2e5 / (pi * 0.03 * 20) rtol = 1.0e-3
        # Stopped at 60 s, and not dry yet at 62 s
        sys, sol = simulate(heated(; n, h = 1.2e6, m_flow = flow(0), Q_flow = 1.2e5, start), 62.0; tol = 1.0e-6)
        @test final(sol, sys.pipe.m_flow[1]) == 0
        @test final(sol, sys.pipe.m_flow[n + 1]) > 0 # steam expands
    end
end

@testset "the numbers of the option are parameters" begin
    m = heated(; n = 2, h = 2.0e6, m_flow = 1.0, Q_flow = 2.0e5, start = FixedStart(p = 7.0e6, h = 2.0e6))
    at_start(changes) = begin
        sys, sol = simulate(m, 0.01; tol = 1.0e-6, changes = [getproperty(mtkcompile(m).pipe.heat_transfer, k) => v for (k, v) in pairs(changes)])
        G = (sol[sys.pipe.m_flow[1]] + sol[sys.pipe.m_flow[2]])[end] / 2 / (pi / 4 * 0.03^2)
        (sol[sys.pipe.alpha[1]][end], coefficient(final(sol, sys.pipe.p[1]), final(sol, sys.pipe.h[1]), G, 0.03, final(sol, sys.pipe.heat_port.T[1]); changes...))
    end
    for changes in ((;), (; q_dryout = 5.0e6), (; dx_dryout = 0.3))
        in_pipe, alone = at_start(changes)
        @test in_pipe ≈ alone rtol = 1.0e-6
    end
    @test at_start((; q_dryout = 5.0e6))[1] < 0.99 * at_start((;))[1]
    @test at_start((; dx_dryout = 0.3))[1] < 0.99 * at_start((;))[1]
end

@testset "critical heat flux" begin
    # A tube with subcooled and with boiling water, whose wall gets more and more heat: it gets hot when the heat flux passes the value of the table
    p, G, diameter = 7.0e6, 2000.0, 0.012
    s = saturation_state(Water(), p)
    for (x, factor) in ((-0.01, 1.0), (0.1, 1.0), (0.1, 0.6), (0.1, Inf))
        h, T_fluid = mixture(s, x), fluid_state(Water(), p, mixture(s, x)).T
        most = (isfinite(factor) ? factor : 1.0) * groeneveld_critical_flux(p, G, x)
        # 1 m² of a thin wall and the fluid beside it
        @variables T_wall(t) = T_fluid + 1
        @named m = System([20.0 * D(T_wall) ~ most * (0.5 + t / 10) - TRANSFORM.Fluid.boiling_tube_coefficient(Water(), [p, h, G, diameter, T_wall, p, h, p, h, 4.36, 5.0e5, 0.1, factor]) * (T_wall - T_fluid)], t)
        sys, sol = simulate(m, 10.0; tol = 1.0e-7)
        hot = findfirst(>(s.T + 100), sol[sys.T_wall])
        if isinf(factor)
            @test hot === nothing
        else
            @test 0.5 + sol.t[hot] / 10 ≈ 1 atol = 0.05
            @test sol[sys.T_wall][end] > s.T + 300
        end
        # Steam over the wall: less heat than before at any temperature above that of the change
        @test coefficient(p, h, G, diameter, s.T + 200; critical_flux = factor) <= coefficient(p, h, G, diameter, s.T + 200)
        @test coefficient(p, h, G, diameter, s.T + 1; critical_flux = factor) == coefficient(p, h, G, diameter, s.T + 1)
    end
    # CriticalHeatFlux_EachSurface: it boils on, far beyond the quality at which the film would dry out without the table
    for (x, alpha) in ((0.7, 105274), (0.8, 107972))
        @test coefficient(p, mixture(s, x), G, 0.008, s.T + 1.2; critical_flux = 1.0) ≈ alpha rtol = 0.01
    end
    # Twice the critical flux at half a kelvin above boiling: steam lies on the wall all the same
    @test coefficient(p, mixture(s, 0.9), 4000.0, 0.008, s.T + 0.5; critical_flux = 1.0) ≈ groeneveld_delorme_film(Water(), s, p, 0.008, 4000.0, 0.9, s.T + 0.5) rtol = 1.0e-6
    @test groeneveld_critical_flux(7.0e6, 2000, 0.1) ≈ 4.02e6 # as printed in the table
    # No jump where the wall gets warmer than boiling, in a fast and cold flow
    @test coefficient(p, mixture(s, -0.2), 8000.0, 0.008, s.T + 1.0e-6; critical_flux = 0.25) ≈ coefficient(p, mixture(s, -0.2), 8000.0, 0.008, s.T; critical_flux = 0.25) rtol = 1.0e-3
    # Around the end of the water the coefficient changes without a jump, whether the wall boils or not
    for above in (1.2, 30.0)
        alphas = [coefficient(p, mixture(s, x), G, 0.008, s.T + above; critical_flux = 1.0) for x in 0.9:0.0005:1.05]
        @test maximum(abs, diff(alphas)) < 0.1 * maximum(alphas)
    end
    @test_nowarn BoilingTube(critical_flux = 1)
end
