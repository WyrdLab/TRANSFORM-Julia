# Vessels with water and steam, against balances by hand and Dymola's results of TRANSFORMTest.Fluid.Volumes
include("setup.jl")
using TRANSFORM.Fluid: surface_condensing, surface_heat, evaporating, condensing, at_level

water = Water()
boiling(p) = saturation_state(water, p)
mixture(p, x) = (1 - x) * boiling(p).h_l + x * boiling(p).h_v
# A vessel with a source at some of its ports, each with a flow and an enthalpy; `heat` at heat ports
function filled_by(vessel, t_end; medium = water, tol = 1.0e-7, tstops = Float64[], heat = (;), flows...)
    sources = [MassFlowSource(; name = Symbol(:from_, place), medium, m_flow = flow[1], h = flow[2], C = length(flow) > 2 ? flow[3] : 0) for (place, flow) in pairs(flows)]
    heaters = [FixedHeatFlow(; name = Symbol(:into_, place), Q_flow) for (place, Q_flow) in pairs(heat)]
    eqs = [
        [connect(source.port, getproperty(vessel, Symbol(:port_, place))) for (source, place) in zip(sources, keys(flows))]
        [connect(heater.port, getproperty(vessel, place)) for (heater, place) in zip(heaters, keys(heat))]
    ]
    sys = mtkcompile(System(Equation[eqs...], t, [], []; systems = [vessel; sources; heaters], name = :m))
    sol = solve(ODEProblem(sys, [], (0.0, t_end)), FBDF(); reltol = tol, abstol = tol, tstops)
    @test sol.retcode == ReturnCode.Success
    return getproperty(sys, nameof(vessel)), sol
end

@testset "water and steam at one temperature" begin
    # Vessels_VaporMass and Vessels_TubeVolume, where tubes take room from the steam. Mass and energy by hand
    tubes = 100π * 0.0225^2 * 1.2
    for (shape, level_start, p_start, feed, drain, results) in (
            (UprightCylinder(diameter = 2, height = 10), 0.2, 2.0e5, (1.0, 2.9e6), (-0.5, 5.0e5), (50.0 => (0.202391401, 3.89009094e5), 100.0 => (0.202362657, 6.18111706e5))),
            (UprightCylinder(diameter = 1, height = 2, V_inside = tubes), 0.8, 10.0e5, (0.0, 1.0e6), (-1.0, 1.0e6), (50.0 => ((π / 2 - tubes - 0.808454871) / (π / 4), 9.94598198e5), 100.0 => ((π / 2 - tubes - 0.865258276) / (π / 4), 9.88758469e5))),
        )
        @named vessel = EquilibriumVessel(; medium = water, shape, level_start, p_start)
        sys, sol = filled_by(vessel, 100.0; feed, drain)
        for (time, (level, p)) in results
            @test sol(time; idxs = sys.level) ≈ level rtol = 2.0e-4
            @test sol(time; idxs = sys.p) ≈ p rtol = 2.0e-4
        end
        V = vessel_volume(shape) - shape.V_inside
        @test sol(100.0; idxs = sys.m) - sol(0.0; idxs = sys.m) ≈ 100 * (feed[1] + drain[1]) rtol = 1.0e-5
        @test sol(0.0; idxs = sys.V_liquid) ≈ at_level(shape, level_start)[1]
        @test sol(0.0; idxs = sys.m) ≈ sol(0.0; idxs = sys.V_liquid) * boiling(p_start).rho_l + (V - sol(0.0; idxs = sys.V_liquid)) * boiling(p_start).rho_v
        # Boiling water leaves at the bottom, under the head of the water
        @test final(sol, sys.port_drain.h_outflow) ≈ boiling(final(sol, sys.p)).h_l
        @test final(sol, sys.port_drain.p - sys.p) ≈ 9.80665 * final(sol, sys.level) * boiling(final(sol, sys.p)).rho_l
        @test final(sol, sys.port_feed.h_outflow) ≈ boiling(final(sol, sys.p)).h_v
    end
    # Fills up and is then all liquid; dries out and is then all steam. Mass and volume are known
    small = UprightCylinder(diameter = 1, height = 1)
    @named vessel = EquilibriumVessel(medium = water, shape = small, level_start = 0.9, p_start = 1.0e5, heat_port = true)
    sys, sol = filled_by(vessel, 10.0; feed = (7.9, 4.0e5))
    @test final(sol, sys.level) ≈ 1 && final(sol, sys.x) == 0 && final(sol, sys.p) > 1.0e5
    @test final(sol, sys.rho) ≈ density(water, final(sol, sys.p), final(sol, sys.h))
    @named vessel = EquilibriumVessel(medium = water, shape = small, level_start = 0.01, p_start = 1.0e5, heat_port = true)
    sys, sol = filled_by(vessel, 100.0; drain = (-0.01, 4.0e5), heat = (heat_port = 2.0e5,))
    @test final(sol, sys.level) ≈ 0 atol = 1.0e-9
    @test final(sol, sys.port_drain.h_outflow) ≈ final(sol, sys.h)
    @test final(sol, sys.h) > boiling(final(sol, sys.p)).h_v
    # So is one that is only 5 mm high
    @named vessel = EquilibriumVessel(medium = water, shape = UprightCylinder(diameter = 0.1, height = 0.005), level_start = 1.0e-4, p_start = 1.0e5, heat_port = true)
    sys, sol = filled_by(vessel, 100.0; heat = (heat_port = 20.0,))
    @test final(sol, sys.x) == 1
    @test final(sol, sys.port_drain.h_outflow) ≈ final(sol, sys.h)
end

@testset "a pressurizer" begin
    # Pressurizer_Spray: cold, boiling and hot fluid sprayed into steam, and cold fluid into steam that is hotter than it must be
    shape = Drum(parts = [(:bottom, 2, 0), (:cylinder, 2, 1), (:top, 2, 0)])
    V = vessel_volume(shape)
    for (h, h_steam, p_50, p_100) in ((0.8e6, nothing, 6915489.0, 6893372.5), (2.0e6, nothing, 8588873.0, 8999537.0), (3.0e6, nothing, 11005180.0, 12065423.0), (0.8e6, 3.2e6, nothing, nothing))
        @named vessel = TwoRegionVessel(;
            medium = water, shape, level_start = liquid_level(shape, 0.6V), p_start = 70.0e5, start_steam = h_steam === nothing ? nothing : FixedStart(p = 70.0e5, h = h_steam), evaporation = 1, condensation = 1,
            ports = (surge = InLiquid(), spray = Spray(), steam = InSteam())
        )
        sys, sol = filled_by(vessel, 100.0; tstops = [10.0, 11.0, 60.0, 61.0], spray = (clamp(min(t - 10, 61 - t), 0, 1), h))
        p_50 === nothing || @test sol([50.0, 100.0]; idxs = sys.p).u ≈ [p_50, p_100] rtol = 1.0e-4
        h == 0.8e6 && h_steam === nothing && @test sol([50.0, 100.0]; idxs = sys.level).u ≈ [1.75085688, 1.75290811] rtol = 1.0e-5
        @test final(sol, sys.m_liquid + sys.m_steam) - sol(0.0; idxs = sys.m_liquid + sys.m_steam) ≈ 50 rtol = 1.0e-4
        U = sys.m_liquid * sys.h_liquid + sys.m_steam * sys.h_steam - sys.p * V
        @test final(sol, U) - sol(0.0; idxs = U) ≈ 50h rtol = 1.0e-4
    end
    # Pressurizer_WallStart: the wall is heated and warms water and steam
    shape = Drum(parts = [(:bottom, 2.2, 0), (:cylinder, 2.2, 1.5), (:top, 2.2, 0)])
    @named vessel = TwoRegionVessel(;
        medium = water, shape, level_start = liquid_level(shape, 0.4 * vessel_volume(shape)), p_start = 70.0e5, evaporation = 5, condensation = 5, ports = (surge = InLiquid(),), wall = (liquid = 400, steam = 150)
    )
    @named steel = HeatCapacitor(C = 500 * 7800 * 0.4, start = FixedStart(T = boiling(70.0e5).T))
    @named heater = FixedHeatFlow(Q_flow = 5.0e5)
    sys, sol = simulate(System([connect(vessel.wall, steel.port, heater.port)], t, [], []; systems = [vessel, steel, heater], name = :m), 400.0)
    for (time, p, T) in ((50.0, 70.3269958e5, 573.472107), (100.0, 71.1689987e5, 585.39624), (400.0, 80.2310562e5, 628.181213))
        @test sol(time; idxs = sys.vessel.p) ≈ p rtol = 2.0e-4
        @test sol(time; idxs = sys.steel.T[1]) ≈ T rtol = 2.0e-4
    end
end

@testset "a boiler drum" begin
    # BoilerDrum_DryRiserSteam: risers bring steam of other qualities than the separators give
    shape = UprightCylinder(diameter = 2, height = 4)
    for (m_flow, x, exponent, p) in ((5, 0.8 + 0.02 * t, 1, 96.5736618e5), (4, 0.4, 0.8, 78.8797379e5))
        @named drum = TwoRegionVessel(; medium = water, shape, level_start = 2, p_start = 70.0e5, ports = (riser = Riser(; exponent), steam = InSteam()))
        sys, sol = filled_by(drum, 15.0; riser = (m_flow, mixture(70.0e5, x)))
        @test final(sol, sys.p) ≈ p rtol = 2.0e-4
    end
    # BoilerDrum_TraceCondensation: steam condenses on colder water and takes its substance along; the sum stays
    medium = WithTraces(water; salt = 1.0)
    h_cold = boiling(70.0e5).h_l - 1.0e5
    @named drum = TwoRegionVessel(;
        medium, shape, level_start = 2, start_liquid = FixedStart(p = 70.0e5, h = h_cold, C = 0.5), start_steam = FixedStart(p = 70.0e5, h = boiling(70.0e5).h_v, C = 1), surface = SurfaceExchange(condensation = 0.05),
        ports = (riser = Riser(), steam = InSteam()), wall = (liquid = 200, steam = 200)
    )
    r_o = 1.05
    @named steel = HeatCapacitor(C = 8000 * 500 * (π * (r_o^2 - 1) * 4 + 2π * r_o^2 * 0.05), start = FixedStart(T = boiling(70.0e5).T))
    sys, sol = simulate(System([connect(drum.wall, steel.port)], t, [], []; systems = [drum, steel], name = :m), 200.0)
    drum = sys.drum
    @test sol(0.0; idxs = drum.m_surface) ≈ 3.0220108 rtol = 2.0e-3
    for (time, C, m) in ((50.0, 0.505592525, 0.148745432), (200.0, 0.506254494, 0.0215759762))
        @test sol(time; idxs = drum.C_liquid[1]) ≈ C rtol = 1.0e-4
        @test sol(time; idxs = drum.C_steam[1]) ≈ 1 rtol = 1.0e-5
        @test sol(time; idxs = drum.m_surface) ≈ m rtol = 0.01
    end
    salt = drum.m_liquid * drum.C_liquid[1] + drum.m_steam * drum.C_steam[1]
    @test final(sol, salt) ≈ sol(0.0; idxs = salt) rtol = 1.0e-5
    # Boiling at a given heat, in steady flow: the steam takes away what the heat makes, whatever the rates inside are
    for (evaporation, condensation, surface) in ((15, 15, SurfaceExchange()), (RisingBubbles(3.0e-4), FallingDrops(), KineticExchange(fraction = 1.0e-4, heat = 50)))
        @named drum = TwoRegionVessel(; medium = water, shape, level_start = 2, p_start = 70.0e5, ports = (feed = InLiquid(), steam = InSteam()), heat_ports = true, evaporation, condensation, surface)
        @named feed = MassFlowSource(medium = water, m_flow = 2, h = 1.0e6)
        @named turbine = PressureBoundary(medium = water, p = 70.0e5, h = 2.8e6)
        @named valve = Valve(medium = water, flow = LinearFlow(1.0e4))
        @named heater = FixedHeatFlow(Q_flow = 2 * (boiling(70.2e5).h_v - 1.0e6))
        eqs = [connect(feed.port, drum.port_feed), connect(drum.port_steam, valve.port_a), connect(valve.port_b, turbine.port), connect(heater.port, drum.heat_liquid)]
        sys, sol = simulate(System(eqs, t, [], []; systems = [drum, feed, turbine, valve, heater], name = :m), 3.0e4)
        @test final(sol, sys.valve.port_a.m_flow) ≈ 2 rtol = 1.0e-3
        @test final(sol, sys.drum.h_steam) ≈ boiling(70.2e5).h_v rtol = 1.0e-3
    end
end

@testset "what passes between water and steam" begin
    # PhaseInterface_GivenCoefficients
    for (T_l, area, given, kinetic) in ((430.0, 1.5, 0.135, 14.9242487), (480.0, 3.0, -0.18, -128.601624))
        r = (; medium = water, p = 8.0e5, T_l, T_v = 460.0, area, sat = boiling(8.0e5))
        law = SurfaceExchange(condensation = 0.003, heat = 140, at_boiling_point = false)
        @test surface_condensing(law, r) ≈ given
        @test surface_heat(law, r) ≈ given * 140 / 0.003
        @test surface_condensing(SurfaceExchange(condensation = 0.003), r) ≈ 0.003 * area * (443.564 - T_l) rtol = 1.0e-4
        @test surface_heat(SurfaceExchange(heat = 140), r) ≈ 140 * area * (460 - 443.564) rtol = 1.0e-4
        @test surface_condensing(KineticExchange(fraction = 0.05), r) ≈ kinetic rtol = 1.0e-4
    end
    # Bubbles of 0.1 mm in water with 10 % and with 80 % of steam in its volume, drops of 0.5 m/s in steam with 20 % of water in its mass
    sat = boiling(70.0e5)
    v = 9.81 * 1.0e-8 * (sat.rho_l - sat.rho_v) / (18 * sat.mu_l)
    for (void, at_surface) in ((0.1, 0.19), (0.8, 0.98))
        rho_l = (1 - void) * sat.rho_l + void * sat.rho_v
        r = (; sat, rho_l, x_l = void * sat.rho_v / rho_l, V_l = 6.0, level = 2.0, g_n = 9.81)
        @test evaporating(RisingBubbles(1.0e-4), r) ≈ v * at_surface * sat.rho_v * 3
    end
    @test condensing(FallingDrops(0.5), (; x_v = 0.8, m_v = 50.0, height = 4.0, level = 1.5)) ≈ 0.2 * 50 * 0.5 / 2.5
end

@testset "starts, ports and closed vessels" begin
    shape = UprightCylinder(diameter = 2, height = 4)
    # Steam given at the boiling point is steam. Closed, with heated steam and steam that condenses on cold water: nothing is lost, and what is warm gives heat to what is cold
    @named vessel = TwoRegionVessel(; medium = water, shape, level_start = 2, start_liquid = FixedStart(p = 70.0e5, T = 540.0), start_steam = FixedStart(p = 70.0e5, T = boiling(70.0e5).T), ports = (;), surface = SurfaceExchange(condensation = 0.01, heat = 5000), heat_ports = true)
    @named heater = FixedHeatFlow(Q_flow = 3.0e5)
    sys, sol = simulate(System([connect(heater.port, vessel.heat_steam)], t, [], []; systems = [vessel, heater], name = :m), 200.0)
    @test sol(0.0; idxs = sys.vessel.h_steam) ≈ boiling(70.0e5).h_v
    energy = sys.vessel.m_liquid * sys.vessel.h_liquid + sys.vessel.m_steam * sys.vessel.h_steam - sys.vessel.p * 4π
    @test final(sol, energy) - sol(0.0; idxs = energy) ≈ 200 * 3.0e5 rtol = 1.0e-3
    @test final(sol, sys.vessel.m_liquid + sys.vessel.m_steam) ≈ sol(0.0; idxs = sys.vessel.m_liquid + sys.vessel.m_steam) rtol = 1.0e-6
    @named vessel = EquilibriumVessel(; medium = water, shape, level_start = 2, p_start = 2.0e5, ports = (;), heat_port = true)
    @named heater = FixedHeatFlow(Q_flow = 1.0e6)
    sys, sol = simulate(System([connect(heater.port, vessel.heat_port)], t, [], []; systems = [vessel, heater], name = :m), 100.0)
    @test final(sol, sys.vessel.m * sys.vessel.h - 4π * sys.vessel.p) - sol(0.0; idxs = sys.vessel.m * sys.vessel.h - 4π * sys.vessel.p) ≈ 1.0e8 rtol = 1.0e-4
    # A feed at the pressure of the steam, and a drain under the water into a pipe
    @named vessel = TwoRegionVessel(; medium = water, shape, level_start = 2, p_start = 70.0e5, ports = (feed = InLiquid(head = false), drain = InLiquid()))
    @named feed = PressureBoundary(medium = water, p = 70.07e5, h = 1.0e6)
    @named line = Valve(medium = water, flow = LinearFlow(1.0e4))
    @named closed = MassFlowSource(medium = water, m_flow = 0, h = 1.0e6)
    sys, sol = simulate(System([connect(feed.port, line.port_a), connect(line.port_b, vessel.port_feed), connect(closed.port, vessel.port_drain)], t, [], []; systems = [vessel, feed, line, closed], name = :m), 1.0)
    @test sol(0.0; idxs = sys.line.port_a.m_flow) ≈ 0.7 rtol = 1.0e-6
    @test final(sol, sys.vessel.port_drain.p - sys.vessel.p) ≈ 9.80665 * final(sol, sys.vessel.level * sys.vessel.rho_liquid)
    @named vessel = EquilibriumVessel(; medium = water, shape, level_start = 2, p_start = 10.0e5, ports = (drain = InLiquid(),))
    @named pipe = GenericPipe(medium = water, geometry = StraightPipe(diameter = 0.04, length = 5.0), n = 2, pressure_at_a = false, start = FixedStart(p = 9.5e5, h = 7.0e5))
    @named sink = PressureBoundary(medium = water, p = 9.0e5, h = 7.0e5)
    sys, sol = simulate(System([connect(vessel.port_drain, pipe.port_a), connect(pipe.port_b, sink.port)], t, [], []; systems = [vessel, pipe, sink], name = :m), 10.0)
    @test -final(sol, sys.vessel.port_drain.m_flow) ≈ final(sol, sys.pipe.m_flow[3]) rtol = 1.0e-2
end

@testset "a separator" begin
    # Separators_Efficiency and Separators_TwoInflows: 95 % of the 10 % of water in 100 kg/s leave at once
    @named separator = MixingVolume(medium = water, V = 2.0, separator = 0.95, start = FixedStart(p = 10.0e5, h = boiling(10.0e5).h_v))
    @named steam = MassFlowSource(medium = water, m_flow = 100, h = mixture(10.0e5, 0.9))
    @named line = Valve(medium = water, flow = LinearFlow(10))
    @named sink = PressureBoundary(medium = water, p = 10.0e5, h = 2.7e6)
    @named drain = PressureBoundary(medium = water, p = 1.0e5, h = 1.0e5)
    eqs = [connect(steam.port, separator.port_1), connect(separator.port_2, line.port_a), connect(line.port_b, sink.port), connect(separator.port_liquid, drain.port)]
    sys, sol = simulate(System(eqs, t, [], []; systems = [separator, steam, line, sink, drain], name = :m), 100.0)
    @test final(sol, sys.separator.port_liquid.m_flow) ≈ -9.50227642 rtol = 1.0e-4
    # What goes on is drier: 0.5 of the 90.5 kg/s is water
    @test final(sol, sys.separator.h) ≈ mixture(10.0e5, 90 / 90.5) rtol = 1.0e-4
    h = mixture(8.0e5, 0.7)
    @named separator = MixingVolume(medium = water, V = 2000.0, n = 3, separator = 0.9, start = FixedStart(; p = 8.0e5, h))
    @named a = MassFlowSource(medium = water, m_flow = 2, h = h)
    @named b = MassFlowSource(medium = water, m_flow = -0.5, h = h)
    @named c = MassFlowSource(medium = water, m_flow = 1.5 - 3t, h = h)
    eqs = [connect(a.port, separator.port_1), connect(b.port, separator.port_2), connect(c.port, separator.port_3), connect(separator.port_liquid, drain.port)]
    sys, sol = simulate(System(eqs, t, [], []; systems = [separator, a, b, c, drain], name = :m), 1.0)
    @test sol([0.0, 1.0]; idxs = sys.separator.port_liquid.m_flow).u ≈ [-0.9 * 0.3 * 3.5, -0.540010095] rtol = 1.0e-4
    # Above the critical pressure nothing separates, and just below it liquid still does
    for (p, drained) in ((250.0e5, 0), (180.0e5, -0.95))
        @named separator = MixingVolume(medium = water, V = 1.0, separator = 0.95, start = FixedStart(; p, h = 1.0e6))
        @named a = MassFlowSource(medium = water, m_flow = 1, h = 1.0e6)
        @named b = PressureBoundary(; medium = water, p, h = 1.0e6)
        @named line = Valve(medium = water, flow = LinearFlow(1.0e4))
        eqs = [connect(a.port, separator.port_1), connect(separator.port_2, line.port_a), connect(line.port_b, b.port), connect(separator.port_liquid, drain.port)]
        sys, sol = simulate(System(eqs, t, [], []; systems = [separator, a, b, line, drain], name = :m), 10.0)
        @test final(sol, sys.separator.port_liquid.m_flow) ≈ drained atol = 1.0e-9
    end
end

@testset "an ideal condenser" begin
    # IdealCondenser_Filling: a drain that is too small, and one that follows the steam
    medium = WithTraces(water; salt = 1.0e-3)
    @named condenser = IdealCondenser(; medium, p = 2.0e4, V = 8, V_liquid_start = 1.5, C_start = 1.0e-3)
    sys, sol = filled_by(condenser, 100.0; medium, a = (12, 2.60895e6, 2.0e-3), b = (-7, 2.0e5))
    @test final(sol, sys.V_liquid) ≈ 2.00863957 rtol = 1.0e-5
    @test final(sol, sys.m) ≈ 1975.56738 rtol = 1.0e-5
    @test final(sol, sys.Q_flow) ≈ -28292172.0 rtol = 1.0e-5
    @test final(sol, sys.C[1]) ≈ 2.0e-3 - 1.0e-3 * (1975.56738 / 1475.56738)^(-12 / 5) rtol = 1.0e-4
    @named condenser = IdealCondenser(medium = water, p = 2.0e4, V = 8, V_liquid_start = 1.5, drain = :follows)
    @named steam = MassFlowSource(medium = water, m_flow = 12 * (1 - 0.005 * t), h = 2.4e6)
    @named drain = PressureBoundary(medium = water, p = 2.0e4, h = 2.0e5)
    sys, sol = simulate(System([connect(steam.port, condenser.port_a), connect(condenser.port_b, drain.port)], t, [], []; systems = [condenser, steam, drain], name = :m), 100.0)
    @test sol([0.0, 100.0]; idxs = sys.condenser.Q_flow).u ≈ [-25783204.0, -12891602.0] rtol = 1.0e-4
    @test final(sol, sys.drain.port.m_flow) ≈ 6 rtol = 1.0e-5
end

@testset "hot water above cold" begin
    # 4 kg/s at 360 K in at the top, then the same volume back. By hand: the zones keep the volume of the tank, and mass and energy of each
    @named tank = Thermocline(medium = water, area = 2, length = 10, start_upper = FixedStart(p = 5.0e5, T = 370.0), start_lower = FixedStart(p = 5.0e5, T = 300.0), share_start = 0.2)
    @named top = MassFlowSource(medium = water, m_flow = ifelse(t < 1000, 4, -4), T = 360)
    @named bottom = PressureBoundary(medium = water, p = 6.0e5, T = 320.0)
    sys = mtkcompile(System([connect(top.port, tank.port_upper), connect(tank.port_lower, bottom.port)], t, [], []; systems = [tank, top, bottom], name = :m))
    sol = solve(ODEProblem(sys, [], (0.0, 2000.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops = [1000.0])
    tank = sys.tank
    m(time) = sol(time; idxs = tank.rho_upper * tank.share) * 20
    @test m(1000.0) - m(0.0) ≈ 4000 rtol = 1.0e-4
    @test m(2000.0) ≈ m(0.0) rtol = 1.0e-4
    mixed = (m(0.0) * enthalpy(water, 5.0e5, 370.0) + 4000 * enthalpy(water, 5.0e5, 360.0)) / (m(0.0) + 4000)
    @test sol(999.0; idxs = tank.h_upper) ≈ mixed rtol = 1.0e-4
    lower(time) = sol(time; idxs = tank.rho_lower * (1 - tank.share)) * 20
    cold = density(water, 5.5e5, enthalpy(water, 5.5e5, 300.0))
    @test sol(999.0; idxs = tank.T_lower) ≈ 300 rtol = 1.0e-4
    @test sol(500.0; idxs = tank.port_lower.m_flow) / cold ≈ -4 / sol(500.0; idxs = tank.rho_upper) rtol = 0.01
    # The way back: 320 K from below
    back = lower(2000.0) - lower(1000.0)
    @test sol(2000.0; idxs = tank.h_lower) ≈ (lower(1000.0) * enthalpy(water, 6.0e5, 300.0) + back * enthalpy(water, 6.0e5, 320.0)) / lower(2000.0) rtol = 1.0e-3
    # Hot water on cold: both zones together keep the volume, so what leaves is not the mass that enters
    steps = range(0, 999, 1000)
    flow = sol(steps; idxs = tank.port_lower.m_flow).u
    @test lower(999.0) - lower(0.0) ≈ sum(flow) - (flow[1] + flow[end]) / 2 rtol = 1.0e-3
    # Nothing flows above while the pressure rises: the mass of the upper zone stays, and the gas does work on it
    simple = LinearLiquid(rho_ref = 1000.0, beta_T = 3.0e-4)
    @named tank = Thermocline(medium = simple, area = 2, length = 10, start_upper = FixedStart(p = 1.0e5, T = 340.0), start_lower = FixedStart(p = 1.0e5, T = 300.0), p_gas = 1.0e5 + 1.0e5 * t)
    @named top = MassFlowSource(medium = simple, m_flow = 0, T = 340.0)
    @named line = Valve(medium = simple, flow = LinearFlow(1.0e-12))
    @named bottom = PressureBoundary(medium = simple, p = 1.0e5, T = 320.0)
    sys, sol = simulate(System([connect(top.port, tank.port_upper), connect(tank.port_lower, line.port_a), connect(line.port_b, bottom.port)], t, [], []; systems = [tank, top, line, bottom], name = :m), 100.0; tol = 1.0e-9)
    upper = sys.tank.rho_upper * sys.tank.share * 20
    @test final(sol, upper) ≈ sol(0.0; idxs = upper) rtol = 1.0e-7
    @test final(sol, sys.tank.h_upper) - sol(0.0; idxs = sys.tank.h_upper) ≈ 1.0e7 / final(sol, sys.tank.rho_upper) rtol = 1.0e-2
end

@testset "cold water into a zone that is close to boiling" begin # shrinks it by more than comes in: no flow fits, and the run must not go on with a wrong one
    @named tank = Thermocline(medium = water, area = 2, length = 10, start_upper = FixedStart(p = 160.0e5, T = 615.0), start_lower = FixedStart(p = 160.0e5, T = 610.0), p_gas = 160.0e5 + 1.0e4 * t)
    @named top = MassFlowSource(medium = water, m_flow = 0, T = 615.0)
    @named bottom = PressureBoundary(medium = water, p = 160.0e5, T = 300.0)
    sys = mtkcompile(System([connect(top.port, tank.port_upper), connect(tank.port_lower, bottom.port)], t, [], []; systems = [tank, top, bottom], name = :m))
    @test !SciMLBase.successful_retcode(solve(ODEProblem(sys, [], (0.0, 10.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8))
end

@testset "a condenser with its tubes" begin
    # Condenser_WallStartAndCoolant: hot tubes in a shell that gets 5 kg/s of steam, 150 kg/s of cold water in them. A tube wall of one temperature, halfway through
    n, r_i, r_o, L = 1800, 0.008, 0.01, 5.0
    area(r) = n * 2π * r * L
    half = 0.001 / (solid_conductivity(GenericSolid(), 340.0) * area(0.009))
    # As TRANSFORM: the properties at the mean temperature of wall and water, a smooth tube with its entrance
    film = Nusselt(
        function (f)
            s = fluid_state(water, f.p, enthalpy(water, f.p, (f.T + f.T_wall) / 2))
            Re, Pr, x = f.G * f.diameter / s.mu, s.mu * s.cp / s.lambda, f.x / f.diameter
            return laminar_turbulent(Re, nusselt_laminar_pipe(Re, Pr, x), nusselt_rough_pipe(Re, Pr, x, 0)) * s.lambda / f.lambda
        end
    )
    @named shell = EquilibriumVessel(medium = water, shape = LyingCylinder(diameter = 3, length = L, V_inside = n * π * r_o^2 * L), level_start = 0.4, p_start = 1.2e4, heat_port = true)
    @named outside = HeatConductance(R = 1 / (3000 * area(r_o)) + half)
    @named steel = HeatCapacitor(C = 7763 * solid_heat_capacity(GenericSolid(), 340.0) * n * π * (r_o^2 - r_i^2) * L, start = FixedStart(T = 380.0))
    @named within = HeatConductance(R = half)
    @named tubes = GenericPipe(; medium = water, geometry = StraightPipe(diameter = 2r_i, length = L), n_parallel = n, heat_transfer = film, start = FixedStart(p = 2.0e5, T = 290.0), pressure_at_b = false)
    @named steam = MassFlowSource(medium = water, m_flow = 5, h = 2.4e6)
    @named cold = MassFlowSource(medium = water, m_flow = 150, T = 290)
    @named out = PressureBoundary(medium = water, p = 1.0e5, T = 300)
    eqs = [
        connect(steam.port, shell.port_feed), connect(shell.heat_port, outside.port_a), connect(outside.port_b, steel.port, within.port_a),
        connect(within.port_b, tubes.heat_port), connect(cold.port, tubes.port_a), connect(tubes.port_b, out.port),
    ]
    sys, sol = simulate(System(eqs, t, [], []; systems = [shell, outside, steel, within, tubes, steam, cold, out], name = :m), 10.0; tol = 1.0e-6)
    @test final(sol, sys.steel.T[1]) ≈ 320.68573 rtol = 1.0e-3
    @test final(sol, sys.shell.p) ≈ 1.62708175e4 rtol = 1.0e-2
end
