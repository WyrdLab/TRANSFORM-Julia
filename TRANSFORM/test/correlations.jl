# Nusselt and Sherwood numbers, critical heat flux and what they do in a pipe and between surfaces
include("setup.jl")
using CoolProp

# TRANSFORM's functions of the same correlations, evaluated with OpenModelica 1.27.2
const TRANSFORM_VALUES = Dict(
    "sieder" => [243.5509611988283, 1885.1140197765374],
    "mccarthy" => [180.69650086244656, 1266.523564373861],
    "turb r=0" => [242.2516235023999, 1368.6490708626204],
    "turb r=2.5e-5" => [242.2516235023999, 1368.6490708626204],
    "turb r=3e-4" => [426.0825695714095, 5938.962433431888],
    "lam true" => [3.6716991557720307, 7.285788769977426],
    "lam false" => [4.37317190449293, 8.651450840684863],
    "rect true" => [4.4353157382812505],
    "lm pipe true" => [6.376616643443695],
    "rect false" => [5.332661103515625],
    "lm pipe false" => [8.376616643443695],
    "Borishanskii" => [9.506533950006236, 5.729850789593174],
    "FFTF" => [7.026584944292898, 4.631045951308819],
    "GraberRieger" => [11.327362618581212, 7.991646782369283],
    "modifiedSchad" => [10.201504113714426, 5.604826000000008],
    "grimison true" => [3.8377968875130177, 5.504914268546055, 107.4608870683708],
    "grimison b true" => [1.3591983182200469, 1.6310285172002699, 46.89387312814642],
    "grimison false" => [5.705533903140951, 7.925929788445066, 118.83197583732658],
    "grimison b false" => [3.7979596927855264, 4.392088433825743, 63.899910052001324],
    "briggs" => [1.6130522262530296, 1.929779300100493, 48.11313145418307],
    "ChurchillChu_VerticalPlate" => [0.6806249999999999, 3.4258555054950106, 38.068668698271864, 749.0455259791562],
    "ChurchillChu_HorizontalCylinder" => [0.36, 2.6113523392399083, 34.72981004687913, 722.8864070634816],
    "Churchill_Sphere" => [2.0, 4.555790186793306, 32.39363874588732, 338.3609047397666],
    "RaithbyHollands_HorizontalPlate_Unstable" => [0.24183361952463808, 3.0640353347210167, 38.30520546846469, 937.670572965441],
    "RaithbyHollands_HorizontalPlate_Stable" => [0.45301413584330613, 2.6523281852019265, 12.775647636812696, 80.38716781386658],
    "Hollands_HorizontalLayer" => [1.0, 1.0, 17.438600073065334, 373.3697412924994],
    "wright" => [1.0, 1.001383111483047, 18.273331817288927, 450.65911566045094, 2.0079460233807005],
    "biasi" => [0.5717610772035993, 0.7094702999508002, 0.75],
    "epri q" => [0.19074558519468848, 0.26701273926026936],
    "epri f" => [945868.8054827539, 968857.4423672814],
    "K1" => [0.816496580927726, 0.57],
    "K2" => [0.8604032397762984],
    "K3" => [1.510542653803717],
    "K4" => [1.0215675660865442],
    "K5" => [0.75],
    "K6" => [0.75],
    "K7" => [0.5711108716597981],
    "K8" => [0.30451127819548873, 0.14335135135135138],
    "sh lam" => [38.68955910876541, 3.66],
    "sh whit" => [215.0921580963802],
    "sh sphere" => [46.401379348043704],
)

same(name, values...) = @testset "$name" begin
    @test length(values) == length(TRANSFORM_VALUES[name])
    @test all(isapprox.(values, TRANSFORM_VALUES[name]; rtol = 1.0e-10))
end
@testset "against TRANSFORM" begin
    RP = ((5.0e4, 3.1), (1.2e6, 0.7))
    same("sieder", (nusselt_sieder_tate(r..., 1.7) for r in RP)...)
    same("mccarthy", (nusselt_mccarthy_wolf(r..., 0.6) for r in RP)...)
    for (k, e) in (("0", 0.0), ("3e-4", 3.0e-4))
        same("turb r=$k", (nusselt_rough_pipe(r..., 20, e / 0.02) for r in RP)...)
    end
    # Below 90 µm TRANSFORM counts a pipe as smooth; here any roughness has an effect
    @test nusselt_rough_pipe(5.0e4, 3.1, 20, 2.5e-5 / 0.02) ≈ 272.899 rtol = 1.0e-5
    for b in (true, false)
        same("lam $b", (nusselt_laminar_pipe(r..., 25; given_heat = !b) for r in ((50, 0.7), (1800, 5)))...)
        same("rect $b", nusselt_rectangle(4; given_heat = !b))
        same("lm pipe $b", nusselt_liquid_metal_pipe(3.0e4, 0.005; given_heat = !b))
    end
    for (n, f) in (("Borishanskii", nusselt_borishanskii), ("FFTF", nusselt_kazimi_carelli), ("GraberRieger", nusselt_graber_rieger), ("modifiedSchad", nusselt_schad))
        same(n, f(4.0e4, 0.01, 1.25), f(1.0e4, 0.005, 1.15))
    end
    R3 = (0, 30, 4000)
    for al in (true, false)
        same("grimison $al", (nusselt_grimison(R, 1.5; D = 0.4, across = 0.6, along = 0.5, aligned = al) for R in R3)...)
        same("grimison b $al", (nusselt_grimison(R, 0.7; D = 0.02, across = 0.045, along = 0.03, rows = 4, aligned = al) for R in R3)...)
    end
    same("briggs", (nusselt_briggs_young(R, 0.7; D = 0.02, D_fin = 0.04, th = 0.0004, pitch = 0.003, across = 0.05, along = 0.0433) for R in R3)...)
    Ra = (0, 1.0e3, 2.0e7, 3.0e11)
    for (n, f) in (("ChurchillChu_VerticalPlate", nusselt_vertical_plate), ("ChurchillChu_HorizontalCylinder", nusselt_horizontal_cylinder), ("Churchill_Sphere", nusselt_sphere), ("RaithbyHollands_HorizontalPlate_Unstable", nusselt_plate_up), ("RaithbyHollands_HorizontalPlate_Stable", nusselt_plate_down), ("Hollands_HorizontalLayer", nusselt_horizontal_layer))
        same(n, f.(Ra, 0.71)...)
    end
    same("wright", nusselt_vertical_layer.((Ra..., 3.0e4), 20)...)
    same("biasi", biasi_dryout_quality(7.0e6, 1500, 0.012, 3, 1.5e6), biasi_dryout_quality(3.0e6, -200, 0.008, 2, 1.8e6; wetted = 0.03 / 0.025, peaking = 1.3), biasi_dryout_quality(7.0e6, 1000, 0.012, 0, 1.5e6))
    same("epri q", epri_dryout_quality(8.0e5, 1500, 0.7; q_mean = 5.0e5, spacer = 1.2, cold_wall = true), epri_dryout_quality(8.0e5, 3000, 0.3))
    same("epri f", epri_critical_flux(8.0e5, 1500, 0.7, 0.1, -0.1; q_mean = 5.0e5, spacer = 1.2, cold_wall = true), epri_critical_flux(8.0e5, 3000, 0.3, 0.2, -0.05))
    g(; k...) = groeneveld_factor(0.2; k...)
    same("K1", g(diameter = 0.012), g(diameter = 0.03))
    same("K2", g(bundle = (; D = 0.0095, pitch = 0.0126)))
    same("K3", g(spacer = (; loss = 1.2, distance = 0.15, D = 0.012, G = 1500)))
    same("K4", g(heated_length = (; L = 3, D = 0.012, rho_l = 740, rho_v = 36)))
    same("K5", g(axial = 6 / 8))
    same("K6", g(radial = 6 / 8))
    same("K7", g(horizontal = (; D = 0.012, f = 0.02, G = 500, rho_l = 740, rho_v = 36)))
    K8(x) = (400 * groeneveld_downflow_flux(7.0e6, -200, x, 740, 36) - 200 * groeneveld_critical_flux(7.0e6, 200, x)) / 200 / groeneveld_critical_flux(7.0e6, 0, 0)
    same("K8", K8(0.1), K8(0.4))
    @test groeneveld_downflow_flux(7.0e6, -100, 1.2, 739.7, 36.5) == 0 # steam takes no more, CriticalHeatFlux_AboveSaturation
    both_ways(Re) = laminar_turbulent(Re, nusselt_laminar_pipe(Re, 5, 30), nusselt_rough_pipe(Re, 5, 30, 0); Re_turbulent = 10000)
    @test both_ways(-20000) == both_ways(20000)
    @test both_ways(-20000) ≈ 139.2217 rtol = 1.0e-6
    same("sh lam", sherwood_laminar_pipe(1500, 600, 100), sherwood_laminar_pipe(1, 1, 100))
    same("sh whit", sherwood_whitaker(4000, 600))
    same("sh sphere", sherwood_packed_spheres(40, 600))
    sat = (; rho_l = 740, rho_v = 180, mu_v = 1.9e-5, lambda_v = 0.08)
    # alpha_Groeneveld, alpha_NusseltTheory_Condensation
    steam = (; rho_l = 740, rho_v = 180, mu_v = 1.9e-5, lambda_v = 0.08)
    @test groeneveld_film(steam, 0.01, 3000, 0.5, 1.1) ≈ 8866.691504571232
    @test nusselt_film_condensation((; h_v = 2.257e6, h_l = 0.0, cp_l = 4217, rho_l = 958, rho_v = 0.6, lambda_l = 0.68, mu_l = 2.8e-4), 1.5, 20) ≈ 4982.252956219527
    # Groeneveld2006LUT between the points of the table, with the curves of the library SDF
    for (p, G, x, q) in ((1.055e7, 4125.643036312513, 0.4817627457812105, 456057.6106023861), (1.055e7, 4376.433253274057, 0.8567627457812106, 55731.01313374208), (1.055e7, 4749.525258342898, 0.9632923872213652, 14701.92566210167))
        @test groeneveld_critical_flux(p, G, x) ≈ q rtol = 1.0e-9
    end
end

@testset "at the limits" begin
    # Points of the table itself, and its edge outside
    @test groeneveld_critical_flux(7.0e6, 1000, 0.1) ≈ 4.92e6
    @test groeneveld_critical_flux(3.0e7, 20, -0.9) == groeneveld_critical_flux(2.1e7, -20, -0.5) > 0
    @test groeneveld_critical_flux(7.0e6, 1000, 2) == 0
    @test groeneveld_downflow_flux(7.0e6, -400, 0.1, 740, 36) ≈ groeneveld_critical_flux(7.0e6, 400, 0.1)
    @test groeneveld_factor(0.3) == 1
    # No steps where one law follows another, in flow and in free convection
    close(f, x; rtol = 1.0e-6) = isapprox(f(x * (1 - 1.0e-9)), f(x * (1 + 1.0e-9)); rtol)
    @test close(Re -> laminar_turbulent(Re, 4.36, nusselt_gnielinski(Re, 1)), 2300) && close(Re -> laminar_turbulent(Re, 4.36, nusselt_gnielinski(Re, 1)), 4000)
    @test close(Ra -> nusselt_vertical_layer(Ra, 20), 1.0e4; rtol = 1.0e-4) && close(Ra -> nusselt_vertical_layer(Ra, 20), 5.0e4; rtol = 1.0e-4)
    @test nusselt_horizontal_layer(1708, 0.7) == nusselt_horizontal_layer(-1.0e6, 0.7) == 1
    @test nusselt_laminar_pipe(1000, 1, 1.0e6) ≈ 3.66 rtol = 0.01
    @test nusselt_laminar_pipe(1000, 1, 1.0e6; given_heat = true) ≈ 4.36 rtol = 0.01
    @test nusselt_rectangle(1; given_heat = true) ≈ 3.61 rtol = 0.005 # Incropera, table 8.1
    @test nusselt_rectangle(0) ≈ 7.54 rtol = 0.001
    @test stokes_velocity(1.0e-4, 1000, 1, 1.0e-3) ≈ 9.80665 * 1.0e-8 * 999 / 0.018
    @test_throws ArgumentError nusselt_grimison(4000, 1; D = 0.02, across = 0.02, along = 0.03)
end

@testset "in still fluid" begin
    # The reference is TRANSFORMTest.HeatAndMassTransfer.HeatTransfer.FreeConvection_Surfaces and GasLayer_Orientations. Their gas is ideal and has other formulas for its conductivity
    # and viscosity than CoolProp, which makes up to 2 %
    argon, L = CoolPropFluid("Argon"), 0.25
    swing = 50 * sin(2π * 0.2)
    up, down, ball = (free_convection(argon, 1.01325e5, 600 + swing, 600, L; surface) * swing for surface in (:facing_up, :facing_down, :sphere))
    @test [up, down, ball] ≈ [123.180382, 53.2036476, 122.417259] rtol = 0.02
    @test free_convection(argon, 1.01325e5, 600 - swing, 600, L; surface = :facing_up) ≈ free_convection(argon, 1.01325e5, 600 - swing, 600, L; surface = :facing_down) * 53.5 / 129.9 rtol = 0.03 # at 0.7 s
    # Water below 4 °C is lighter when it is colder
    @test 0.4 * sin(2π * 0.2) * free_convection(Water(), 2.0e5, 273.65 + 0.4 * sin(2π * 0.2), 273.65, L; surface = :facing_up) ≈ 12.7143173 rtol = 0.01
    @test isfinite(free_convection(Water(), 1.0e5, 277.13, 277.13, L; surface = :facing_up))

    # A surface that gets warmer and colder than the gas, and layers with either side the warmer one
    @named wall = FixedTemperature(T = 500 + 30 * (1 - t))
    @named other = FixedTemperature(T = 500 - 30 * (1 - t))
    layers = [HeatConductance(; name, UA = (a, b) -> 2 * gas_layer(argon, 1.2e5, a, b, L; height)) for (name, L, height) in ((:flat, 0.05, nothing), (:upright, 0.05, 1), (:thin, 0.004, nothing), (:low, 0.05, 0.25))]
    eqs = [[connect(wall.port, l.port_a) for l in layers]; [connect(l.port_b, other.port) for l in layers]]
    @named m = System(eqs, t; systems = [wall; other; layers])
    sys, sol = simulate(m, 2; tol = 1.0e-6)
    Q(l, at) = sol(at; idxs = getproperty(sys, nameof(l)).port_a.Q_flow[1])
    for (at, reference) in ((0.0, [258.363251, 206.977036, 794.008423, 235.212982]), (0.5, [110.865105, 82.1388931, 397.004211, 97.3982468]), (1.7, [-44.4644737, -128.643021, -555.805908, -149.425934]))
        @test [Q(l, at) for l in layers] ≈ reference rtol = 0.02
    end
end

@testset "in a pipe" begin
    # Sodium, along rods: alpha, the heat to walls of a given temperature, and a flow that stops and turns
    sodium = Sodium()
    laws = (
        Nusselt(f -> nusselt_kazimi_carelli(f.Re, f.Pr, 1.2)) => f -> nusselt_kazimi_carelli(f.Re, f.Pr, 1.2) / 0.02,
        Nusselt(f -> nusselt_sieder_tate(f.Re, f.Pr, f.mu / at_wall(f).mu)) => f -> nusselt_sieder_tate(f.Re, f.Pr, f.mu / fluid_state(sodium, f.p, enthalpy(sodium, f.p, 720.0)).mu) / 0.02,
        # across tubes of 5 mm: the length of the numbers is not that of the channel
        Nusselt(f -> nusselt_grimison(f.Re * 0.005 / f.diameter, f.Pr; D = 0.005, across = 0.01, along = 0.01); length = 0.005) => f -> nusselt_grimison(f.Re / 4, f.Pr; D = 0.005, across = 0.01, along = 0.01) / 0.005,
        # The place along the pipe
        Nusselt(f -> nusselt_rough_pipe(f.Re, f.Pr, f.x / f.diameter, f.roughness / f.diameter)) => f -> nusselt_rough_pipe(f.Re, f.Pr, f.x / 0.02, 1.0e-4 / 0.02) / 0.02,
        # The flow of a pipe and the pressures at its ends
        Nusselt(f -> 5 + f.m_flow + f.first[1] / f.last[1]) => f -> (5 + f.m_flow + f.ends) / 0.02,
    )
    for (option, expected) in laws, n in (1, 4)
        @named source = MassFlowSource(; medium = sodium, m_flow = 0.3 * cos(t), T = 700.0)
        @named pipe = GenericPipe(; medium = sodium, geometry = StraightPipe(diameter = 0.02, length = 1.0, roughness = 1.0e-4), n, heat_transfer = option, start = FixedStart(p = 2.0e5, T = 700.0))
        @named sink = PressureBoundary(; medium = sodium, p = 2.0e5, T = 700.0)
        @named wall = FixedTemperature(; T = 720.0, n)
        @named m = System([connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(wall.port, pipe.heat_port)], t; systems = [source, pipe, sink, wall])
        sys, sol = simulate(m, 4.0; tol = 1.0e-7)
        for at in (0.5, 1.0, 3.0), i in 1:n
            value(v) = sol(at; idxs = v)
            f = fluid_state(sodium, value(sys.pipe.p[i]), value(sys.pipe.h[i]))
            fluid = (; Re = value(sys.pipe.Re[i]), Pr = f.mu * f.cp / f.lambda, p = value(sys.pipe.p[i]), f.mu, x = (at < 1.57 ? i - 0.5 : n - i + 0.5) / n, m_flow = abs(value(sys.pipe.m_flow[i]) + value(sys.pipe.m_flow[i + 1])) / 2, ends = value(sys.pipe.p[1]) / value(sys.pipe.p[n]))
            @test fluid.Re > 3000 # far from rest, where Re in the correlation is not that of the flow
            @test value(sys.pipe.alpha[i]) ≈ expected(fluid) * f.lambda rtol = 1.0e-6
        end
        @test 0 < minimum(minimum(sol[sys.pipe.alpha[i]]) for i in 1:n)
    end
end

@testset "between two bodies" begin
    # TRANSFORMTest.HeatAndMassTransfer.Resistances.ConvectionMedia_Water: 50 K between wall and water, a smooth pipe 1 m long, with the properties at the mean temperature
    @named wall = FixedTemperature(T = 350.0 - 70t)
    @named water = FixedTemperature(T = 300.0)
    smooth = Nusselt(f -> laminar_turbulent(f.Re, nusselt_laminar_pipe(f.Re, f.Pr, f.x / f.diameter), nusselt_rough_pipe(f.Re, f.Pr, f.x / f.diameter, 0)))
    along = (; m_flow = 0.1, diameter = 0.02, area = 3.14e-4, x = 0.5)
    paths = map(collect(pairs((; smooth, film = TwoRegionNusselt(), boiling = BoilingTube(), fixed = ConstantCoefficient(2000))))) do (name, option)
        HeatConductance(; name, UA = (a, b) -> 0.0628 * convection(option, Water(), 1.01325e5, a, (a + b) / 2; along...))
    end
    @named m = System([[connect(wall.port, l.port_a) for l in paths]; [connect(l.port_b, water.port) for l in paths]], t; systems = [wall; water; paths])
    sys, sol = simulate(m, 1.0; tol = 1.0e-6)
    Q(at) = [sol(at; idxs = l.port_a.Q_flow[1]) for l in (sys.smooth, sys.film, sys.boiling, sys.fixed)]
    w = fluid_state(Water(), 1.01325e5, enthalpy(Water(), 1.01325e5, 325.0))
    dittus = 0.023 * (0.1 * 0.02 / (3.14e-4 * w.mu))^0.8 * (w.mu * w.cp / w.lambda)^0.4 * w.lambda / 0.02
    @test Q(0.0) ≈ [8005.77344, dittus * 0.0628 * 50, dittus * 0.0628 * 50, 6280] rtol = 2.0e-3 # the older formula for the conductivity of water
    @test Q(1.0)[4] ≈ -0.0628 * 2000 * 20
    @test all(<(0), Q(1.0))
end
