# The liquids and gases, against TRANSFORM and the sources it names
include("setup.jl")
using CoolProp
using TRANSFORM.Media: ForwardDiff

slope(f, x, d) = (f(x + d) - f(x - d)) / 2d
# A property of a medium at p and T, and whether its parts fit together: the derivatives of the density, and the way back to T
function state_at(m, p, T)
    h = enthalpy(m, p, T)
    s = fluid_state(m, p, h)
    @test s.T ≈ T rtol = 1.0e-9
    @test s.rho_p ≈ slope(p -> density(m, p, h), p, 1.0e-4 * p) rtol = 1.0e-4
    @test s.rho_h ≈ slope(h -> density(m, p, h), h, 10.0) rtol = 1.0e-4 atol = 1.0e-12
    @test ForwardDiff.derivative(h -> fluid_state(m, p, h).T, h) ≈ 1 / s.cp rtol = 1.0e-5
    return s
end

# Density, heat capacity, viscosity and conductivity at the temperature TRANSFORM refers to; density, viscosity and conductivity at another one.
# For sodium, Therminol and glycol this density is that of TRANSFORM's function `d_T`; its media have a straight line instead, 0.4 to 1.7 % off there
const LIQUIDS = [
    (FLiBe(), 800, [2022.28, 2416, 0.012674409, 1.03], 1100, [1875.7597, 0.003523558, 1.18]),
    (FLiBe(fuel = :MSRE), 800, [2304.726, 2386.475, 0.012674409, 1], 1100, [2150.826, 0.003523558, 1]),
    (FLiBe(fuel = :thorium), 800, [3419.2713, 1339.7754, 0.018104586, 1.298051], 1100, [3217.7272, 0.0044899748, 1.298051]),
    (FLiBe(fuel = :none_TM3832), 800, [1992.7977, 2386.475, 0.012673755, 1.0038261], 1100, [1866.8541, 0.0035233763, 1.0038261]),
    (FLiNaK(), 800, [2145, 2010, 0.0073420946, 0.83], 1100, [1925.9996, 0.0017718661, 0.98]),
    (KFZrF4(), 800, [2948.4, 1051, 0.0084561917, 0.368], 1000, [2771.0007, 0.0038196123, 0.468]),
    (NaFZrF4(), 800, [3115.8, 1172, 0.011060679, 0.4052], 1000, [2938, 0.0040924607, 0.5052]),
    (NaFNaBF4(), 813, [1871, 1507, 0.00138, 0.4], 900, [1871, 0.00138, 0.4]),
    (KClMgCl2(), 1150, [1475.0465, 1150, 0.0010074204, 0.4], 1140, [1479.6174, 0.0010249609, 0.4]),
    (NaClKClMgCl2(), 800, [1816.1107, 1004.8316, 0.002316367, 0.39], 880, [1753.8707, 0.0016397527, 0.39]),
    (NaClKClMgCl2(MgCl2 = 37.5), 800, [1664.3176, 1046.4165, 0.0031848287, 0.44786887], 960, [1570.2696, 0.002467601, 0.41617557]),
    (SolarSalt(), 723.15, [1803.8, 1520.4, 0.0015431747, 0.5285], 860, [1716.7656, 0.0010291497, 0.5545015]),
    (Sodium(), 800, [826.856, 1292.947, 0.00022204113, 64.8736], 1190, [732.8933, 0.00015852528, 48.06616]),
    (NaK(), 550, [800.36, 892.0725, 0.00025580122, 25.363961], 780, [744.60868, 0.00018986477, 25.964506]),
    (PbLi(), 743, [9637, 188, 0.001231, 16.4], 900, [9637, 0.001231, 16.4]),
    (DowthermA(), 368.15, [997.71867, 1784.8076, 0.001027945, 0.12670126], 560, [826.59299, 0.00022509714, 0.09600488]),
    (Therminol66(), 523.15, [846.994, 2380.3224, 0.00056520789, 0.100669], 610, [777.28534, 0.0003448919, 0.090157762]),
    (EthyleneGlycol50(), 293.15, [1064.6367, 3467.2841, 0.0036858658, 0.41638907], 390, [995.8482, 0.00054255201, 0.39938855]),
    (EngineOil(), 320, [872, 1991.7857, 0.14246067, 0.14121429], 390, [830, 0.011015865, 0.13483929]),
]

@testset "liquids, as OpenModelica calculates them from TRANSFORM" begin
    # At 1 bar and the temperature to which TRANSFORM refers: density, heat capacity, viscosity, conductivity. Then at another temperature without the heat capacity, which is
    # constant in TRANSFORM and here only for the salts
    for (m, T, values, T_2, values_2) in LIQUIDS
        s = state_at(m, 1.0e5, T)
        @test all(isapprox.([s.rho, s.cp, s.mu, s.lambda], values; rtol = 2.0e-6))
        s = state_at(m, 1.0e5, T_2)
        @test s.rho ≈ values_2[1] rtol = 1.0e-5
        @test all(isapprox.([s.mu, s.lambda], values_2[2:3]; rtol = 2.0e-6))
    end
    @test state_at(EthyleneGlycol50(), 1.0e5, 390.0).cp ≈ 4180 * (0.81485 + 0.00073219 * (390 - 273.15)) rtol = 1.0e-6 # `cp_T` too
    @test state_at(Therminol66(), 1.0e5, 610.0).cp ≈ 2713.7787 rtol = 1.0e-6 # `cp_T`, which TRANSFORM's medium does not use
    @test ForwardDiff.derivative(h -> ForwardDiff.derivative(h -> fluid_state(Therminol66(), 1.0e5, h).T, h), enthalpy(Therminol66(), 1.0e5, 523.15)) ≈ -2.78906e-10 rtol = 1.0e-4
    @test isnan(fluid_state(DowthermA(), 1.0e5, -5.0e5).T) # below all its enthalpies
    @test_throws ArgumentError Liquid(rho = (1536, -1), cp = 1024, T_ref = 512, kappa_T = 2.0^-31, mu = 0.001, lambda = 0.1)
    for m in (Therminol66(), FLiNaK()) # a pressure changes them as liquids do: at the temperature T_ref exactly by the law of thermodynamics
        T, dp = m.T_ref, 1.0e6
        a, b = fluid_state(m, 1.0e5, enthalpy(m, 1.0e5, T)), fluid_state(m, 1.0e5, enthalpy(m, 1.0e5, T + 1))
        @test enthalpy(m, 1.0e5 + dp, T) - enthalpy(m, 1.0e5, T) ≈ dp / a.rho * (1 + T * (b.rho - a.rho) / a.rho) rtol = 2.0e-3
    end
    @test enthalpy(NaFZrF4(), 1.0e5, 800.0) ≈ 617468.188 rtol = 1.0e-6 # TRANSFORMTest.Media.Fluids.Salts_Sources
    @test enthalpy(NaFZrF4(), 1.0e5, 1000.0) ≈ 851868.188 rtol = 1.0e-6
end

@testset "lithium, as in Dymola" begin
    # TRANSFORMTest.Media.Fluids.LiquidMetals_Sources
    for (T, values) in ((523.0, [508.753906, 4349.82178, 0.00050278462, 45.0300331]), (723.0, [491.30365, 4237.33936, 0.000350463495, 51.9324799]))
        s = state_at(Lithium(), 1.0e5, T)
        @test all(isapprox.([s.rho, s.cp, s.mu, s.lambda], values; rtol = 1.0e-6))
    end
end

@testset "helium and xenon" begin
    # TRANSFORMTest.Media.Fluids.HeliumXenon_Conductivity: 20.183, 39.94 and 83.8 g/mol at 400 and 1200 K, and the pure gases at 300 K
    for (x, lambda) in ((0.8728859, (0.124550983, 0.255414188)), (0.7176738, (0.0807935894, 0.166685835)), (0.3731073, (0.032459259, 0.0683585033)))
        @test [HeliumXenon(x).lambda(T) for T in (400.0, 1200.0)] ≈ collect(lambda) rtol = 2.0e-5
    end
    @test [HeliumXenon(x).lambda(300.0) for x in (1, 0)] ≈ [0.15649794, 0.00552473729] rtol = 1.0e-6
    # Viscosity of the mixture of 39.94 g/mol at 800 K, for which Modelica.Media has another rule of mixing
    @test HeliumXenon(0.7176738).mu(800.0) ≈ 5.52272431e-5 rtol = 0.02
    # The pure gases, against CoolProp
    for (x, name) in ((1, "Helium"), (0, "Xenon"))
        gas, real = state_at(HeliumXenon(x), 1.0e5, 600.0), CoolPropFluid(name)
        other = fluid_state(real, 1.0e5, enthalpy(real, 1.0e5, 600.0))
        @test [gas.rho, gas.cp] ≈ [other.rho, other.cp] rtol = 2.0e-3
        isfinite(other.mu) && @test gas.mu ≈ other.mu rtol = 0.05
    end
end

# Temperature, density, its derivatives by pressure and enthalpy, heat capacity, viscosity, conductivity at a pressure and enthalpy
const REAL = [
    ("CarbonDioxide", 2000000.0, 300000.0, [253.64736, 97.588512, 5.8809315e-5, -0.00061141308, 1722.7646, 2.3190862e-5, 0.072323114]),
    ("CarbonDioxide", 2000000.0, 600000.0, [412.48479, 26.521891, 1.3349598e-5, -7.2670423e-5, 998.96718, 2.048645e-5, 0.026621855]),
    ("CarbonDioxide", 10000000.0, 450000.0, [342.85718, 248.71245, 2.2987044e-5, -0.0014457602, 2236.1237, 2.2369598e-5, 0.035663899]),
    ("CarbonDioxide", 10000000.0, 900000.0, [703.50583, 75.071582, 7.3217714e-6, -9.9579154e-5, 1178.5998, 3.2775528e-5, 0.051856611]),
    ("Helium", 100000.0, 30000.0, [5.5212389, 10.108489, 0.00010145551, -0.00041935009, 6255.4676, 1.4888623e-6, 0.011020124]),
    ("Helium", 100000.0, 1500000.0, [287.80725, 0.16718256, 1.6713605e-6, -1.1179343e-7, 5193.2071, 1.9372664e-5, 0.15156571]),
    ("Helium", 5000000.0, 5000000.0, [958.98375, 2.4948788, 4.9745357e-7, -4.975193e-7, 5190.5787, 4.4865602e-5, 0.35278113]),
    ("Hydrogen", 300000.0, 200000.0, [24.682983, 9.1421369, 3.3670607e-5, -5.2359832e-5, 13683.749, 2.8127755e-6, 0.073941316]),
    ("Hydrogen", 300000.0, 3000000.0, [232.21604, 0.31260949, 1.0401543e-6, -9.6672036e-8, 13917.359, 7.4882385e-6, 0.15203405]),
    ("Hydrogen", 5000000.0, 10000000.0, [713.54232, 1.6756364, 3.3186751e-7, -1.5816782e-7, 14638.457, 1.6326328e-5, 0.35490017]),
    ("ParaHydrogen", 300000.0, 200000.0, [24.565811, 9.1415663, 3.372067e-5, -5.2332532e-5, 13777.16, 2.7853313e-6, 0.071627095]),
    ("ParaHydrogen", 300000.0, 3000000.0, [205.08486, 0.35395427, 1.1774984e-6, -1.0777326e-7, 16013.007, 6.8699897e-6, 0.15851961]),
    ("ParaHydrogen", 5000000.0, 10000000.0, [677.68796, 1.7628639, 3.4892167e-7, -1.7551587e-7, 14604.523, 1.5746987e-5, 0.33825218]),
    ("Nitrogen", 300000.0, -50000.0, [87.907263, 44.610372, 0.00018659742, -0.00083948998, 1877.2578, 1.9120171e-5, 0.091816779]),
    ("Nitrogen", 300000.0, 300000.0, [289.70439, 3.4917623, 1.1620692e-5, -1.1631229e-5, 1044.8344, 1.7403792e-5, 0.025326658]),
    ("Nitrogen", 10000000.0, 600000.0, [574.97331, 56.063033, 5.3553722e-6, -8.8136665e-5, 1101.7153, 2.9289054e-5, 0.045876146]),
    ("R134a", 500000.0, 300000.0, [288.88464, 56.10467, NaN, NaN, NaN, NaN, NaN]),
    ("R134a", 500000.0, 450000.0, [333.5241, 19.778802, NaN, NaN, NaN, NaN, NaN]),
    ("R134a", 3000000.0, 250000.0, [308.9271, 1179.2815, NaN, NaN, NaN, NaN, NaN]),
]
# Enthalpy after an ideal expansion from p and h to p_out; boiling temperature, enthalpies and densities at p_sat
const REAL_SATURATION = [
    ("CarbonDioxide", 2000000.0, 800000.0, 10000000.0, 3000000.0, [1012208.1, 267.59787, 186753.7, 433610.75, 959.25246, 81.91915]),
    ("Helium", 5000000.0, 5000000.0, 2000000.0, 100000.0, [3464134.6, 4.2098259, -73.296934, 20571.847, 124.94417, 16.671311]),
    ("Hydrogen", 5000000.0, 5000000.0, 1000000.0, 300000.0, [3002955.2, 24.682983, 49884.283, 463155.68, 65.188723, 3.6463917]),
    ("ParaHydrogen", 5000000.0, 5000000.0, 1000000.0, 300000.0, [3175950.2, 24.565811, 49823.843, 460389.91, 65.162056, 3.6703556]),
    ("Nitrogen", 10000000.0, 600000.0, 1000000.0, 300000.0, [306905.58, 87.907263, -100002.95, 83958.905, 755.7117, 12.670252]),
    ("R134a", 3000000.0, 480000.0, 500000.0, 500000.0, [436628.86, 288.88464, NaN, NaN, NaN, NaN]),
]

@testset "real fluids, as in the tables of TRANSFORM" begin
    for (name, p, h, values) in REAL
        m = CoolPropFluid(name)
        s = fluid_state(m, p, h)
        mine = [s.T, s.rho, s.rho_p, s.rho_h, s.cp, s.mu, s.lambda]
        # The tables have a heat capacity and a conductivity for a mixture; viscosity and conductivity of nitrogen are of another source, 1 % off as a gas and the viscosity 5 % as a mixture
        wet = (name, h) in (("CarbonDioxide", 3.0e5), ("R134a", 3.0e5), ("Hydrogen", 2.0e5), ("ParaHydrogen", 2.0e5), ("Nitrogen", -5.0e4))
        @test isnan(s.cp) == wet
        for (i, tolerance) in enumerate((1.0e-6, 1.0e-6, 1.0e-5, 1.0e-5, 1.0e-5, 0.01, 0.01))
            (wet && i in (5, 7)) || isnan(values[i]) || @test mine[i] ≈ values[i] rtol = (wet && name == "Nitrogen" ? max(tolerance, 0.06 * (i == 6)) : tolerance)
        end
        @test s.rho_p ≈ slope(p -> density(m, p, h), p, 1.0e-4 * p) rtol = 1.0e-4
        @test s.rho_h ≈ slope(h -> density(m, p, h), h, 10.0) rtol = 1.0e-4
        @test ForwardDiff.derivative(h -> density(m, p, h), h) ≈ s.rho_h rtol = 1.0e-4
    end
    for (name, p, h, p_out, p_sat, values) in REAL_SATURATION
        m = CoolPropFluid(name)
        @test isentropic_enthalpy(m, p, h, p_out) ≈ values[1] rtol = 1.0e-5
        s = saturation_state(m, p_sat)
        for (mine, value) in zip((s.T, s.h_l, s.h_v, s.rho_l, s.rho_v), values[2:6])
            isnan(value) || @test mine ≈ value rtol = 1.0e-6
        end
        @test saturation_pressure(m, s.T) ≈ p_sat rtol = 1.0e-6
    end
    @test isnan(fluid_state(CoolPropFluid("Helium"), -1.0, 0.0).T) # the solver tries such values
    # Where CoolProp alone fails or is off. Helium next to its critical point and at 100 K: TRANSFORM's correction, whose reference is the NIST Chemistry WebBook
    at_T(name, p, T) = (m = CoolPropFluid(name); fluid_state(m, p, enthalpy(m, p, T)))
    @test fluid_state(CoolPropFluid("Helium"), 2.3e5, 11750.0).lambda ≈ 0.034466 rtol = 1.0e-4
    @test at_T("Helium", 2.62e5, 5.4).lambda ≈ 0.018951 rtol = 1.0e-4
    @test at_T("Helium", 2.64e5, 5.4).lambda ≈ 0.019446 rtol = 1.0e-4
    @test at_T("Helium", 1.0e5, 100.001).mu ≈ 9.777864e-6 rtol = 1.0e-6
    for (name, p, h, rho) in (("Water", 22064022.0, 2084256.0, 322.001097), ("R134a", 4059280.0, 389636.0, 511.948))
        @test fluid_state(CoolPropFluid(name), p, h).rho ≈ rho rtol = 2.0e-6
    end
    cold = at_T("CarbonDioxide", 1.0e5, 196.0) # gas below the temperature of the triple point; the same with CoolProp told to take the gas
    @test cold.rho ≈ 2.757083 rtol = 1.0e-6
    @test isnan(saturation_state(CoolPropFluid("CarbonDioxide"), 1.0e5).T)
    R134a, water = CoolPropFluid("R134a"), CoolPropFluid("Water")
    T_sat = saturation_state(R134a, 8.0e5).T
    @test [enthalpy(R134a, 8.0e5, T_sat + d) for d in (-1.0e-6, 0, 1.0e-6)] ≈ [243645.405, 243645.406, 415459.524] rtol = 1.0e-7
    @test isfinite(saturation_state(water, 0.9995 * 22.064e6).T)
    # Next to the critical point, the references from CoolProp's equation of state told the phase (found in a review)
    T = saturation_state(water, 22063970.0).T
    @test [enthalpy(water, 22063970.0, T + d) for d in (-1.0e-5, 1.0e-5)] ≈ [2073508.938, 2095289.678] rtol = 1.0e-7
    @test isentropic_enthalpy(water, 22064022.0, 2084256.0, 22064022.0) ≈ 2084256 rtol = 1.0e-8
    @test isentropic_enthalpy(water, 22064022.0, 2084256.0, 2.5e7) ≈ 2092952.271 rtol = 1.0e-8
    @test isfinite(saturation_state(water, 22063989.0).T)
    # Carbon dioxide that expands until it is colder than its triple point; water at its triple point
    @test isentropic_enthalpy(CoolPropFluid("CarbonDioxide"), 2.0e5, 456428.370726, 1.0e5) ≈ 428115.363 rtol = 1.0e-8
    @test enthalpy(water, saturation_pressure(water, 273.16), 273.16) ≈ 0.6118 atol = 1.0e-3
    # Derivatives do not look across the line where boiling starts
    edge = saturation_state(water, 1.0e5)
    @test ForwardDiff.derivative(h -> density(water, 1.0e5, h), edge.h_l - 0.01) ≈ -0.000170226 rtol = 1.0e-3
    @test ForwardDiff.derivative(T -> enthalpy(water, 1.0e5, T), edge.T - 0.0005) ≈ 4215.22 rtol = 1.0e-4
    for (p, h) in ((2.0e6, 3.2e6), (2.0e6, 1.5e6))
        @test ForwardDiff.gradient(x -> isentropic_enthalpy(water, x...), [p, h, 1.0e6]) ≈
            [slope(p -> isentropic_enthalpy(water, p, h, 1.0e6), p, 100.0), slope(h -> isentropic_enthalpy(water, p, h, 1.0e6), h, 100.0), slope(q -> isentropic_enthalpy(water, p, h, q), 1.0e6, 100.0)] rtol = 1.0e-5
    end
    @test ForwardDiff.derivative(p -> enthalpy(water, p, 600.0), 2.0e6) ≈ slope(p -> enthalpy(water, p, 600.0), 2.0e6, 100.0) rtol = 1.0e-5
    @test ForwardDiff.derivative(T -> saturation_pressure(water, T), 400.0) ≈ slope(T -> saturation_pressure(water, T), 400.0, 0.01) rtol = 1.0e-5
    air = CoolPropFluid("Air") # boils over a range of temperatures: no values there
    @test fluid_state(air, 3752000.0, 171700.0).T ≈ 132.527326 rtol = 1.0e-8
    saturation_state(air, 378600.0)
    @test isnan(saturation_pressure(air, 100.0))
    @test isnan(fluid_state(air, 3.75e6, 158800.0).rho) && isfinite(fluid_state(air, 1.0e5, 4.0e5).rho)
    # Several threads at once
    found = fetch.([Threads.@spawn(i % 2 == 0 ? isnan(fluid_state(water, 1.0e5, -1.0e8).T) : 22.06e6 < highest_boiling_pressure(water) < 22.064e6) for i in 1:2000])
    @test all(found)
    # Against `Water`, which has the formulation for industry of the same properties
    w, c = Water(), CoolPropFluid("Water")
    for (p, h) in ((1.0e7, 5.0e5), (5.0e6, 1.8e6), (5.0e6, 3.2e6))
        # CoolProp counts its enthalpy from the same state
        a, b = fluid_state(w, p, h), fluid_state(c, p, h)
        @test [a.T, a.rho, a.rho_p, a.rho_h] ≈ [b.T, b.rho, b.rho_p, b.rho_h] rtol = 2.0e-3
    end
end

@testset "a heated pipe of carbon dioxide and of a salt" begin
    # What goes in comes out, and the salt gets warmer by Q / (m cp)
    for (medium, p, T) in ((CoolPropFluid("CarbonDioxide"), 1.0e7, 300.0), (FLiBe(), 2.0e5, 850.0))
        @named source = MassFlowSource(; medium, m_flow = 0.5, T)
        @named sink = PressureBoundary(; medium, p, T)
        @named pipe = GenericPipe(; medium, geometry = StraightPipe(diameter = 0.02, length = 2.0), n = 4, heat_transfer = ConstantCoefficient(2000.0), start = FixedStart(; p, T))
        @named heat = FixedHeatFlow(Q_flow = 5.0e3 / 4, n = 4)
        eqs = [connect(source.port, pipe.port_a), connect(pipe.port_b, sink.port), connect(heat.port, pipe.heat_port)]
        sys, sol = simulate(System(eqs, t, [], []; systems = [source, sink, pipe, heat], name = :m), 100.0; tol = 1.0e-7)
        @test final(sol, sys.pipe.h[4]) - final(sol, sys.source.port.h_outflow) ≈ 1.0e4 rtol = 1.0e-4
        medium isa Liquid && @test final(sol, sys.pipe.T[4]) ≈ T + 1.0e4 / 2416 rtol = 1.0e-4
    end
end

@testset "solubility and diffusion, as in Dymola" begin
    # TRANSFORMTest.Media.SolubilityAndDiffusion_Coefficients, at 700 and 1000 K, and SolubilityInMetals, at 620 and 1060 K
    at(f, T...) = collect(f.(T))
    @test at(HENRY[:H2_FLiNaK], 700, 1000) ≈ [1.46822429, 0.249298468] * 1.0e-4 rtol = 1.0e-6
    @test at(HENRY[:H2_FLiBe], 700, 1000) ≈ [1.63965261, 5.89729881] * 1.0e-7 rtol = 1.0e-6
    @test at(HENRY[:HF_FLiBe], 700, 1000) ≈ [2.78673506, 0.767313838] * 1.0e-4 rtol = 1.0e-6
    @test at(Arrhenius(0.5, 8000; beta = 2), 700, 1000) ≈ [0.0755839944, 0.198109508] rtol = 1.0e-6
    @test at(SIEVERTS[:H2_Vanadium], 700, 1000) ≈ [20.1299801, 4.51496172] rtol = 1.0e-6
    @test at(SIEVERTS[:H2_Zirconium], 620, 1060) ≈ [6364.04562, 118.217006] rtol = 1.0e-6
    @test at(T -> SIEVERTS[:H2_Ni](T) * DIFFUSION[:H2_Ni](T), 620, 1060) ≈ [8.55605698e-12, 7.05784485e-10] rtol = 1.0e-6
    # Stempien, equation 2.15, by hand
    @test DIFFUSION[:T2_FLiBe](900.0) ≈ 9.3e-7 * exp(-42000 / (8.314462618 * 900)) rtol = 1.0e-8
end
