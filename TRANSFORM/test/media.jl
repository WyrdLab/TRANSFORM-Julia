# Water against the check values that IAPWS prints in its releases, and against finite differences
include("setup.jl")
using TRANSFORM.Media: ForwardDiff
using TRANSFORM.Media: region1_pT, region2_pT, region2_T_ph, boundary23_pressure, boundary23_temperature, P_BOIL_MAX, water_viscosity, water_conductivity, water_surface_tension

@testset "IAPWS-IF97, liquid: tables 5 and 35" begin
    for (p, T, v, h, cp) in (
            (3.0e6, 300.0, 0.100215168e-2, 0.115331273e6, 0.417301218e4),
            (80.0e6, 300.0, 0.971180894e-3, 0.184142828e6, 0.401008987e4),
            (3.0e6, 500.0, 0.1202418e-2, 0.975542239e6, 0.465580682e4),
        )
        s = region1_pT(p, T)
        @test s.v ≈ v rtol = 1.0e-8
        @test s.h ≈ h rtol = 1.0e-8
        @test s.cp ≈ cp rtol = 1.0e-8
    end
    @test saturation_pressure(300.0) ≈ 0.353658941e4 rtol = 1.0e-8
    @test saturation_pressure(500.0) ≈ 0.263889776e7 rtol = 1.0e-8
    @test saturation_pressure(600.0) ≈ 0.123443146e8 rtol = 1.0e-8
end

@testset "IAPWS-IF97, steam: tables 15, 24 and 36" begin
    for (p, T, v, h, cp, w) in (
            (0.0035e6, 300.0, 0.394913866e2, 0.25499114e7, 0.191300162e4, 0.42792017e3),
            (0.0035e6, 700.0, 0.923015898e2, 0.333568375e7, 0.208141274e4, 0.644289068e3),
            (30.0e6, 700.0, 0.542946619e-2, 0.263149474e7, 0.103505092e5, 0.480386523e3),
        )
        s = region2_pT(p, T)
        @test s.v ≈ v rtol = 2.0e-8
        @test s.h ≈ h rtol = 2.0e-8
        @test s.cp ≈ cp rtol = 1.0e-8
        # The speed of sound holds both derivatives of the volume
        @test sqrt(-s.v^2 / (s.v_p + T * s.v_T^2 / s.cp)) ≈ w rtol = 2.0e-8
    end
    for (p, h, T) in ((3.0e6, 3.0e6, 575.37337), (5.0e6, 3.5e6, 801.299102), (25.0e6, 3.5e6, 875.279054), (40.0e6, 2.7e6, 743.056411), (60.0e6, 3.2e6, 882.75686))
        @test region2_T_ph(p, h) ≈ T atol = 0.025 # the release gives the backward equation, without the steps that follow here
        @test temperature(Water(), p, h) ≈ T atol = 0.025
    end
    for (p, T) in ((0.1e6, 372.755919), (1.0e6, 453.035632), (10.0e6, 584.149488))
        @test saturation_temperature(p) ≈ T rtol = 1.0e-8
    end
    @test boundary23_pressure(623.15) ≈ 0.165291643e8 rtol = 1.0e-8
    @test boundary23_temperature(0.165291643e8) ≈ 623.15 rtol = 1.0e-8
end

@testset "IAPWS viscosity R12-08 table 4, conductivity R15-11 table 4" begin
    @test water_viscosity(298.15, 998.0) ≈ 889.7351e-6 rtol = 1.0e-7
    @test water_viscosity(298.15, 1200.0) ≈ 1437.649467e-6 rtol = 1.0e-7
    @test water_viscosity(373.15, 1000.0) ≈ 307.883622e-6 rtol = 1.0e-7
    @test water_conductivity(298.15, 0.0) ≈ 18.4341883e-3 rtol = 1.0e-7
    @test water_conductivity(298.15, 998.0) ≈ 607.712868e-3 rtol = 1.0e-7
    @test water_conductivity(298.15, 1200.0) ≈ 799.038144e-3 rtol = 1.0e-7
end

@testset "state of $(nameof(typeof(m))) at $p Pa, $T K" for m in (Water(), LinearLiquid(beta_T = 2.1e-4)), p in (1.0e5, 155.0e5), T in (280.0, 300.0, 360.0)
    h = enthalpy(m, p, T)
    s = fluid_state(m, p, h)
    @test s.T ≈ T atol = 1.0e-5
    @test s.cp ≈ (enthalpy(m, p, T + 0.01) - enthalpy(m, p, T - 0.01)) / 0.02 rtol = 1.0e-5
    @test s.rho_h ≈ (density(m, p, h + 100) - density(m, p, h - 100)) / 200 rtol = 1.0e-4
    @test s.rho_p ≈ (density(m, p + 1.0e4, h) - density(m, p - 1.0e4, h)) / 2.0e4 rtol = 1.0e-4
end

@testset "boiling water and steam at $p Pa, $h J/kg" for (p, h) in ((1.0e5, 5.0e5), (1.0e5, 2.0e6), (70.0e5, 2.0e6), (160.0e5, 2.0e6), (1.0e5, 2.9e6), (70.0e5, 2.9e6), (300.0e5, 3.2e6))
    s = fluid_state(Water(), p, h)
    boils = 4.2e5 < h < 2.7e6
    @test isnan(s.cp) == isnan(s.lambda) == boils # so that no formula for one phase can use them
    @test s.rho_h ≈ (density(Water(), p, h + 100) - density(Water(), p, h - 100)) / 200 rtol = 1.0e-4
    @test s.rho_p ≈ (density(Water(), p * 1.0001, h) - density(Water(), p * 0.9999, h)) / (2.0e-4 * p) rtol = 1.0e-4
end

@testset "no step from liquid to boiling to steam at $p Pa" for p in (1.0e3, 1.0e5, 70.0e5, 160.0e5)
    T = saturation_temperature(p)
    for edge in (region1_pT(p, T).h, region2_pT(p, T).h)
        below, above = fluid_state(Water(), p, edge - 1.0e-3), fluid_state(Water(), p, edge + 1.0e-3)
        @test below.T ≈ above.T atol = 1.0e-3
        @test below.rho ≈ above.rho rtol = 1.0e-4
        @test below.mu ≈ above.mu rtol = 1.0e-4
        @test isnan(below.cp) != isnan(above.cp)
    end
end

@testset "the edges of the range go both ways" begin
    for (p, T) in ((20.0e6, 623.15), (100.0e6, 623.15), (1.0e5, 273.15), (saturation_pressure(500.0), 500.0), (saturation_pressure(373.0), 373.0), (1.0e5, 1073.15), (30.0e6, 1073.15), (P_BOIL_MAX + 0.1, 623.15))
        @test temperature(Water(), p, enthalpy(Water(), p, T)) ≈ T atol = 1.0e-6
    end
    for T in [623.15000000001; 623.5:0.37:863.0]
        p = boundary23_pressure(T)
        @test temperature(Water(), p, enthalpy(Water(), p, T)) ≈ T atol = 1.0e-6
    end
end

@testset "close to the boiling line" begin
    for p in exp10.(range(log10(700), log10(P_BOIL_MAX), 300))
        T = saturation_temperature(p)
        l, v = region1_pT(p, T).h, region2_pT(p, T).h
        boils(h) = isnan(fluid_state(Water(), p, h).cp)
        @test !boils(l - 1.0e-4) && boils(l + 1.0e-4) && boils(v - 1.0e-4) && !boils(v + 1.0e-4)
    end
    for T in 280.0:1.7:623.0
        p = saturation_pressure(T)
        h = enthalpy(Water(), p, T)
        @test enthalpy(Water(), p, temperature(Water(), p, h)) ≈ h
        @test saturation_temperature(p) ≈ T
    end
    @test saturation_temperature(saturation_pressure(647.096)) ≈ 647.096
end

@testset "on the boiling line, and the conductivity near the critical point" begin
    # CoolProp 7 (IAPWS-95, R12-08 and R15-11 with its critical part)
    for (p, lambda_l, lambda_v, mu_l, mu_v) in (
            (1.0e5, 0.6770606, 0.0245317, 2.827505e-4, 1.2218464e-5), (7.0e6, 0.5731491, 0.06345748, 9.126641e-5, 1.8889454e-5),
            (16.0e6, 0.4662847, 0.1327508, 6.706302e-5, 2.336243e-5),
        )
        s = saturation_state(Water(), p)
        @test all(isapprox.([s.lambda_l, s.lambda_v, s.mu_l, s.mu_v], [lambda_l, lambda_v, mu_l, mu_v]; rtol = 5.0e-4))
        below, above = fluid_state(Water(), p, s.h_l - 1.0e-3), fluid_state(Water(), p, s.h_v + 1.0e-3)
        @test all(isapprox.([s.T, s.rho_l, s.cp_l, s.mu_l, s.lambda_l], [below.T, below.rho, below.cp, below.mu, below.lambda]; rtol = 1.0e-6))
        @test all(isapprox.([s.T, s.rho_v, s.cp_v, s.mu_v, s.lambda_v], [above.T, above.rho, above.cp, above.mu, above.lambda]; rtol = 1.0e-6))
    end
    for (p, T, lambda) in ((7.0e6, 600.0, 0.06044332), (16.0e6, 700.0, 0.08193349), (30.0e6, 800.0, 0.1099468))
        @test fluid_state(Water(), p, enthalpy(Water(), p, T)).lambda ≈ lambda rtol = 5.0e-5
    end
    @test saturation_state(Water(), 7.0e6).p_critical ≈ 22.064e6
    @test isnan(saturation_state(Water(), 17.0e6).T) && isnan(saturation_state(LinearLiquid(), 1.0e5).T)
    @test saturation_pressure(Water(), 900.0) ≈ 22.064e6
    # IAPWS R1-76, table 1 (rounded there)
    @test water_surface_tension(273.16) ≈ 75.65e-3 atol = 0.01e-3
    @test water_surface_tension(573.15) ≈ 14.36e-3 atol = 0.01e-3
end

@testset "derivatives and whole numbers take the same formula" begin
    dual(x) = ForwardDiff.Dual(x, 1.0)
    for (p, h) in ((100.0e6, 3.0e6), (7.0e6, enthalpy(Water(), 7.0e6, saturation_temperature(7.0e6))))
        s = fluid_state(Water(), p, h)
        @test ForwardDiff.value.(fluid_state(Water(), dual(p), h)) ≈ s nans = true
        @test ForwardDiff.partials(fluid_state(Water(), dual(p), h).rho, 1) ≈ s.rho_p rtol = 1.0e-6
    end
    @test ForwardDiff.value(enthalpy(Water(), saturation_pressure(500.0), dual(500.0))) == enthalpy(Water(), saturation_pressure(500.0), 500.0)
    for slope in (-1.0, 1.0) # where two backward equations of steam meet
        p, h = 4.0e6, 3.5e6
        @test ForwardDiff.value(fluid_state(Water(), ForwardDiff.Dual(p, slope), h).T) == temperature(Water(), p, h)
    end
    for h in (1_000_000, 2_000_000, 3_000_000)
        @test fluid_state(Water(), Int32(7_000_000), Int32(h)) ≈ fluid_state(Water(), 7.0e6, float(h)) nans = true
    end
end

@testset "outside the range there is no number" begin
    @test isnan(temperature(Water(), 1.0e5, -1.0e4)) # ice
    @test isnan(temperature(Water(), 500.0, 1.0e6)) # ice and steam
    @test isnan(temperature(Water(), 1.0e5, enthalpy(Water(), 1.0e5, 1073.15) + 0.001))
    @test isnan(temperature(Water(), 1.0e5, enthalpy(Water(), 1.0e5, 273.15) - 0.001))
    @test isnan(saturation_temperature(30.0e6)) && isnan(saturation_temperature(500.0))
    @test isnan(saturation_pressure(700.0)) && isnan(saturation_pressure(270.0))
    @test isnan(enthalpy(Water(), 1.0e5, 1100.0))
    @test isnan(enthalpy(Water(), 100.00005e6, 300.0))
    @test all(isnan(temperature(Water(), 220.0e5, h)) for h in 1.75e6:1.0e4:2.5e6) # around the critical point
    @test isnan(enthalpy(Water(), 220.0e5, 640.0))
    @test isnan(enthalpy(Water(), 90139685, 846)) # by 0.1 Pa
    @test_throws ArgumentError LinearLiquid(kappa_T = 0.0)
    @test_throws ArgumentError LinearLiquid(rho_ref = 1000.0, cp = 4000.0, kappa_T = 1.0e-10, beta_T = 4.0e-4)
end

@testset "every temperature comes back, and every number belongs to its enthalpy" begin
    # From the temperature: in all of the range, so that no part of it is missing
    covered(p, T) = T <= 623.15 || T > 863.15 || p <= boundary23_pressure(T)
    @test all(isapprox(temperature(Water(), p, enthalpy(Water(), p, T)), T; atol = 1.0e-6) for p in exp10.(range(3, 8, 60)), T in range(273.15, 1073.15, 300) if covered(p, T))
    # From the enthalpy: no number, or one that gives the enthalpy back
    function fits(p, h)
        s = fluid_state(Water(), p, h)
        isnan(s.T) && return true
        isnan(s.cp) && return s.T == saturation_temperature(p) # boiling
        return isapprox(enthalpy(Water(), p, clamp(s.T, 273.15, 1073.15)), h; atol = 0.01)
    end
    @test all(fits(p, h) for p in exp10.(range(2, 8, 60)), h in range(-1.0e5, 5.0e6, 400))
end
