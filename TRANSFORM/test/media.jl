# Water against the check values that IAPWS prints in its releases, and against finite differences
include("setup.jl")
using TRANSFORM.Media: region1_pT, saturation_pressure, water_viscosity, water_conductivity

@testset "IAPWS-IF97, tables 5 and 35" begin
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

@testset "the edges of the range go both ways" begin
    for (p, T) in ((20.0e6, 623.15), (100.0e6, 623.15), (1.0e5, 273.15), (saturation_pressure(500.0), 500.0), (saturation_pressure(373.0), 373.0))
        @test temperature(Water(), p, enthalpy(Water(), p, T)) ≈ T atol = 1.0e-4
    end
end

@testset "outside the range there is no number" begin
    @test isnan(density(Water(), 1.0e5, 5.0e5)) # boils
    @test isnan(temperature(Water(), 1.0e5, -1.0e4)) # ice
    @test isnan(enthalpy(Water(), 1.0e5, 400.0))
    @test all(isnan(temperature(Water(), 1.0e5, h)) for h in 5.0e5:1.0e4:5.0e6) # boiling water and steam
    @test all(isnan(temperature(Water(), 155.0e5, h)) for h in 1.7e6:1.0e4:5.0e6)
    @test isnan(enthalpy(Water(), saturation_pressure(600.0) - 100, 600.0))
    @test isnan(enthalpy(Water(), 100.00005e6, 300.0))
    @test_throws ArgumentError LinearLiquid(kappa_T = 0.0)
    @test_throws ArgumentError LinearLiquid(rho_ref = 1000.0, cp = 4000.0, kappa_T = 1.0e-10, beta_T = 4.0e-4)
end
