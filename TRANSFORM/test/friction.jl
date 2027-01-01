# Friction and heat transfer correlations against equations and values from the literature
include("setup.jl")
using TRANSFORM.Fluid: friction_m_flow
using TRANSFORM.HeatAndMassTransfer: nusselt_two_region

rho, mu, L, diameter = 1000.0, 1.0e-3, 2.0, 0.05
area = π * diameter^2 / 4
flow(dp, roughness = 0.0; rho_b = rho, mu_b = mu) = friction_m_flow(dp, rho, rho_b, mu, mu_b, L, diameter, area, roughness)
reynolds(m_flow) = m_flow * diameter / (area * mu)
friction_factor(dp, m_flow) = dp / (L / diameter * m_flow^2 / (2rho * area^2))

@testset "Hagen-Poiseuille" begin
    for m_flow in (1.0e-6, 1.0e-3, 0.03)
        @test flow(128 * mu * L * m_flow / (π * rho * diameter^4)) ≈ m_flow
    end
end

@testset "Colebrook-White, relative roughness $e" for e in (0.0, 1.0e-4, 1.0e-2), dp in (1.0e3, 1.0e5)
    m_flow = flow(dp, e * diameter)
    f, Re = friction_factor(dp, m_flow), reynolds(m_flow)
    @test Re > 4000
    @test 1 / sqrt(f) ≈ -2log10(e / 3.7 + 2.51 / (Re * sqrt(f))) rtol = 1.0e-3 # 0.27 here for 1 / 3.7
end

@testset "between laminar and turbulent" begin
    # Relative roughness 0.01: the cubic in logarithms through both ends, solved outside Julia with numpy
    for (lambda2, Re) in ((1.2e5, 1718.88262), (2.0e5, 2273.68874), (4.0e5, 2983.12753))
        @test TRANSFORM.Fluid.reynolds_from_loss(lambda2, 0.01) ≈ Re rtol = 1.0e-6
    end
end

@testset "zero and reversed flow, and no steps" begin
    @test flow(0.0) == 0
    @test flow(-500.0) == -flow(500.0)
    @test flow(-500.0; rho_b = 2rho) ≈ -friction_m_flow(500.0, 2rho, rho, mu, mu, L, diameter, area, 0.0)
    for e in (0.0, 0.01, 0.04)
        m = [flow(dp, e * diameter) for dp in exp.(range(log(1.0e-2), log(1.0e5), 4000))]
        @test all(>(0), diff(m))
        @test maximum(m[2:end] ./ m[1:(end - 1)]) < 1.006
    end
end

@testset "Nusselt number" begin
    @test nusselt_two_region(1000.0, 7.0, 4.36) == 4.36
    @test nusselt_two_region(5.0e4, 7.0, 4.36) ≈ 0.023 * 5.0e4^0.8 * 7^0.4
    @test nusselt_two_region(3150.0, 7.0, 4.36) ≈ (4.36 + 0.023 * 3150^0.8 * 7^0.4) / 2
end
