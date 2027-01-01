include("setup.jl")
water = Water()

@testset "three flows mix, by hand" begin
    # Also where the flows are so small that a joint without a volume mixes them wrongly (ADR 2)
    medium = WithTraces(water; salt = 1.0e-3)
    for scale in (1.0, 1.0e-5)
        @named a = MassFlowSource(; medium, m_flow = scale, h = 1.0e5, C = 1.0e-3)
        @named b = MassFlowSource(; medium, m_flow = 3scale, h = 2.0e5, C = 2.0e-3)
        @named volume = MixingVolume(; medium, V = 0.01scale, n = 3, start = FixedStart(p = 1.0e5, h = 3.0e5, C = 5.0e-3))
        @named out = MassFlowSource(; medium, m_flow = -4scale, h = 1.0e5)
        eqs = [connect(a.port, volume.port_1), connect(b.port, volume.port_2), connect(volume.port_3, out.port)]
        @named m = System(eqs, t, [], []; systems = [a, b, volume, out])
        sys, sol = simulate(m, 60.0)
        # The flow in and out is equal, so the mass stays and both fade in exponentially; the enthalpy up to p / rho, 100 J/kg
        for time in (2.0, 60.0)
            left = exp(-4scale * time / (sol[sys.volume.rho][1] * 0.01scale))
            @test sol(time; idxs = sys.volume.h) ≈ 1.75e5 + 1.25e5left atol = 100
            @test sol(time; idxs = sys.volume.C[1]) ≈ 1.75e-3 + 3.25e-3left rtol = 1.0e-5
        end
        @test final(sol, sys.volume.port_3.m_flow * sys.volume.port_3.C_salt) ≈ -7.0e-3scale rtol = 1.0e-5
    end
end

@testset "a volume that fills, by hand" begin
    medium = WithTraces(water; salt = 1.0e-6)
    @named a = MassFlowSource(; medium, m_flow = 0.1, h = 2.0e6, C = 1.0e-6)
    @named volume = MixingVolume(; medium, V = 1.0, n = 1, start = FixedStart(p = [1.0e5], h = [2.0e6], C = [0.25e-6;;]))
    @named m = System([connect(a.port, volume.port_1)], t, [], []; systems = [a, volume])
    sys, sol = simulate(m, 20.0)
    m_0 = sol[sys.volume.rho][1]
    @test final(sol, sys.volume.rho) ≈ m_0 + 2 rtol = 1.0e-5
    @test final(sol, sys.volume.C[1]) ≈ (0.25e-6m_0 + 2.0e-6) / (m_0 + 2) rtol = 1.0e-5
end

@testset "a closed volume that is heated, by hand" begin
    # Density and internal energy are known, whatever the water does: liquid, boiling, or steam in the end
    for (h, Q_flow) in ((1.0e5, 1.0e4), (1.0e6, 2.0e4), (2.9e6, 1.0e3))
        @named volume = MixingVolume(; medium = water, V = 0.1, n = 1, heat_port = true, start = FixedStart(; p = 1.0e6, h))
        @named heat = FixedHeatFlow(; Q_flow)
        @named m = System([connect(heat.port, volume.heat_port)], t, [], []; systems = [volume, heat])
        sys, sol = simulate(m, 100.0)
        rho, p, h = sol[sys.volume.rho], sol[sys.volume.p], sol[sys.volume.h]
        @test all(isapprox.(rho, rho[1]; rtol = 1.0e-6))
        @test (h[end] - p[end] / rho[end]) - (h[1] - p[1] / rho[1]) ≈ 100Q_flow / (0.1rho[1]) rtol = 1.0e-5
        @test p[end] > 1.01p[1]
    end
end

@testset "heights, a steady start, and flow that turns around" begin
    # From a tank 10 m up through a pipe into a volume of 4 m height, and out at its top
    @named top = PressureBoundary(; medium = water, p = 2.1e5 + 2.0e4 * sin(t / 5), T = 300.0)
    @named pipe = GenericPipe(; medium = water, geometry = StraightPipe(diameter = 0.05, length = 10.0, height = -10.0), pressure_at_a = false, pressure_at_b = false, start = SteadyStart(p = 2.5e5, T = 300.0))
    @named volume = MixingVolume(; medium = water, V = 0.1, heights = [-2, 2], start = SteadyStart(p = 2.5e5, T = 300.0))
    @named up = GenericPipe(; medium = water, geometry = StraightPipe(diameter = 0.05, length = 6.0, height = 6.0), pressure_at_a = false, start = SteadyStart(p = 2.5e5, T = 300.0))
    @named out = PressureBoundary(; medium = water, p = 2.0e5, T = 320.0)
    eqs = [connect(top.port, pipe.port_a), connect(pipe.port_b, volume.port_1), connect(volume.port_2, up.port_a), connect(up.port_b, out.port)]
    @named m = System(eqs, t, [], []; systems = [top, pipe, volume, up, out])
    sys, sol = simulate(m, 60.0)
    # The ends are at the same height, so 0.1 bar drives the flow at the start, and the lower pipe has 10 m of the 16 m
    rho = sol[sys.volume.rho][1]
    @test sol[sys.volume.port_1.m_flow][1] ≈ -sol[sys.volume.port_2.m_flow][1] rtol = 1.0e-6
    @test sol[sys.volume.T][1] ≈ 300 atol = 0.05
    @test sol[sys.volume.p][1] ≈ 2.1e5 + rho * 9.80665 * 8 - 1.0e4 * 10 / 16 rtol = 1.0e-3
    @test all(isapprox.(sol[sys.volume.port_1.p] .- sol[sys.volume.port_2.p], sol[sys.volume.rho] * 9.80665 * 4; rtol = 1.0e-9))
    @test minimum(sol[sys.volume.port_1.m_flow]) < -1 < 1 < maximum(sol[sys.volume.port_1.m_flow])
    @test maximum(sol[sys.volume.T]) > 300.5 # warm water came back
end

@testset "lifting the fluid takes energy, by hand" begin
    @named a = MassFlowSource(; medium = water, m_flow = 1.0, h = 1.0e5)
    @named volume = MixingVolume(; medium = water, V = 0.001, heights = [-50, 50], start = FixedStart(p = 2.0e6, h = 1.0e5))
    @named out = MassFlowSource(; medium = water, m_flow = -1.0, h = 1.0e5)
    @named m = System([connect(a.port, volume.port_1), connect(volume.port_2, out.port)], t, [], []; systems = [a, volume, out])
    sys, sol = simulate(m, 60.0)
    @test final(sol, sys.volume.h) ≈ 1.0e5 - 9.80665 * 100 atol = 1
end
