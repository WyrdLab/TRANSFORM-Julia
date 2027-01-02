include("setup.jl")
helium(names...) = WithTraces(IdealGas(M = 4.002602e-3, cp = 5193.2); (name => 1.0 for name in names)...)

@testset "substances leave water, or go over to helium, as in Dymola" begin
    # TRANSFORMTest.Fluid.TraceSubstances.Separators_Fractions: 2 to 4 kg/s in 0.8 s
    water, gas = WithTraces(Water(); A = 1.0, B = 1.0, C = 1.0), helium(:X, :Y)
    s = min(1, 1.25t)
    m_flow = 2 + 2s
    @named source = MassFlowSource(; medium = water, m_flow, T = 320.0, C = [0.1, 0.2, 0.4])
    @named source_2 = MassFlowSource(; medium = water, m_flow, T = 320.0, C = [0.1, 0.2, 0.4])
    @named blow = MassFlowSource(; medium = gas, m_flow = 0.05, T = 350.0, C = [0.01, 0.02])
    @named simple = TraceSeparator(; medium = water, share = (A = 0.25, C = 0.9 - 0.8s))
    @named stripper = TraceSeparator(; medium = water, carrier = gas, share = (C = 0.6, A = 0.3 * (1 + s)), becomes = (C = :Y, A = :Y), m_flow_side = 0.2m_flow)
    sinks = [PressureBoundary(; name = Symbol(:sink_, k), medium = k == 4 ? gas : water, p = 2.0e5, T = 320.0) for k in 1:4]
    eqs = [
        connect(source.port, simple.port_a), connect(simple.port_b, sinks[1].port), connect(source_2.port, stripper.port_a), connect(stripper.port_b, sinks[2].port),
        connect(stripper.port_side, sinks[3].port), connect(blow.port, stripper.carrier_a), connect(stripper.carrier_b, sinks[4].port),
    ]
    @named m = System(eqs, t, [], []; systems = [source, source_2, blow, simple, stripper, sinks...])
    sys, sol = simulate(m, 1.0; tstops = [0.8])
    (; simple, stripper) = (; sys.simple, sys.stripper)
    shown = [
        outflow_traces(simple.port_b, water)[1] * m_flow, outflow_traces(simple.port_b, water)[3], simple.removed[3], outflow_traces(stripper.port_b, water)[1], outflow_traces(stripper.port_b, water)[2] * m_flow, -stripper.port_b.m_flow,
        -stripper.port_side.m_flow * outflow_traces(stripper.port_side, water)[3], outflow_traces(stripper.carrier_b, gas)[1] * m_flow, outflow_traces(stripper.carrier_b, gas)[2],
    ]
    @test sol(0.0; idxs = shown) ≈ [0.150000006, 0.0399999991, 0.720000029, 0.0700000003, 0.400000006, 1.60000002, 0.064000003, 0.0199999996, 10.8199997] rtol = 1.0e-6
    @test sol(1.0; idxs = shown) ≈ [0.300000012, 0.360000014, 0.159999996, 0.0399999991, 0.800000012, 3.20000005, 0.128000006, 0.0399999991, 24.0200005] rtol = 1.0e-6
end

@testset "a separator at rest and with a flow that turns" begin
    gas = helium(:a, :b)
    # Fluid from 0.2 to -0.2 kg/s, carrier from 0.1 to -0.3: by hand, nothing goes over unless both flow forward
    @named source = MassFlowSource(; medium = gas, m_flow = 0.2 - 0.4t, T = 310.0, C = [3.0, 5.0])
    @named blow = MassFlowSource(; medium = gas, m_flow = 0.1 - 0.4t, T = 350.0, C = [1.0, 0.0])
    @named separator = TraceSeparator(; medium = gas, carrier = gas, share = (a = 0.5, b = 0.25))
    @named sink = PressureBoundary(; medium = gas, p = 1.0e5, T = 300.0, C = [7.0, 8.0])
    @named sink_2 = PressureBoundary(; medium = gas, p = 1.0e5, T = 400.0, C = [9.0, 10.0])
    eqs = [connect(source.port, separator.port_a), connect(separator.port_b, sink.port), connect(blow.port, separator.carrier_a), connect(separator.carrier_b, sink_2.port)]
    @named m = System(eqs, t, [], []; systems = [source, blow, separator, sink, sink_2])
    sys, sol = simulate(m, 1.0; tstops = [0.25, 0.5])
    (; port_a, port_b, carrier_a, carrier_b, removed) = sys.separator
    fluid(time) = sol(time; idxs = [outflow_traces(port_b, gas)[1], outflow_traces(port_b, gas)[2]])
    carried(time) = sol(time; idxs = [outflow_traces(carrier_b, gas)[1], outflow_traces(carrier_b, gas)[2]])
    @test fluid(0.0) ≈ [1.5, 3.75] && carried(0.0) ≈ [1 + 0.2 * 1.5 / 0.1, 0.2 * 1.25 / 0.1]
    @test fluid(0.25) ≈ [3, 5] && carried(0.25) ≈ [1, 0] && sol(0.25; idxs = removed) == [0, 0] # the carrier is at rest
    @test fluid(0.4) ≈ [3, 5] && carried(0.4) ≈ [1, 0]
    # The fluid flows back too: each keeps its own
    @test sol(0.9; idxs = [outflow_traces(port_a, gas)[1], outflow_traces(carrier_a, gas)[2]]) ≈ [7, 10] && sol(0.9; idxs = removed) == [0, 0]
    @test sol(0.9; idxs = port_a.h_outflow) ≈ enthalpy(gas, 1.0e5, 300.0) && sol(0.9; idxs = carrier_a.h_outflow) ≈ enthalpy(gas, 1.0e5, 400.0)
    @test_throws ArgumentError TraceSeparator(; name = :x, medium = gas, share = (c = 1,))
    @test_throws ArgumentError TraceSeparator(; name = :x, medium = gas, carrier = gas, share = (a = 1,), becomes = (a = :c,))
end

# A bed between a flow and a pressure
function through_a_bed(bed, medium, m_flow, T_a, C, p_b; T_b = T_a, heat = nothing)
    @named source = MassFlowSource(; medium, m_flow, T = T_a, C)
    @named sink = PressureBoundary(; medium, p = p_b, T = T_b)
    eqs = [connect(source.port, bed.port_a), connect(bed.port_b, sink.port)]
    systems = [source, sink, bed]
    heat === nothing || (@named warm = FixedHeatFlow(; Q_flow = heat, n = length(heat)); push!(systems, warm); push!(eqs, connect(warm.port, bed.heat_port)))
    return System(eqs, t, [], []; systems, name = :m)
end

@testset "Te-135, I-135 and Xe-135 along a bed: against Bateman and as in Dymola" begin
    # TRANSFORMTest.Fluid.TraceSubstances.AdsorberBeds_DecayChain: the time in the bed doubles, and in the second case halves
    lambda, E, b = log(2) ./ (19, 23760, 32760), (1000.0, 2000.0, 3000.0), (0.9, 0.7)
    nuclides = Nuclides(
        Te135 = (lambda = lambda[1], decays_to = (I135 = b[1],), w_near = E[1]), I135 = (lambda = lambda[2], decays_to = (Xe135 = b[2],), w_near = 0.5E[2], w_far = 0.5E[2]), Xe135 = (lambda = lambda[3], w_far = E[3]),
    )
    gas = WithTraces(IdealGas(M = 4.002602e-3, cp = 5193.2), nuclides; size = 1.0)
    c = (2.0, 1.0, 0.5)
    # d(n_j)/dx = -a_j n_j + what the one before makes, for x from 0 to 1
    function bateman(a)
        e = exp.(.-a)
        I = c[2] * e[2] + c[1] * b[1] * a[1] * (e[1] - e[2]) / (a[2] - a[1])
        made = e[1] / ((a[2] - a[1]) * (a[3] - a[1])) + e[2] / ((a[1] - a[2]) * (a[3] - a[2])) + e[3] / ((a[1] - a[3]) * (a[2] - a[3]))
        return [I, c[3] * e[3] + c[2] * b[2] * a[2] * (e[2] - e[3]) / (a[3] - a[2]) + c[1] * b[1] * b[2] * a[1] * a[2] * made]
    end
    function at_end(time; n = 100, K, mass, R, p_b, m_flow, expected, a)
        bed = AdsorberBed(; name = :bed, medium = gas, nuclides, K, mass, R, n, cp = 1.0e-9, start = FixedStart(T = 373.15))
        sys, sol = simulate(through_a_bed(bed, gas, m_flow, 373.15, collect(c), p_b), 1000.0; tstops = [500.0])
        out = sol(time; idxs = [sys.bed.C[n + 1, 2], sys.bed.C[n + 1, 3], sum(sys.bed.Q_decay)])
        flow = sol(time; idxs = sys.bed.m_flow)
        @test out .* [flow, flow, 1] ≈ expected rtol = 2.0e-4
        @test out[1:2] ≈ bateman(a) rtol = 0.025
    end
    R_gas = 8.31446261815324 / 4.002602e-3
    V = R_gas * 373.15 / 2.0e5 # m³/s at 1 kg/s
    for (time, expected) in ((0.0, [0.986517727, 1.36668503, 6835.22217]), (1000.0, [0.347408563, 1.29872549, 9659.44824]))
        at_end(time; K = (Te135 = 500.0, I135 = 2000.0, Xe135 = 1000.0), mass = V * 18 * (1 + t / 1000), R = 1.0e5, p_b = 1.0e5, m_flow = 1.0, expected, a = lambda .* (0.5, 2, 1) .* 18000 .* (1 + time / 1000))
    end
    for (time, expected) in ((0.0, [0.347401828, 0.357760102, 12482.3721]), (1000.0, [1.9725306, 1.37621963, 17743.9648]))
        flow = 1 + time / 1000
        at_end(time; K = (Te135 = 1000.0, I135 = 2000.0, Xe135 = 4000.0), mass = 36V, R = 1.0e-3, p_b = 2.0e5, m_flow = 1 + t / 1000, expected, a = lambda .* (1, 2, 4) .* 36000 ./ flow)
    end
end

@testset "the heat balance of a bed, as in Dymola" begin
    # TRANSFORMTest.Fluid.TraceSubstances.AdsorberBeds_HeatBalance: water, 20 bar of pressure loss, a heat port from heating to cooling. All decays in the first part
    nuclides = Nuclides(Te135 = (lambda = 1.0, w_near = 2.0e3, w_far = 3.0e3))
    water = WithTraces(Water(), nuclides; size = 1.0)
    heat = [1.0e5, 2.0e5] ./ 3 .* (1 - 2t / 100)
    bed = AdsorberBed(; name = :bed, medium = water, nuclides, K = (Te135 = 1.0,), mass = 100.0, R = 1.0e6, n = 2, cp = 1.0e-3, start = SteadyStart(T = 550.0), heat_port = true)
    sys, sol = simulate(through_a_bed(bed, water, 2.0, 550.0, [5.0], 1.3e7; heat), 100.0)
    shown = [sys.bed.port_b.h_outflow - enthalpy(Water(), 1.5e7, 550.0), sys.bed.T[2], sys.bed.T[1]]
    @test sol(0.0; idxs = shown) ≈ [75000.0, 564.373779, 558.127136] rtol = 1.0e-5
    @test sol(100.0; idxs = shown) ≈ [-25000.0, 544.937317, 551.618713] rtol = 1.0e-5
end

@testset "a bed while the flow stops, and turns" begin
    # TRANSFORMTest.Fluid.TraceSubstances.AdsorberBeds_StoppedFlow: no flow from 0.3 to 0.6 s
    nuclides = Nuclides(parent = (lambda = 2.0e-4, decays_to = (daughter = 0.8,)), daughter = (lambda = 3.0e-5,))
    gas = WithTraces(IdealGas(M = 4.002602e-3, cp = 5193.2), nuclides; size = 1.0)
    bed(; n = 2, mass = 300.0) = AdsorberBed(; name = :bed, medium = gas, nuclides, K = (parent = 0.4, daughter = 0.7), mass, R = 1.0, n, start = FixedStart(T = 350.0))
    m_flow = max(0, max(0.03 - 0.1t, 0.05t - 0.03))
    sys, sol = simulate(through_a_bed(bed(), gas, m_flow, 350.0, [2.0, 1.0], 2.0e5), 1.0; tstops = [0.3, 0.45, 0.6])
    shown = [sys.bed.m_flow * sys.bed.C[3, 1], sys.bed.m_flow * sys.bed.C[3, 2]]
    @test sol(0.0; idxs = shown) ≈ [0.0481478311, 0.0376554057] rtol = 1.0e-4
    @test sol(1.0; idxs = shown) ≈ [0.0287539978, 0.0271302853] rtol = 1.0e-4
    @test sol(0.45; idxs = shown) == [0, 0] && all(isfinite, sol(0.45; idxs = sys.bed.C))
    # Gas of 400 K warms a bed of two parts, by hand
    sys, sol = simulate(through_a_bed(bed(mass = 1.0), gas, 0.01, 400.0, [0.0, 0.0], 2.0e5), 10.0)
    x = 0.01 * 5193.2 * 10 / 500
    @test sol(10.0; idxs = sys.bed.T) ≈ 400 .- 50 * [exp(-x), (1 + x) * exp(-x)] rtol = 1.0e-6
    # Backward: gas of 400 K warms the bed from its far end, and the substances pass unchanged
    system = through_a_bed(bed(mass = 1.0), gas, 0.05 - 0.1t, 350.0, [2.0, 1.0], 2.0e5; T_b = 400.0)
    sys, sol = simulate(system, 30.0; tstops = [0.5])
    T = sol(30.0; idxs = sys.bed.T)
    @test 399.9 < T[1] < T[2] <= 400 + 1.0e-6
    @test sol(30.0; idxs = [outflow_traces(sys.bed.port_a, gas)[1], sys.bed.Q_decay[1]]) == [0, 0]
    @test sol(30.0; idxs = sys.bed.port_a.h_outflow) ≈ enthalpy(gas, 2.0e5, T[1])
end
