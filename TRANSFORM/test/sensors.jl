# Hot and cold water with two substances on both sides of a sensor, 2 to -2 kg/s: TRANSFORMTest.Fluid.Sensors.Sensors_WaterWithTraces
include("setup.jl")
medium = WithTraces(Water(); A = 1.0e-3, B = 1.0e-3)
@named warm = MassFlowSource(; medium, m_flow = 2 - 4t, T = 350.0, C = [1.0e-3, 2.0e-3])
@named hot = PressureBoundary(; medium, p = 5.0e5, T = 420.0, C = [5.0e-3, 4.0e-3])
@named sensor = FluidSensor(; medium, m_flow_small = 0.5)
@named m = System([connect(warm.port, sensor.port_a), connect(sensor.port_b, hot.port)], t, [], []; systems = [warm, hot, sensor])
sys, sol = simulate(m, 1.0)
at(time, x) = sol(time; idxs = x)
(; sensor) = sys
@test [at(0.25, sensor.C[k]) for k in 1:2] ≈ [1.0e-3, 2.0e-3]
@test at(0.45, sensor.C[1]) ≈ 0.001864 rtol = 1.0e-4 # as in Dymola
@test at(0.5, sensor.T) ≈ 385.010132 rtol = 1.0e-4
@test at(0.5, sensor.rho) ≈ (973.930847 + 919.92511) / 2 rtol = 1.0e-4 # the mean of both sides, by the equation of DensityTwoPort
@test [at(0.5, sensor.C[k]) for k in 1:2] ≈ [3.0e-3, 3.0e-3] # as in Dymola
@test [at(1.0, sensor.C[k]) for k in 1:2] ≈ [5.0e-3, 4.0e-3]
@test at(0.25, sensor.T) ≈ 350 && at(1.0, sensor.T) ≈ 420
@test at(0.25, sensor.h) ≈ 322119.906 rtol = 1.0e-4 # as in Dymola, at 5.25 bar
@test at(0.5, sensor.h) ≈ 470400.938 rtol = 1.0e-4
@test at(1.0, sensor.h) ≈ 618702.062 rtol = 1.0e-4
@test at(0.25, sensor.rho) ≈ 973.930847 rtol = 1.0e-4
@test at(1.0, sensor.V_flow) ≈ -2 / 919.92511 rtol = 1.0e-4
@test at(1.0, sensor.p) ≈ 5.0e5
# It passes everything on unchanged
@test at(0.25, sensor.port_b.h_outflow) ≈ at(0.25, sys.warm.port.h_outflow)
@test at(0.25, sys.hot.port.m_flow) ≈ 1

# Water of 300 and of 450 K at 1 bar would boil if it were mixed. The sensor does not mix it: the means of both sides, by the equations of TRANSFORM
@named cold = MassFlowSource(; medium = Water(), m_flow = 1 - 2t, T = 300.0)
@named steam = PressureBoundary(; medium = Water(), p = 1.0e5, T = 450.0)
@named sensor = FluidSensor(; medium = Water())
@named m = System([connect(cold.port, sensor.port_a), connect(sensor.port_b, steam.port)], t, [], []; systems = [cold, steam, sensor])
sys, sol = simulate(m, 1.0)
@test sol(0.5; idxs = sys.sensor.T) ≈ 375 rtol = 1.0e-4
@test sol(0.5; idxs = sys.sensor.rho) ≈ 498.521 rtol = 1.0e-4

# The water behind the valve has no state at the pressure of the sensor, and far more of the substance; the sensor shows only what passes
medium = WithTraces(Water(); A = 1.0e-3)
@named a = PressureBoundary(; medium, p = 2.0e7, T = 600.0, C = [1.0e-12])
@named b = PressureBoundary(; medium, p = 1.5e7, T = 616.0, C = [1.0e6])
@named sensor = FluidSensor(; medium)
@named valve = Valve(; medium, flow = LinearFlow(5.0e6))
@named m = System([connect(a.port, sensor.port_a), connect(sensor.port_b, valve.port_a), connect(valve.port_b, b.port)], t, [], []; systems = [a, b, sensor, valve])
sys, sol = simulate(m, 1.0)
@test final(sol, sys.sensor.T) ≈ 600 && final(sol, sys.sensor.C[1]) ≈ 1.0e-12
@test final(sol, sys.sensor.V_flow) ≈ 1 / 675.118 rtol = 1.0e-4

# A sensor opens a valve: water that warms from 300 to 350 K lets more through
water = Water()
@named a = PressureBoundary(; medium = water, p = 3.0e5, T = 310.0 + 20 * t)
@named b = PressureBoundary(; medium = water, p = 2.0e5, T = 300.0)
@named probe = FluidSensor(; medium = water)
@named valve = Valve(; medium = water, flow = LinearFlow(1.0e5), opening = max(0, min(1, (probe.T - 300) / 50)))
@named m = System([connect(a.port, probe.port_a), connect(probe.port_b, valve.port_a), connect(valve.port_b, b.port)], t, [], []; systems = [a, b, probe, valve])
sys, sol = simulate(m, 1.0)
@test sol(0.0; idxs = sys.valve.m_flow) ≈ 0.2 && sol(1.0; idxs = sys.valve.m_flow) ≈ 0.6
