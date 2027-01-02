# All parts together: a pump drives borated water round a heated pipe, a volume, a valve and a cooled pipe. A reservoir at a side
# branch sets the pressure. After 1000 s heater and pump fade in 20 s, and the water comes to rest.
include("setup.jl")
medium = WithTraces(Water(); boron = 1.0e-3)
geometry = StraightPipe(diameter = 0.03, length = 5.0)
start = FixedStart(p = 5.0e6, T = 400.0, C = 1.0e-3)
n = 4
running = max(0.0, min(1.0, 1 - (t - 1000) / 20))
@named pump = Pump(; medium, head = QuadraticHead(V_flow = 1.0e-3, head = 30.0), efficiency = 0.6, speed = running)
@named heater = GenericPipe(; medium, geometry, n, start, pressure_at_b = false, heat_transfer = BoilingTube())
@named top = MixingVolume(; medium, V = 0.02, n = 3, start)
@named valve = Valve(; medium, flow = LiquidFlow(flow_area(m_flow = 1.0, dp = 1.0e5, rho = 900.0)))
@named cooler = GenericPipe(; medium, geometry, n, start, heat_transfer = ConstantCoefficient(5000.0))
@named bottom = MixingVolume(; medium, V = 0.01, start)
@named branch = Valve(; medium, flow = LinearFlow(1.0e3))
@named reservoir = PressureBoundary(; medium, p = 5.0e6, T = 400.0, C = 1.0e-3)
@named heat = FixedHeatFlow(; Q_flow = 2.0e5 / n * running, n)
@named cold = FixedTemperature(; T = 350.0, n)
eqs = [
    connect(pump.port_b, heater.port_a), connect(heater.port_b, top.port_1), connect(top.port_2, valve.port_a),
    connect(valve.port_b, cooler.port_a), connect(cooler.port_b, bottom.port_1), connect(bottom.port_2, pump.port_a),
    connect(reservoir.port, branch.port_a), connect(branch.port_b, top.port_3),
    connect(heat.port, heater.heat_port), connect(cold.port, cooler.heat_port),
]
@named loop = System(eqs, t, [], []; systems = [pump, heater, top, valve, cooler, bottom, branch, reservoir, heat, cold])
sys, sol = simulate(loop, 2000.0; tol = 1.0e-6)
at(time, x) = sol(time; idxs = x)
heat_out(time) = -sum(at(time, sys.cooler.heat_port.Q_flow[i]) for i in 1:n)

# Steady: the cooler takes the heat and the work of the pump, whose pressure rise is the loss of the rest
@test heat_out(999.0) ≈ 2.0e5 + at(999.0, sys.pump.W) rtol = 1.0e-5
@test at(999.0, sys.pump.m_flow) ≈ at(999.0, sys.cooler.m_flow[n + 1]) rtol = 1.0e-5
V_flow = at(999.0, sys.pump.V_flow)
@test at(999.0, sys.pump.dp) ≈ at(999.0, sys.pump.rho) * 9.80665 * (60 - 30 * (V_flow / 1.0e-3)^2) rtol = 1.0e-3
@test at(999.0, sys.top.T - sys.bottom.T) ≈ 2.0e5 / at(999.0, sys.pump.m_flow) / 4340 rtol = 0.02 # cp at 440 K
# At rest: the cooler is cold, the heater stays hot, and the boron is where it was
@test abs(final(sol, sys.pump.m_flow)) < 1.0e-6
@test final(sol, sys.pump.W) < 1.0e-12 # W; not always exactly 0, by rounding
@test final(sol, sys.cooler.T[2]) ≈ 350 atol = 0.01
@test final(sol, sys.heater.T[n]) > 440
@test all(isapprox.(sol[sys.top.C[1]], 1.0e-3; rtol = 1.0e-5))
