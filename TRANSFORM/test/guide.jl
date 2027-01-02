# Runs the code of docs/guide.md from top to bottom, then checks what it built
include("setup.jl")
page = read(joinpath(@__DIR__, "..", "..", "docs", "guide.md"), String)
blocks = [m[1] for m in eachmatch(r"```julia\n(.*?)```"s, page)]
@test length(blocks) >= 8
for block in blocks
    include_string(@__MODULE__, block)
end

@test SciMLBase.successful_retcode(sol)
@test SciMLBase.successful_retcode(sol_thicker)
@test 300 < final(sol, sys.pipe.pipe.T[n]) < 350
heat = sol[sys.pipe.pipe.Q_flow[1]][end]
@test heat > 0
@test heat ≈ -sol[sys.pipe.wall.Q_flow_r[1, 1]][end] # outward there
# The steam has become water at the temperature of the wall
@test SciMLBase.successful_retcode(sol_c)
@test final(sol_c, sys_c.condenser.T[1]) ≈ saturation_temperature(final(sol_c, sys_c.condenser.p[1]))
@test 380 < final(sol_c, sys_c.condenser.T[n]) < 450
@test final(sol_c, sys_c.condenser.m_flow[n + 1]) ≈ 0.05 rtol = 1.0e-3
@test final(sol_d, sys_d.line.C[5, 1]) ≈ 2.0e-3 rtol = 2.0e-3
@test final(sol_d, sys_d.line.C[5, 2]) == 0
@test SciMLBase.successful_retcode(sol_t)
@test sol_t(3.0, idxs = sys_t.tripped.m_flow) > 5 && abs(final(sol_t, sys_t.tripped.m_flow)) < 1.0e-5
@test 0 < final(sol_t, sys_t.flywheel.w) < 100
@test SciMLBase.successful_retcode(sol_x) && 50.0e3 < final(sol_x, sys_x.cooler.Q_flow) < 2000 * 50
# The heat of the rod passes the film, and its middle is hotter than the coolant by q r / 2 alpha and q (r^2 - r_cell^2) / 4 lambda
@test SciMLBase.successful_retcode(sol_r)
@test sum(final(sol_r, sys_r.rod.port_b1.Q_flow)) ≈ -sum(power((k - 0.5) / 10) for k in 1:10) * pi * 0.004^2 * 0.2 rtol = 1.0e-4
hottest, q_hot = final(sol_r, sys_r.rod.T[1, 1, 5]), power(0.45)
surface = 580 + q_hot * 0.004 / 2 / 3.0e4
@test hottest ≈ surface + q_hot * 0.004^2 * (1 - 0.2^2 / 2) / 4 / TRANSFORM.solid_conductivity(UO2(), (hottest + surface) / 2) rtol = 0.02
# The boiler makes steam, and the heater is as large as in the book (Cengel, example 11-8: 108 m of 15 mm)
@named boiler_feed = MassFlowSource(medium = water, m_flow = 0.3, T = 440.0)
@named boiler_hot = MassFlowSource(medium = water, m_flow = 5.0, T = 570.0)
@named boiler_out = PressureBoundary(medium = water, p = 1.0e6, T = 440.0)
@named boiler_return = PressureBoundary(medium = water, p = 1.5e7, T = 560.0)
@named boiling = System(
    [
        connect(boiler_feed.port, boiler.port_a_tube), connect(boiler.port_b_tube, boiler_out.port),
        connect(boiler_hot.port, boiler.port_a_shell), connect(boiler.port_b_shell, boiler_return.port),
    ], t, [], []; systems = [boiler, boiler_feed, boiler_hot, boiler_out, boiler_return]
)
s, r = simulate(boiling, 300.0)
@test final(r, s.boiler.Q_flow_tube) ≈ 0.3 * (final(r, s.boiler.tube.pipe.h[end]) - enthalpy(water, 1.0e6, 440.0)) rtol = 1.0e-3
@test final(r, s.boiler.tube.pipe.h[end]) > 1.0e6 # it boils from 0.763e6
@test area / (π * 0.015) ≈ 108 rtol = 0.01
# The plant: the steam generator takes the power of the core and the pump, and opening the turbine raises it
@test SciMLBase.successful_retcode(sol_p)
power(time) = sol_p(time; idxs = sys_p.core.kinetics.Q_total)
@test sol_p(990.0; idxs = sys_p.generator.Q_flow) ≈ power(990.0) + sol_p(990.0; idxs = sys_p.main_pump.W) rtol = 1.0e-3
@test power(3000.0) / power(990.0) ≈ 1.043 atol = 0.005
@test sol_p(990.0; idxs = sys_p.grid.port.W) ≈ 36.64e6 rtol = 0.005
@test sol_p(3000.0; idxs = sys_p.grid.port.W) / sol_p(990.0; idxs = sys_p.grid.port.W) ≈ 1.067 atol = 0.005
@test abs(sol_p(3000.0; idxs = sys_p.core.kinetics.rho_total)) < 1.0e-5
# A thicker wall with a cooler outside gives the water less heat
@test final(sol_thicker, sys.pipe.pipe.T[n]) < final(sol, sys.pipe.pipe.T[n])

# The controller brings the tank to its new pressure
@test sol_kept(49.0; idxs = sys_kept.tank.p) ≈ 3.0e5 rtol = 1.0e-3
@test sol_kept[sys_kept.tank.p][end] ≈ 5.0e5 rtol = 1.0e-3

# The tank empties its first content exponentially
@named with_tank = System([connect(feed.port, tank.port_a), connect(tank.port_b, drain.port)], t, [], []; systems = [feed, tank, drain])
s, r = simulate(with_tank, 100.0)
@test final(r, s.tank.T) ≈ 320 - 20 * exp(-100 / (0.1 * 992.5)) atol = 0.05

# The correlation from the guide, and the other variants, in a pipe that runs
for p in (pipe2, pipe3)
    medium = p === pipe2 ? LinearLiquid() : water
    @named a = MassFlowSource(; medium, m_flow = 0.5, T = 300.0)
    @named b = PressureBoundary(; medium, p = 2.0e5, T = 300.0)
    @named hot = FixedTemperature(T = 350.0)
    @named m = System([connect(a.port, p.port_a), connect(p.port_b, b.port), connect(hot.port, p.heat_port)], t, [], []; systems = [a, b, hot, p])
    local s, r = simulate(m, 200.0)
    @test 305 < final(r, getproperty(s, nameof(p)).T[1]) < 350
end
# The condenser gives its heat to the river, and the pressure is where the two are in balance
@test SciMLBase.successful_retcode(sol_v)
@test final(sol_v, sys_v.shell.level) ≈ 0.4 atol = 0.01 # as much is taken out as comes in
warmer = temperature(water, 1.0e5, final(sol_v, sys_v.tubes.port_b.h_outflow)) - 290
@test warmer ≈ 5 * (2.4e6 - TRANSFORM.saturation_state(water, final(sol_v, sys_v.shell.p)).h_l) / (300 * 4184) rtol = 0.01
# The pump whose speed is left open brings the water to the pressure asked for
@named a = PressureBoundary(; medium = water, p = 3.5e5, T = 300.0)
@named b = MassFlowSource(; medium = water, m_flow = -40.0, T = 300.0)
@named m = System([connect(a.port, regulated.port_a), connect(regulated.port_b, b.port), wanted], t, [], []; systems = [a, b, regulated])
sys_r, sol_r = simulate(m, 1.0)
@test final(sol_r, sys_r.regulated.port_b.p) ≈ 6.0e5
@test 0.85 < final(sol_r, sys_r.regulated.speed) < 1

# The riser makes steam, and the salt loses tritium to a wall that has none
@named below = MassFlowSource(medium = water, m_flow = 2, h = 1.25e6)
@named above = PressureBoundary(medium = water, p = 7.0e6, h = 1.3e6)
s, r = simulate(System([connect(below.port, riser.port_a), connect(riser.port_b, above.port)], t, [], []; systems = [riser, below, above], name = :m), 60.0)
@test final(r, s.riser.port_b.h_outflow) ≈ 1.25e6 + 4 * 4.0e4 / 2 rtol = 1.0e-5
@named inlet = MassFlowSource(medium = salt, m_flow = 0.5, T = 900.0, C = 1.0e-6)
@named outlet = PressureBoundary(medium = salt, p = 2.0e5, T = 900.0, C = 1.0e-6)
@named clean = FixedConcentration(C = 0, n = 5)
s, r = simulate(System([connect(inlet.port, loop_pipe.port_a), connect(loop_pipe.port_b, outlet.port), connect(clean.port, loop_pipe.mole_tritium)], t, [], []; systems = [loop_pipe, inlet, outlet, clean], name = :m), 60.0)
@test 0.9 < final(r, s.loop_pipe.C[5, 1]) / 1.0e-6 < 0.999

# The salt takes up the power, and the precursors reach the end of the line after they have decayed on the way
salt = FLiBe()
heated = sol_f(100.0; idxs = sys_f.salt_line.h[1]) - enthalpy(salt, 2.0e5, 900.0)
@test heated ≈ 1.0e6 / 50 rtol = 0.03 # the decays later on give the rest
@test 0 < final(sol_f, sys_f.salt_line.C[6, 1]) < final(sol_f, sys_f.salt_line.C[1, 1])
# Half of the xenon goes to the filter, and the rest decays for K m / V
V_off = 1.0e-3 * (8.31446261815324 / 4.002602e-3) * 300 / (1.0e5 + 100)
@test final(sol_g, sys_g.charcoal.C[6, 1]) ≈ 0.5e16 * exp(-log(2) / 32760 * 0.5 * 2000 / V_off) rtol = 1.0e-5
