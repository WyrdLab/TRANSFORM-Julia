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
# A thicker wall with a cooler outside gives the water less heat
@test final(sol_thicker, sys.pipe.pipe.T[n]) < final(sol, sys.pipe.pipe.T[n])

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
