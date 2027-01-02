# Controllers and what remembers, against Dymola's results of TRANSFORM's own tests (TRANSFORMTest.Controls and Blocks), some of which its authors also checked by hand.
using TRANSFORM, ModelingToolkit, OrdinaryDiffEqBDF, Test
using ModelingToolkit: t_nounits as t, D_nounits as D
import TRANSFORM.Fluid: AbstractPumpHead, pump_head

# The system of these parts with the outputs `watch`, at the times `at`
function outputs(eqs, parts, watch, at; vars = [], start = [], options...)
    @named all_parts = System(eqs, t, vars, []; systems = parts)
    sys = mtkcompile(all_parts)
    sol = solve(ODEProblem(sys, start, (0.0, maximum(at))), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, options...)
    @test sol.retcode == ReturnCode.Success
    return [sol(x; idxs = y) for x in at, y in watch]
end

@testset "starts and limits of the integral" begin
    measurement = 0.2 + 0.1t
    @named pi = Controller(; setpoint = 1, measurement, k = 2, Ti = 4, bias = 0.5, y_start = 3)
    @named pid = Controller(; setpoint = 1, measurement, k = 2, Ti = 4, Td = 2, bias = 0.5, y_start = 3)
    @named pid_error = Controller(; setpoint = 1, measurement, k = -2, Ti = 4, Td = 2, setpoint_weight_D = 1, y_start = 3)
    y = outputs(Equation[], [pi, pid, pid_error], [pi.y, pid.y, pid_error.y], [0, 0.1, 0.5, 1, 2])
    @test y ≈ [3 3 3; 3.01975012 2.86230111 3.13769889; 3.09375 2.72656035 3.27343965; 3.17499995 2.77770185 3.22229815; 3.29999995 2.90001774 3.09998226] rtol = 3.0e-5

    u_s, u_m = 4 - 0.05t, 0.2 + 0.01t
    @named p = Controller(; setpoint = 0.5u_s, measurement = 3u_m, k = -2, bias = 1)
    @named level_pi = Controller(; setpoint = 0.5u_s, measurement = 3u_m, k = 3, Ti = 40, bias = 0.5, y_start = 5)
    @named reverse = Controller(; setpoint = u_s, measurement = u_m, k = -1.5, Ti = 25, bias = -1, I_start = 20 / 25)
    @named drain = Hysteresis(; low = 1, high = 3)
    @variables level(t) = 2.0
    eqs = [drain.signal ~ level, 2D(level) ~ 0.1 - ifelse(drain.y > 0, 0.3, 0.02)]
    y = outputs(eqs, [p, level_pi, reverse, drain], [p.y, level_pi.y, reverse.y, level, drain.y], [0, 30, 60, 120]; vars = [level])
    @test y[:, 1:2] ≈ [-1.8 5.0; 1.5 1.34375; 4.8 -6.025; 11.4 -31.9] rtol = 1.0e-6
    @test y[:, 3] ≈ [-7.9, -10.42, -9.7, 1.46] rtol = 1.0e-6
    @test y[:, 4] ≈ [2.0, 2.5, 1.6, 1.2] rtol = 1.0e-6
    @test y[:, 5] == [0, 1, 0, 0]
end

@testset "a loop of a controller and a plant" begin
    # Plant 1 / ((10 s + 1)(2 s + 1)), a step of the set point at 1 s and of the load at 40 s
    vars = @variables x(t) = 0.0 v(t) = 0.0
    for (k, side) in ((5, 1), (-5, -1))
        @named pid = Controller(; setpoint = ifelse(t < 1, 0, 1), k, Ti = 10, Td = 1.5, y_min = -1000, y_max = 1000)
        eqs = [pid.measurement ~ x, D(x) ~ v, 20D(v) + 12v + x ~ side * pid.y + ifelse(t < 40, 0, -2)]
        y = outputs(eqs, [pid], [x], [2, 3, 5, 10, 45, 80]; vars, tstops = [1, 40])
        @test vec(y) ≈ [0.096800074, 0.290551454, 0.67067194, 1.06451392, 0.745031416, 0.994823515] rtol = 1.0e-5
    end
    # A limit, which the output of a plain integral would only leave late
    @named limited = Controller(; setpoint = ifelse(t < 50, 1, 0), k = 2, Ti = 5, y_min = 0, y_max = 0.5)
    y = outputs([limited.measurement ~ x, 10D(x) ~ limited.y - x], [limited], [x, limited.y, limited.integral], [49, 53, 80]; vars = [x], tstops = [50])
    @test y[1, 1] ≈ 0.5 * (1 - exp(-4.9)) rtol = 1.0e-4
    @test y[:, 2] ≈ [0.5, 0, 0] atol = 1.0e-4
    @test y[1, 3] ≈ 0.2 * (1 - exp(-49 / 4.5)) - 0.05 / (1 - 4.5 / 10) * (exp(-4.9) - exp(-49 / 4.5)) rtol = 1.0e-6 # it follows the limit: 4.5 dI/dt + I = 0.2 - 0.05 exp(-t / 10)
    # A steady start, also at a limit and behind a switch that the signal turns on at once
    @variables z(t)
    for (limit, level, integral) in ((Inf, 3, 1.5), (1, 1, 0.3))
        @named switch = Hysteresis(; signal = 2, low = 0, high = 1)
        @named steady = Controller(; setpoint = 3, k = 2, Ti = 5, y_max = limit, y_start = :steady, on = switch.y)
        @named held = System([steady.measurement ~ z, 10D(z) ~ steady.y - z], t, [z], []; systems = [switch, steady], initialization_eqs = [D(z) ~ 0])
        sys = mtkcompile(held)
        sol = solve(ODEProblem(sys, [], (0.0, 20.0); guesses = [z => 0.5, sys.steady.integral => 0.0]), FBDF())
        @test sol.retcode == ReturnCode.Success && sol.t[end] == 20
        @test all(≈(level; rtol = 1.0e-6), sol[z]) && all(≈(integral; rtol = 1.0e-6), sol[sys.steady.integral])
    end
end

@testset "slope and limits" begin
    @named slope = Controller(; setpoint = 3t, measurement = 0, k = 2, Td = 0.5, Nd = 4, setpoint_weight = 0, setpoint_weight_D = 1)
    @named without = Controller(; setpoint = 500, measurement = 499 + 0.3t, k = 2, Ti = 40, Td = 0, y_max = 10)
    y = outputs(Equation[], [slope, without], [slope.y, without.y], [0, 0.1, 1, 10])
    @test y[:, 1] ≈ [2 * 0.5 * 3 * (1 - exp(-8x)) for x in (0, 0.1, 1, 10)] rtol = 1.0e-6 atol = 1.0e-9
    @test y[:, 2] ≈ [2 * (1 - 0.3x + (x - 0.15x^2) / 40) for x in (0, 0.1, 1, 10)] rtol = 1.0e-5
    @named none = Controller(; setpoint = ifelse(t < 1, 0, 1), measurement = 0, Td = 0, setpoint_weight_D = 1, y_min = Input())
    @test maximum(outputs([none.y_min ~ -t], [none], [none.y], 1:0.001:1.1; tstops = [1])) ≈ 1
    # Parameters that are changed after the compilation
    @named m = System(Equation[], t; systems = [without])
    sys = mtkcompile(m)
    @test solve(ODEProblem(sys, [sys.without.y_max => 1.5], (0.0, 1.0)), FBDF())[sys.without.y][1] ≈ 1.5
end

# The curve that TRANSFORM's feed forward puts through three points
struct ThreePoints <: AbstractPumpHead
    c::Vector{Float64}
    ThreePoints(q, h) = new([q .^ 0 q q .^ 2] \ h)
end
TRANSFORM.Fluid.pump_head(p::ThreePoints, V_flow::Real, speed::Real) = p.c[1] * speed^2 + p.c[2] * speed * V_flow + p.c[3] * V_flow^2

@testset "feed forward" begin
    from_rest = ThreePoints([0, 0.0012, 0.002], [50, 30, 8])
    @test 1450pump_speed(from_rest, 1.5, 1.2e5, 900) ≈ 1370.32031 rtol = 1.0e-5
    @test pump_speed(from_rest, 0.0, 0.0, 900) ≈ 0 atol = 1.0e-7
    curve = HeadCurve([0, 0.01, 0.02, 0.03], [52, 50, 41, 25])
    for (m_flow, speed) in ((5, 0.3), (18, 1), (30, 1.4))
        @test pump_speed(curve, m_flow, pump_head(curve, m_flow / 850, speed) * 850 * 9.80665, 850) ≈ speed rtol = 1.0e-10
    end
    @test valve_opening(0.25, quadratic_opening) ≈ 0.5
    @test valve_opening(equal_percentage(0.7), equal_percentage) ≈ 0.7
    @test valve_opening.([-1, 0, 1, 2]) == [0, 0, 1, 1]
end
