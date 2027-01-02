# Switches, holds and controllers that go on and off, against Dymola's results of TRANSFORM's own tests (TRANSFORMTest.Controls and Blocks), some of which its authors also checked by hand.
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

@testset "switching on and off" begin
    # The measurement keeps the controllers off for 100 s. Then the integral starts from 0
    u_m = ifelse(t < 100, 90, 70)
    @named on = Hysteresis(; signal = 80 - u_m, low = -5, high = 5)
    @named on_4 = Hysteresis(; signal = 75 - u_m, low = -4, high = 4, min_off = 20)
    @named a = Controller(; setpoint = 80 / 80, measurement = u_m / 100, k = 2, Ti = 50, bias = 0.1, y_max = 1000, y_min = 0, on = Input())
    @named b = Controller(; setpoint = 75 / 75, measurement = u_m / 90, k = 3, Ti = 40, y_max = 1000, y_min = 0, on = Input())
    y = outputs([a.on ~ on.y, b.on ~ on_4.y], [on, on_4, a, b], [a.y, b.y], [50, 120, 200]; tstops = [100])
    @test y ≈ [0 0; 0.94 1; 1.9 2.33333325] rtol = 1.0e-5

    e = 0.3 + 2sin(2π * t / 10)
    @named cooling_on = Hysteresis(; signal = e, low = -0.4, high = 1.2)
    @named timer_on = Hysteresis(; signal = e, low = -0.4, high = 1.2, min_off = 5.4)
    @named heating_on = Hysteresis(; signal = -e, low = -0.4, high = 1.2)
    @named cooling = Controller(; setpoint = 20, measurement = 20 + e, k = -3, y_min = -50, y_max = 50, on = Input())
    @named timer = Controller(; setpoint = 20, measurement = 20 + e, k = -3, y_min = -50, y_max = 50, on = Input())
    @named heating = Controller(; setpoint = 20, measurement = 20 + e, k = 2, y_min = -50, y_max = 50, on = Input())
    Y = @variables Y1(t) = 0.0 Y2(t) = 0.0 Y3(t) = 0.0
    eqs = [cooling.on ~ cooling_on.y, timer.on ~ timer_on.y, heating.on ~ heating_on.y, D(Y1) ~ cooling.y, D(Y2) ~ timer.y, D(Y3) ~ heating.y]
    y = outputs(eqs, [cooling_on, timer_on, heating_on, cooling, timer, heating], [Y; timer.y], [5, 10, 12, 18, 25]; vars = Y, dtmax = 0.2)
    @test y ≈ [21.9084969 0 0 0; 21.8166847 -0.151804268 8.38688087 0; 28.5249901 5.65820074 8.33115101 6.60633898; 43.6333656 20.7665768 13.5190983 0; 65.5418625 41.7767715 16.662302 0.9] rtol = 1.0e-4

    # Two volumes with a heater whose heat counts as negative output
    surroundings = ifelse(t < 2000, 307, ifelse(t < 4000, 315, 304))
    T = @variables T1(t) = 312.0 T2(t) = 312.0
    @named on_1 = Hysteresis(; signal = 310 - T1, low = -1, high = 1)
    @named on_2 = Hysteresis(; signal = 310 - T2, low = -1, high = 1, min_off = 1000)
    @named heater_1 = Controller(; setpoint = 310, measurement = T1, k = -1, y_min = -2.1, y_max = 0, on = on_1.y)
    @named heater_2 = Controller(; setpoint = 310, measurement = T2, k = -1, y_min = -2.1, y_max = 0, on = on_2.y)
    eqs = [5000D(T1) ~ 10 * (surroundings - T1) - 20heater_1.y, 5000D(T2) ~ 10 * (surroundings - T2) - 20heater_2.y]
    y = outputs(eqs, [on_1, on_2, heater_1, heater_2], [T1, heater_1.y, T2, heater_2.y], [999, 3000, 5000, 6000]; vars = T, tstops = [2000, 4000], dtmax = 50)
    @test y[2:4, :] ≈ [314.208557 0 314.208221 0; 308.025635 -1.97436845 308.025635 -1.97436869; 308.000061 -1.9999361 308.000061 -1.9999361] rtol = 2.0e-6
    @test y[1, 3:4] ≈ [307 + 5exp(-999 / 500), 0] rtol = 1.0e-6

    # A jump of the integral
    @named jumps = Controller(; setpoint = 1, measurement = 0, k = 2, Ti = 10, bias = 1, reset_when = t - 4, reset_to = 0.5)
    @test vec(outputs(Equation[], [jumps], [jumps.y], [3, 5, 9])) ≈ [3.6, 1.7, 2.5] rtol = 1.0e-6
end

@testset "what remembers" begin
    pulse = ifelse(t < 4, t - 3.3, t - 7)
    early = ifelse(t < 1.5, 1.5 - t, ifelse(t < 5, (t - 3) * (4.4 - t), t - 8))
    @named latch = Hysteresis(; signal = pulse, low = -Inf, high = 0)
    @named hold = TrackHold(; signal = 2t - 0.1t^2, trigger = pulse)
    @named switch = SwitchHold(; at_rise = 2t - 0.1t^2, at_fall = 3 - 0.7t, trigger = pulse)
    @variables total(t) = 0.0
    y = outputs([D(total) ~ ifelse(early > 0, 1, 0)], [latch, hold, switch], [latch.y, hold.y, switch.y, total], [0, 3.5, 5, 7.5, 10]; vars = [total], dtmax = 0.05, tstops = [1.5, 4, 5])
    @test y[:, 1] == [0, 1, 1, 1, 1]
    @test y[:, 2] ≈ [0, 5.511, 7.5, 9.1, 9.1] rtol = 1.0e-5
    @test y[:, 3] ≈ [3, 5.511, 0.2, 9.1, 9.1] rtol = 1.0e-5
    @test y[:, 4] ≈ [0, 2, 2.9, 2.9, 4.9] rtol = 1.0e-3

    input = min(1, max(-1, 10 * ifelse(t < 5, (t - 1) * (3 - t), (t - 7) * (9 - t))))
    slope = cos(2π * t / 8)
    @named rising = Stopwatch(; signal = max(input, -slope))
    @named falling = Stopwatch(; signal = max(input, slope))
    y = outputs(Equation[], [rising, falling], [rising.y, falling.y], [1, 3.5, 7, 9.5, 13, 16]; dtmax = 0.1)
    @test y ≈ [1 1; 3.5 0.5; 1 4; 0.5 6.5; 4 3; 2 6] rtol = 1.0e-5
end

@testset "when a switch changes" begin
    @variables x(t) = 0.0
    time_on(part, parts, span; options...) = (
        @named m = System([D(x) ~ part.y], t, [x], []; systems = parts);
        sol = solve(ODEProblem(mtkcompile(m), [], span), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, options...);
        @test sol.retcode == ReturnCode.Success;
        @test length(sol.t) < 300;
        sol[x][end]
    )
    # A signal that comes to a threshold and stays there changes nothing
    @named a = Hysteresis(; signal = min(t, 1), low = 0, high = 1)
    @named b = Hysteresis(; signal = max(2 - t, 1), low = 1, high = 1.5)
    @test time_on(a, [a, b], (0.0, 3.0); tstops = [1]) == 0
    @test time_on(b, [a, b], (0.0, 3.0); tstops = [1]) ≈ 3
    # The rest counts from when it went off, or from the start of the run
    @named a = Hysteresis(; signal = ifelse(t < 10, 1, ifelse(t < 11, -1, 3)), low = 0, high = 2, min_off = 5)
    @test time_on(a, [a], (0.0, 20.0); tstops = [10, 11]) ≈ 9 rtol = 1.0e-6
    @named a = Hysteresis(; signal = 3, low = 0, high = 2, min_off = 5)
    @test time_on(a, [a], (10.0, 20.0)) ≈ 5 rtol = 1.0e-6
    # Switches that hang on each other change together, in any order
    @named a = Hysteresis(; signal = ifelse(t < 1, 0, 2), low = 0.5, high = 1)
    @named b = Hysteresis(; signal = a.y, low = 0.2, high = 0.8)
    @named c = Hysteresis(; signal = b.y, low = 0.2, high = 0.8)
    for parts in ([a, b, c], [c, b, a])
        @test time_on(c, parts, (0.0, 5.0); tstops = [1]) ≈ 4 rtol = 1.0e-6
    end
    # What a switch turns on at the start starts as if it had been on; the second run of a problem is like the first
    @named a = Hysteresis(; signal = 2 - t, low = 0, high = 1)
    @named pi = Controller(; setpoint = 1, measurement = 0, k = 2, Ti = 4, y_start = 0.5, on = a.y)
    @named m = System([D(x) ~ pi.y], t, [x], []; systems = [a, pi])
    sys = mtkcompile(m)
    problem = ODEProblem(sys, [], (0.0, 3.0))
    for _ in 1:2
        sol = solve(problem, FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test sol[sys.pi.y][1] ≈ 0.5 && sol[sys.a.y][1] == 1 && sol[sys.a.y][end] == 0
        @test sol[x][end] ≈ 0.5 * 2 + 2 * 2^2 / 8 rtol = 1.0e-5
    end
end

@testset "switches that hang on each other find their values together" begin
    @variables x(t) = 0.0
    run(eqs, parts, span, solver = FBDF(); options...) = (
        @named m = System(eqs, t; systems = parts);
        sys = mtkcompile(m);
        sol = solve(ODEProblem(sys, [], span), solver; reltol = 1.0e-8, abstol = 1.0e-8, options...);
        @test sol.retcode == ReturnCode.Success;
        (sol, sys)
    )
    for solver in (FBDF(), QNDF())
        # The signal leaves a threshold where it was before, and the last moment of a run
        @named a = Hysteresis(; signal = max(0, t - 1), low = -1, high = 0)
        @test run([D(x) ~ a.y], [a], (0.0, 5.0), solver; tstops = [1])[1][x][end] ≈ 4 rtol = 1.0e-7
        @named a = Hysteresis(; signal = ifelse(t < 1, 0, 2), low = 0.5, high = 1)
        @named b = Hysteresis(; signal = a.y, low = 0.2, high = 0.8)
        sol, sys = run([D(x) ~ b.y], [b, a], (0.0, 1.0), solver; tstops = [1])
        @test sol[sys.b.y][end] == 1
        # A late start, and a step given by hand
        @named a = Hysteresis(; signal = t - 1.0e8 - 1, low = -1, high = 0)
        @test run([D(x) ~ a.y], [a], (1.0e8, 1.0e8 + 5), solver)[1][x][end] ≈ 4 rtol = 1.0e-7
        @named a = Hysteresis(; signal = min(t, 1), low = 0, high = 1)
        @test length(run([D(x) ~ a.y], [a], (0.0, 5.0), solver; adaptive = false, dt = 0.4, tstops = [1.0])[1].t) < 30
    end
    # In no order of the parts the latch sees the difference between two switches that change together
    @named a = Hysteresis(; signal = t^2 - 2, low = -0.5, high = 0)
    @named b = Hysteresis(; signal = a.y, low = 0.2, high = 0.8)
    @named latch = Hysteresis(; signal = a.y - b.y, low = -Inf, high = 0.5)
    for parts in ([a, b, latch], [a, latch, b], [latch, b, a])
        @test run([D(x) ~ latch.y], parts, (0.0, 5.0); dt = 2)[1][x][end] == 0
    end
    # What is held or reset at the moment when a switch changes is the value after it
    @named a = Hysteresis(; signal = t, low = 0.5, high = 1)
    @named track = TrackHold(; signal = a.y, trigger = t - 1)
    @named hold = SwitchHold(; at_rise = a.y, at_fall = -1, trigger = t - 1)
    @named reset = Controller(; setpoint = 0, measurement = 0, Ti = 2, reset_when = t - 1, reset_to = a.y)
    for parts in ([a, track, hold, reset], [track, hold, reset, a])
        sol, sys = run([D(x) ~ track.y], parts, (0.0, 5.0))
        @test sol(4.0; idxs = [sys.a.y, sys.track.y, sys.hold.y, sys.reset.y]) ≈ ones(4) rtol = 1.0e-6
        @test sol[sys.track.y][[1, end]] ≈ [0, 1] && sol[x][end] ≈ 4
    end
    # A switch moves nothing of the others, and a signal that rests exactly on a threshold is no event
    @variables w(t) = 1.0
    moving = D(w) ~ -w
    @named other = Hysteresis(; signal = t, low = 1, high = 2)
    @named track = TrackHold(; signal = t, trigger = t - 1)
    @named hold = SwitchHold(; at_rise = t, at_fall = -1, trigger = t - 1)
    @named reset = Controller(; setpoint = 1, measurement = 0, Ti = 1, reset_when = t - 1, reset_to = 1)
    sol, sys = run([D(x) ~ w, moving], [other, track, hold, reset], (0.0, 5.0))
    @test sol[[sys.track.y, sys.hold.y, sys.reset.y]][end] ≈ [1, 1, 5]
    @named track = TrackHold(; signal = 1, trigger = 1)
    @named reset = Controller(; setpoint = 1, measurement = 0, Ti = 1, reset_when = track.y - 1, reset_to = 1)
    sol, sys = run([D(x) ~ reset.y, moving], [track, reset], (0.0, 5.0))
    @test sol[x][end] ≈ 17.5 && length(sol.t) < 300
    # Times stay exact late in a run
    @named late = Hysteresis(; signal = 2, low = 0, high = 1, min_off = 5)
    @named watch = Stopwatch(; signal = -1)
    sol, sys = run([D(x) ~ late.y, moving], [late, watch], (1.0e7, 1.0e7 + 10))
    @test sol[x][end] ≈ 5 rtol = 1.0e-7
    @test sol[sys.watch.y][end] == 10
    # Two resets together, one to what the other has become
    @named first = Controller(; setpoint = 0, measurement = 0, Ti = 1, reset_when = t - 1, reset_to = 7)
    @named second = Controller(; setpoint = 0, measurement = 0, Ti = 1, reset_when = t - 1, reset_to = first.y)
    for parts in ([first, second], [second, first])
        sol, sys = run([D(x) ~ second.y], parts, (0.0, 2.0))
        @test sol[sys.second.y][end] ≈ 7
    end
    # A reset that causes another, before the hold keeps the value
    @named first = Controller(; setpoint = 0, measurement = 0, Ti = 1, reset_when = t - 1, reset_to = 1)
    @named second = Controller(; setpoint = 0, measurement = 0, Ti = 1, reset_when = first.y - 0.5, reset_to = 7)
    @named held = TrackHold(; signal = second.y, trigger = t - 1)
    for parts in ([first, second, held], [held, second, first])
        sol, sys = run([D(x) ~ held.y], parts, (0.0, 2.0))
        @test sol[sys.held.y][end] ≈ 7 && sol[x][end] ≈ 7
        @test sol(1; idxs = sys.held.y, continuity = :left) == 0
    end
    # An event of the model's own, and a stopwatch on an output that is exactly 0
    @variables z(t) = 0.0
    @named switch = Hysteresis(; signal = z, low = 0.2, high = 0.8)
    @named since = Stopwatch(; signal = switch.y)
    @named m = System([D(z) ~ 0, D(x) ~ switch.y, moving], t, [x, z, w], []; systems = [switch, since], discrete_events = [[1.0] => [z ~ 2.0], [3.0] => [z ~ 0.0]])
    sys = mtkcompile(m)
    sol = solve(ODEProblem(sys, [], (0.0, 5.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops = [1.00001, 3.00001])
    @test sol[x][end] ≈ 2 atol = 1.0e-4
    @test sol[sys.since.y][end] ≈ 2 atol = 1.0e-4
    # Two switches that hang on each other: one helps the other, or they never agree, and the run stops
    for (feedback, retcode) in ((0.5, ReturnCode.Success), (-1, ReturnCode.InitialFailure))
        @named a = Hysteresis(; signal = Input(), low = 0.4, high = 0.6)
        @named b = Hysteresis(; signal = a.y, low = 0.4, high = 0.6)
        @named m = System([D(x) ~ b.y, a.signal ~ t + feedback * b.y], t, [x], []; systems = [a, b])
        sol = solve(ODEProblem(mtkcompile(m), [], (0.0, 2.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test sol.retcode == retcode
        feedback > 0 && @test sol[x][end] ≈ 1.4
    end
end
