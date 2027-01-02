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
    early = ifelse(t < 1.5, 1.5 - t, ifelse(t < 5, (t - 3) * (3.9 - t), t - 8))
    @named latch = Hysteresis(; signal = pulse, low = -Inf, high = 0)
    @named hold = TrackHold(; signal = 2t - 0.1t^2, trigger = pulse)
    @named switch = SwitchHold(; at_rise = 2t - 0.1t^2, at_fall = 3 - 0.7t, trigger = pulse)
    @variables total(t) = 0.0
    y = outputs([D(total) ~ ifelse(early > 0, 1, 0)], [latch, hold, switch], [latch.y, hold.y, switch.y, total], [0, 3.5, 5, 7.5, 10]; vars = [total], dtmax = 0.05, tstops = [1.5, 4, 5])
    @test y[:, 1] == [0, 1, 1, 1, 1]
    @test y[:, 2] ≈ [0, 5.511, 7.5, 9.1, 9.1] rtol = 1.0e-5
    @test y[:, 3] ≈ [3, 5.511, 0.2, 9.1, 9.1] rtol = 1.0e-5
    @test y[:, 4] ≈ [0, 2, 2.4, 2.4, 4.4] rtol = 1.0e-3

    input = min(1, max(-1, 10 * ifelse(t < 5, (t - 1) * (3 - t), (t - 7) * (9 - t))))
    slope = cos(2π * t / 8)
    @named rising = Stopwatch(; signal = max(input, -slope))
    @named falling = Stopwatch(; signal = max(input, slope))
    y = outputs(Equation[], [rising, falling], [rising.y, falling.y], [1, 3.5, 7, 9.5, 13, 16]; dtmax = 0.1)
    @test y ≈ [1 1; 3.5 0.5; 1 4; 0.5 6.5; 4 3; 2 6] rtol = 1.0e-5
end
