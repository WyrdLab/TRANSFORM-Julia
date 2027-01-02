# Signals in time and easing curves, against Dymola's results of TRANSFORMTest.Blocks and Math.Easing_Curves
using TRANSFORM, ModelingToolkit, OrdinaryDiffEqBDF, Test
using ModelingToolkit: t_nounits as t, D_nounits as D

@testset "ramps and decay" begin
    at = [1.5, 2, 4, 6, 8.5, 10.7, 11.5]
    ramps = [
        -200 10 0.5 0.000252551283 0.0010435608 0.109871857 0.5 0.98766017 0.999909699 1
        -1.0e5 10 0.5 5.05102548e-7 2.08712163e-6 0.100019999 0.5 0.999975026 0.999999821 1
        900 10 0.5 5.61225097e-5 0.000231902392 0.102216013 0.5 0.997229993 0.999979913 1
        1.0e-6 10 0.5 0.00999999978 0.0399999991 0.265685439 0.5 0.792893231 0.996399999 1
        -3 4 0.95 0.0213997085 0.0904048234 0.909595191 1 1 1 1
        1 2 0.8 0.133974597 0.5 1 1 1 1 1
    ]
    for (height, duration, rounding, values...) in eachrow(ramps)
        @test [rounded_ramp(x; height, duration, rounding, start = 1) for x in at] ./ height ≈ values atol = 1.0e-7
    end
    @test [rounded_ramp(x; height = -1.0e4, duration = 10, start = 1, keep_slope = true) for x in [0; at]] ./ 1.0e4 ≈
        [-4.98128356e-5, -0.05, -0.1, -0.3, -0.5, -0.75, -0.97, -0.999900341] atol = 1.0e-7
    @test [rounded_ramp(x; height = -5, duration = 10, rounding = 6, start = 1, keep_slope = true) for x in [0; at]] ≈
        [-0.449135929, -0.796539366, -0.935490847, -1.61300027, -2.5, -3.57516837, -4.25575399, -4.44645548] rtol = 1.0e-7
    @test [rounded_ramp(x; duration = 2, rounding = 0) for x in (-1, 0.5, 3)] == [0, 0.25, 1]
    @test [rounded_ramp(x; duration = 0) for x in (-1, 1)] == [0, 1]
    @test [exponential_decay(x; value = 5, rate = 0.4, rest = 0.2, start = 2.5) for x in (0, 3.5, 5, 10)] ≈ [5, 3.68128014, 2.4715178, 1.1991483] rtol = 1.0e-7
    @test [pulse_sine(x; amplitude = 2, f = 0.25, offset = 1, start = 1) for x in (0.5, 2, 4)] ≈ [1, 3, 1]
    @test rounded_ramp(5; height = 10^10, duration = 10) ≈ 5.0e9 # whole numbers
    late = binary_sequence(3; step = 0.1, start = 10000) # each period begins with the level 1 also where rounding is coarse
    @test all(late(x) == 1 for x in switch_times(late, 10010)[1:7:end])
    @test Sequence([0, 1 - 5.0e-13], [0, 1], 1)(1 - 5.0e-13) == 1
    short = Sequence([0, 1 - 2.0^-22], [0, 1], 1; start = 1.0e9) # its last level is two roundings long
    @test short.(switch_times(short, 1.0e9 + 1)) == [0, 1, 0]
    # In a model, with the derivative
    @variables x(t) = 0.0 y(t) v(t)
    table = Table([0, 1, 9], [0, 2, 0])
    for (signal, slope) in (
            (rounded_ramp(t; height = 3, duration = 5, start = 1), 0.7374088), # in the middle the line that touches both arcs, by hand
            (ease(ease_sine, 1, 0, t - 3.5), π / 4), (table(t), -0.25), (binary_sequence(2; step = 1)(t), 0), (smooth_max(t, 3.5, 1.0), 0.5), (smooth_max(t, t, 1 + t), 1.25), (valve_opening(t / 10), 0.1),
        )
        @named changed = System([y ~ signal, v ~ D(y), D(x) ~ v], t, [x, y, v], [])
        sol = solve(ODEProblem(mtkcompile(changed), [], (0.0, 3.5)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8, tstops = [1, 2, 3])
        @test sol[v][end] ≈ slope rtol = 1.0e-6
    end
end

@testset "sequences" begin
    binary = binary_sequence(4; seed = [0, 1, 1, 0], step = 0.4, amplitude = 2, bias = -0.5, start = 0.3, offset = 1.5)
    ternary = ternary_sequence(3; step = 0.2, amplitude = 3, bias = 0.25, start = 0.3, offset = -1)
    cosines = cosine_sequence(; period = 6.4, weights = [1, 0.8, -0.5, 0.05], harmonics = [1, 3, 8, 30], amplitude = 2, bias = 0.3, start = 0.3, offset = 0.5)
    @test [binary(x) for x in 0.35:0.4:6.5] == [0.5, 0.5, 2.5, 0.5, 0.5, 0.5, 2.5, 2.5, 2.5, 2.5, 0.5, 2.5, 0.5, 2.5, 2.5, 0.5]
    @test [ternary(x) for x in 0.35:0.4:6.5] == [2.75, 2.75, -0.25, 2.75, -0.25, -0.25, 2.75, -3.25, 2.75, -0.25, -3.25, -3.25, 2.75, 2.75, 2.75, -0.25]
    for n in 2:15
        # What makes a sequence one of maximum length: one more 1 than 0, and a shifted copy agrees with it at every other place
        s = Int.(binary_sequence(n; step = 1).levels)
        @test length(s) == 2^n - 1 && sum(s) == 2^(n - 1)
        @test all(k -> sum(s .* circshift(s, k)) == 2^(n - 2), 1:min(n, 2^n - 2))
    end
    for n in 3:8
        s = Int.(ternary_sequence(n; step = 1).levels)
        half = (3^n - 1) ÷ 2
        @test s[(half + 1):end] == -s[1:half] && sum(abs, s) == 2 * 3^(n - 1)
        @test all(k -> sum(s .* circshift(s, k)) == 0, 1:min(20, half - 1))
    end
    # Changes of sign at 1/6, 1/4, 1/3, 2/3, 3/4 and 5/6 of the period, by hand
    few = cosine_sequence(; period = 1, weights = [1, 0.5], harmonics = [1, 3])
    @test few.times ≈ [0, 1, 1.5, 2, 4, 4.5, 5] ./ 6 atol = 1.0e-9
    @test switch_times(cosine_sequence(; period = 2, weights = [1, 1], harmonics = [1, 2], start = 1), 4) ≈ [1, 1 + 1 / 3, 3 - 1 / 3, 3, 3 + 1 / 3] atol = 1.0e-9
    @test cosine_sequence(; period = 1, weights = [1, 1], harmonics = [0, 3]).times == [0] # touches 0
    close = cosine_sequence(; period = 1, weights = [1, 1.000000004], harmonics = [3, 6]).times[2:end]
    @test length(close) == 12
    @test 1.0e6 * (close[3] - close[2]) ≈ 5.47915077 rtol = 1.0e-4
    @test cosine_sequence(; period = 1, weights = [35, 21, 7, 1], harmonics = [1, 3, 5, 7]).times ≈ [0, 0.25, 0.75] atol = 2.0e-3
    # Time at the upper level in 1.4 periods, as Dymola integrated it
    upper(s, t_end) = (x = [filter(<(t_end), switch_times(s, t_end)); t_end]; sum(diff(x) .* s.((x[1:(end - 1)] .+ x[2:end]) ./ 2)))
    @test upper(cosine_sequence(; period = 1), 1.4) ≈ 0.670654297 rtol = 1.0e-5
    @test upper(cosine_sequence(; period = 1, weights = [0.5, 1, 1, 1.2, 1.8, 1.8, 2]), 1.4) ≈ 0.613393545 rtol = 1.0e-5
    @test upper(few, 1.4) ≈ 0.75 rtol = 1.0e-5
    @test_throws ArgumentError cosine_sequence(; period = 1, weights = [1, -1], harmonics = [1, 2])
    # In a model
    @variables area(t) = 0.0
    @named driven = System([D(area) ~ cosines(t)], t)
    sol = solve(ODEProblem(mtkcompile(driven), [], (0.0, 15.0)), FBDF(); tstops = switch_times(cosines, 15), reltol = 1.0e-8, abstol = 1.0e-8)
    @test sol.([0.5, 1]; idxs = area) ≈ [0.769999981, 2.31999993] rtol = 1.0e-6
    @test sol.([2, 5, 7.7, 11.5, 14.9]; idxs = area) ≈ [3.93465161, 9.19312, 15.4873018, 22.1308918, 29.8110943] rtol = 1.0e-5
end

@testset "easing" begin
    shapes = [ease_sine, ease_power(2), ease_power(3), ease_power(4), ease_power(5), ease_expo, ease_circle, ease_back, ease_elastic]
    y(x, shape) = ease(shape, 2, -3, x - 0.6, 0.5; at = :start) + ease(shape, 2, -3, x - 1.8, 0.5; at = :stop) +
        ease(shape == ease_elastic ? ease_elastic_slow : shape, 2, -3, x - 3, 0.5)
    dymola = [
        0.3 -8.7552824 -8.80000019 -8.96000004 -8.99199963 -8.99839973 -8.9891758 -8.89897919 -9.43999958 -9.01674843
        0.5 -8.04508495 -8.19999981 -8.68000031 -8.87199974 -8.94880009 -8.92991257 -8.5825758 -10.1199999 -8.9306097
        1.0 -4.7821722 -4.94999981 -5.35500002 -5.71950006 -6.0475502 -6.50044155 -6.17944956 -6.57000017 -10.250576
        1.5 -2.45491505 -2.20000005 -1.55999994 -1.04799998 -0.638400018 -0.248409152 -1.0 0.360000014 1.6270386
        2.0 0.455032617 0.550000012 0.86500001 0.959500015 0.98785001 0.969740868 0.769695997 1.80999994 1.02814853
        2.7 1.47745752 1.39999998 1.15999997 1.06400001 1.02559996 1.0350436 1.2087121 0.439999998 0.974936724
        2.9 2.72745752 2.5999999 2.27999997 2.02399993 1.81920004 1.62420452 2.0 1.32000005 0.411479741
        3.3 5.52254248 5.5999999 5.84000015 5.93599987 5.97440004 5.96495628 5.7912879 6.55999994 6.02506351
    ]
    for (x, values...) in eachrow(dymola)
        @test [y(x, shape) for shape in shapes] ≈ values rtol = 3.0e-7
    end
    @test 1.0e5 * ease(ease_circle, 1, 0, -(1 - 5.0e-10), 1; at = :stop) ≈ 2.23606801 rtol = 1.0e-7
    @variables x(t) = 0.0
    @named eased = System([D(x) ~ ease(ease_sine, 4, 0, t - 1)], t)
    sol = solve(ODEProblem(mtkcompile(eased), [], (0.0, 3.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
    @test sol[x][end] ≈ 8 rtol = 1.0e-6
end

@testset "tables and rounded maxima" begin
    # TRANSFORMTest.Math.Tables_Selection, Blocks.Tables_StartValue and Math.SmoothMinMax_Crossing
    x, y, z = [0, 2, 5], [-1, 1, 2, 4], [1 3 -2 6; 8 0 5 7; -4 2 9 12]
    for (s, free, held) in ((0, 10.5, 6), (0.3, 4.395, 4.395), (0.7, 1.1633333, 1.1633333), (1, -10.166667, -4))
        @test Table(x, y, z)(6s - 0.5, 5 - 7s) ≈ free rtol = 1.0e-7
        @test Table(x, y, z; hold = true)(6s - 0.5, 5 - 7s) ≈ held rtol = 1.0e-7
    end
    @test Table([0, 2, 4], [10, 30, 90])(2.5) ≈ 45
    @test Table([0, 2, 4], [10, 30, 90])(5) ≈ 120
    @test Table([0, 2, 4], [10, 30, 90]; hold = true)(5) == 90
    @test_throws ArgumentError Table([0, 2, 2], [1, 2, 3])
    for (s, value) in ((0, -2), (0.3, -0.53375), (0.5, -0.0591911748), (0.6, -0.0125), (1, -0.5))
        @test smooth_min(-2 + 5s, 1 - 1.5s, 2 * (0.6 + 0.5s)) ≈ value atol = 1.0e-7
    end
    @test smooth_max(3.0, 3.0, 0.4) ≈ 3.1
    @variables u(t) = 0.0 v(t) = 0.0
    @named tabulated = System([D(u) ~ Table([0, 1, 3], [0, 2, 4])(t), D(v) ~ Table(x, y, z)(t, 1)], t)
    sol = solve(ODEProblem(mtkcompile(tabulated), [], (0.0, 2.0)), FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
    @test [sol[u][end], sol[v][end]] ≈ [3.5, 3] rtol = 1.0e-6
end
