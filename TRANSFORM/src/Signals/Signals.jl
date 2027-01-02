"Signals in time: functions that go wherever a component takes an expression in `t`."
module Signals

using Symbolics: Symbolics, Num, @register_symbolic

export exponential_decay, pulse_sine, rounded_ramp, Sequence, binary_sequence, ternary_sequence, cosine_sequence, switch_times

"    exponential_decay(t; value = 1, rate, rest = 0, start = 0)\n\n`value` until `start`, then falling to the part `rest` of it, with `rate` in 1/s. TRANSFORM: `Blocks.Sources.ExponentialDecay`."
exponential_decay(t; value = 1, rate, rest = 0, start = 0) = value * (rest + (1 - rest) * exp(-rate * max(t - start, 0)))

"    pulse_sine(t; amplitude = 1, f, phase = 0, offset = 0, start = 0)\n\nThe positive half waves of a sine, and `offset` in between and before `start`. TRANSFORM: `Blocks.Sources.PulseSine`."
pulse_sine(t; amplitude = 1, f, phase = 0, offset = 0, start = 0) = offset + amplitude * ifelse(t < start, 0, max(0, sin(2π * f * (t - start) + phase)))

"""
    rounded_ramp(t; height = 1, duration, start = 0, offset = 0, rounding = 0.5, keep_slope = false)

A ramp whose two corners are arcs of a circle, in the plain numbers of height and seconds. `rounding` goes from 0, a plain ramp, to less than 1. The ramp keeps its times and is steeper in the
middle; with `keep_slope` it keeps its slope and begins earlier and ends later. TRANSFORM: `Blocks.Sources.EasingRamp`. See also [`ease`](@ref).
"""
function rounded_ramp(t; height = 1, duration, start = 0, offset = 0, rounding = 0.5, keep_slope = false)
    h, T = float(abs(height)), float(duration)
    (T > 0 && h > 0) || return offset + height * ifelse(t < start, 0, 1)
    slope = h / T
    radius = rounding * (h > T ? T / 2 : (T / 2)^2 / h + h / 4)
    if radius < eps() # as in TRANSFORM
        return offset + sign(height) * slope * max(0, min(t - start, T))
    elseif keep_slope
        radius = min(radius, T * hypot(1, slope) * (1 + hypot(1, slope)) / 2slope) # the arcs meet in the middle
    else
        rounding < 1 || rounding == 1 && h < T || throw(ArgumentError("the middle of the ramp would be vertical: take a rounding below 1"))
        # The line through the middle of the ramp that touches the circle
        root = sqrt(max(0, T^2 + h^2 - 4radius * h))
        slope = radius <= h / 2 ? (T * (h / 2 - radius) + radius * root) / (2 * (T^2 / 4 - radius^2)) : h * (2radius - h / 2) / (T * (radius - h / 2) + radius * root)
    end
    length = hypot(1, slope)
    arc_start = keep_slope ? -radius * slope / (1 + length) : 0.0
    arc_end = arc_start + radius * slope / length
    below = keep_slope ? 0.0 : -radius * slope^2 / (1 + length)
    x = t - start
    arc(x) = (x = max(0, min(x, arc_end - arc_start)); x^2 / (radius + sqrt(max(0, radius^2 - x^2))))
    line = slope * max(arc_end, min(x, T - arc_end)) + below
    rise = ifelse(x < arc_end, arc(x - arc_start), ifelse(x > T - arc_end, h - arc(T - arc_start - x), line))
    return offset + sign(height) * rise
end

"""
    Sequence(times, levels, period; start = 0, offset = 0)

A signal that jumps: from `start` on it has `levels[i]` from `times[i]` on, and repeats after `period`; the first of the `times` is 0. Before `start` it is `offset`, which
is added to the levels too. Call it with the time: `Q_flow = 1e3 * s(t)`. The solver does not see jumps: give it `tstops = switch_times(s, t_end)`.
For tests that find the response of a plant: [`binary_sequence`](@ref), [`ternary_sequence`](@ref), [`cosine_sequence`](@ref).
"""
struct Sequence <: Function
    times::Vector{Float64}
    levels::Vector{Float64}
    period::Float64
    start::Float64
    offset::Float64
    Sequence(times, levels, period; start = 0, offset = 0) = new(times, levels, period, start, offset)
end
function level(s::Sequence, t::Real)
    n = max(0, floor((t - s.start) / s.period)) + 1
    while n >= 0 # the same sums as in `switch_times`, so that rounding moves no jump
        i = searchsortedlast(switch_time.(Ref(s), n, eachindex(s.times)), t)
        i > 0 && return s.offset + s.levels[i]
        n -= 1
    end
    return s.offset
end
switch_time(s, n, i) = s.start + n * s.period + s.times[i]
@register_symbolic level(s::Sequence, t)
(s::Sequence)(t) = level(s, t)
no_slope(t::Real) = zero(t)
@register_symbolic no_slope(t)
Symbolics.@register_derivative level(s, t) 2 no_slope(t)

"    switch_times(s::Sequence, t_end)\n\nThe times up to `t_end` at which a [`Sequence`](@ref) jumps, for `solve(...; tstops = ...)`."
switch_times(s::Sequence, t_end) = [x for n in 0:max(0, ceil(Int, (t_end - s.start) / s.period)) for x in switch_time.(Ref(s), n, eachindex(s.times)) if 0 <= x <= t_end]

steps(levels, step; amplitude, bias, options...) = Sequence(step .* (0:(length(levels) - 1)), amplitude .* (levels .+ bias), step * length(levels); options...)

const BINARY = Dict(
    2 => [1, 1, 1], 3 => [1, 1, 0, 1], 4 => [1, 1, 0, 0, 1], 5 => [1, 0, 1, 0, 0, 1], 6 => [1, 1, 0, 0, 0, 0, 1], 7 => [1, 1, 0, 0, 0, 0, 0, 1],
    8 => [1, 0, 1, 1, 1, 0, 0, 0, 1], 9 => [1, 0, 0, 0, 1, 0, 0, 0, 0, 1], 10 => [1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1], 11 => [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1],
    12 => [1, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1], 13 => [1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1], 14 => [1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1],
    15 => [1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
)
"""
    binary_sequence(n; step, amplitude = 1, bias = 0, start = 0, offset = 0, seed, generator)

A [`Sequence`](@ref) of the two levels `bias` and `1 + bias` times `amplitude` that looks random and is the same each time. It repeats after `2^n - 1` steps of `step` s; `n` is 2 to 15.
TRANSFORM: `Blocks.Noise.PRBS` with `freqHz = 1 / step`, and `Math.max_len_seq`.
"""
function binary_sequence(n; step, amplitude = 1, bias = 0, seed = [1; zeros(Int, n - 2); 1], generator = BINARY[n], options...)
    register, levels = [0; seed], Int[]
    for _ in 1:(2^n - 1)
        push!(levels, register[end])
        register = [register[2:end]; 0]
        register[1] == 1 && (register = xor.(register, generator))
    end
    return steps(levels, step; amplitude, bias, options...)
end

const TERNARY = Dict(3 => [1, 2, 2], 4 => [2, 1, 1, 1], 5 => [0, 2, 1, 1, 2], 6 => [1, 1, 1, 0, 1, 1], 7 => [2, 1, 1, 1, 1, 1, 2], 8 => [2, 1, 2, 1, 2, 1, 1, 1])
"""
    ternary_sequence(n; step, amplitude = 1, bias = 0, start = 0, offset = 0, seed, generator)

As [`binary_sequence`](@ref) with the three levels -1, 0 and 1. It repeats after `3^n - 1` steps, and its second half is the first with the other sign; `n` is 3 to 8.
TRANSFORM: `Blocks.Noise.PRTS`, `Math.max_len_seq_ternary`.
"""
function ternary_sequence(n; step, amplitude = 1, bias = 0, seed = [-1; ones(Int, n - 2); 0], generator = TERNARY[n], options...)
    register, levels = copy(seed), Int[]
    for _ in 1:(3^n - 1)
        next = mod(sum(generator .* register), 3)
        register = [next == 2 ? -1 : next; register[1:(end - 1)]]
        push!(levels, register[1])
    end
    return steps(levels, step; amplitude, bias, options...)
end

"""
    cosine_sequence(; period, weights = ones(7), harmonics = 2 .^ (0:6), amplitude = 1, bias = 0, start = 0, offset = 0)

A [`Sequence`](@ref) of the two levels `bias` and `1 + bias` times `amplitude`, the upper one while the sum of `weights[i] * cos(2π * harmonics[i] * t / period)` is above 0. So it excites a plant
at these frequencies. Changes of sign that are closer to each other than `1e-5 * period / maximum(harmonics)` may be missed. TRANSFORM: `Blocks.Noise.MFBS`, `Math.max_len_seq__sine_time`.
"""
function cosine_sequence(; period, weights = ones(7), harmonics = 2 .^ (0:6), amplitude = 1, bias = 0, options...)
    f(x) = sum(w * cospi(2 * k * x) for (w, k) in zip(weights, harmonics))
    total = sum(abs, weights)
    abs(sum(weights)) > 1.0e-12 * total || throw(ArgumentError("the weights must not add up to 0"))
    # Steps too short to jump over two changes of sign: as far as the steepest slope needs to come to 0
    steepest, shortest = sum(2π * abs(w * k) for (w, k) in zip(weights, harmonics)), 1.0e-5 / maximum(abs, harmonics)
    x, clear, up, changes = 0.0, 0.0, f(0.0) > 0, Float64[]
    while x < 0.5
        x = min(0.5, x + max(abs(f(x)) / steepest, shortest))
        abs(f(x)) > 1.0e-14 * total || continue # rounding has no sign
        if (f(x) > 0) != up
            a, b = clear, x
            for _ in 1:60
                c = (a + b) / 2
                (f(c) > 0) == up ? (a = c) : (b = c)
            end
            push!(changes, b)
            up = !up
        end
        clear = x
    end
    times = [0; changes; reverse(1 .- changes)] # the second half is the mirror of the first
    first_level = f(0.0) > 0 ? 1 : 0
    levels = [amplitude * (mod(first_level + i, 2) + bias) for i in 0:(length(times) - 1)]
    return Sequence(times .* period, levels, period; options...)
end

end
