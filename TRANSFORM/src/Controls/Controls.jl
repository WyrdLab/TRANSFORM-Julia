"Controllers, and what remembers: switches, holds and a stopwatch."
module Controls

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D, SymbolicContinuousCallback, SymbolicDiscreteCallback, ImperativeAffect
using Symbolics: @register_symbolic
using ForwardDiff: ForwardDiff
using ModelingToolkit: SciMLBase
using ModelingToolkit.ModelingToolkitBase.DiffEqBase: BrownFullBasicInit
using ..Utilities
using ..Media: PlainReal, plain
using ..Fluid: AbstractPumpHead, pump_head

export Controller, Hysteresis, TrackHold, SwitchHold, Stopwatch, pump_speed, valve_opening

"""
    crossing!(discretes, name, signal, memory, read = (;); rise, fall, start)

Events where `signal` passes 0. `rise(now)` and `fall(now)` get the values of `memory` and of `read` just after it and return new ones for `memory`; `start(now)` does so at the start of a run.

They set the memory and nothing else. An equation as an affect would not do: ModelingToolkit then solves all equations that hold the memory again, also for the states of other
components, and made the integral of a controller jump when it was switched on. Just after the crossing, because after an event just before a jump at a time in `tstops` the step left is too
small for the solver. The solver misses a crossing that is exactly 0 where the event of another component ends its step: `name` remembers the side, and a check after each step finds it.
"""
function crossing!(discretes, name, signal, memory, read = (;); rise = now -> (;), fall = now -> (;), start = now -> (;))
    side = only(@discretes $name(t) = 0.0)
    push!(discretes, side)
    up(now) = (; rise(now)..., side = 1.0)
    down(now) = (; fall(now)..., side = -1.0)
    affect(set) = ImperativeAffect((modified, observed, ctx, integrator) -> set(merge(modified, observed)); modified = (; memory..., side), observed = (; read..., passing = signal))
    reinitializealg = BrownFullBasicInit() # keeps the states
    return [
        SymbolicContinuousCallback(
            [signal ~ 0], affect(up); affect_neg = affect(down), rootfind = SciMLBase.RightRootFind, reinitializealg,
            initialize = affect(now -> (; start(now)..., side = now.passing > 0 ? 1.0 : -1.0))
        ),
        SymbolicDiscreteCallback(((signal > 0) & (side < 0)) | ((signal < 0) & (side > 0)), affect(now -> now.passing > 0 ? up(now) : down(now)); reinitializealg),
    ]
end

"""
    Controller(; name, setpoint = Input(), measurement = Input(), k = 1, Ti = nothing, Td = nothing, options...)

A controller. Its output is `y = k * (P + I + D) + bias + feedforward`, within `y_min` and `y_max`:
`P = setpoint_weight * setpoint - measurement`, `I` the integral of the error `setpoint - measurement` over `Ti`, `D` the slope of `setpoint_weight_D * setpoint - measurement` times `Td`.
Without `Ti` or `Td` it has no such part. Join it with equations: `pid.measurement ~ tank.level` and `valve.opening ~ pid.y`.

- `k`: below 0 where a larger output lowers the measurement, as for a cooler.
- `bias`, `feedforward`: numbers or expressions. `y_min`, `y_max`: numbers.
- `setpoint_weight = 1`, `setpoint_weight_D = 0`: how much a jump of the set point counts in `P` and `D`.
- `Nd = 10`: the slope is smoothed over `Td / Nd`. At the start it is 0.
- `Ni = 0.9`: at a limit the integral follows the limit, over `Ni * Ti`, and does not run away.
- `I_start = 0`; or `y_start`, the output at the start, from which the integral follows; or `y_start = :steady`, where the integral stands still: for a plant with a steady start.
- `on`: where this is 0 the output is 0 and the integral waits; above 0 the controller works. See [`Hysteresis`](@ref).
- `reset_when`, `reset_to = 0`: when the expression `reset_when` rises through 0, the integral jumps so that `k * (P + I + D)` is `reset_to`.

TRANSFORM: `LimPID` and, with other settings, all controllers in `Controls`. Its factors `k_s` and `k_m` go into `setpoint` and `measurement`.
"""
@component function Controller(;
        name, setpoint = Input(), measurement = Input(), k = 1, Ti = nothing, Td = nothing, bias = 0, feedforward = 0, y_min = -Inf, y_max = Inf,
        setpoint_weight = 1, setpoint_weight_D = 0, Nd = 10, Ni = 0.9, I_start = 0, y_start = nothing, on = nothing, reset_when = nothing, reset_to = 0
    )
    q = Quantities()
    quantity(name, value) = quantity!(q, name, value)
    setpoint, measurement, k = quantity(:setpoint, setpoint), quantity(:measurement, measurement), quantity(:k, k)
    bias, feedforward, weight = quantity(:bias, bias), quantity(:feedforward, feedforward), quantity(:setpoint_weight, setpoint_weight)
    vars = @variables begin
        y(t), [description = "Output"]
        y_unlimited(t), [description = "Output without the limits"]
    end
    target = setpoint
    if on !== nothing
        on = quantity(:on, on)
        target = ifelse(on > 0, setpoint, measurement) # no error for the integral while it waits
    end
    P, I, slope = weight * target - measurement, 0, 0
    eqs, initialization_eqs, initial_conditions, events, discretes = Equation[], Equation[], [], [], []
    if Td !== nothing
        Td, Nd, weight_D = quantity(:Td, Td), quantity(:Nd, Nd), quantity(:setpoint_weight_D, setpoint_weight_D)
        @variables smoothed(t) [description = "What the slope is taken of, smoothed"]
        input = weight_D * target - measurement
        slope = Nd * (input - smoothed)
        push!(vars, smoothed)
        push!(eqs, D(smoothed) ~ slope / Td)
        push!(initialization_eqs, smoothed ~ input)
    end
    if Ti !== nothing
        Ti, Ni = quantity(:Ti, Ti), quantity(:Ni, Ni)
        @variables integral(t) [description = "Integral part, before k"]
        I = integral
        push!(vars, integral)
        push!(eqs, D(integral) ~ (target - measurement + (y_limited(y_unlimited, y_min, y_max) - y_unlimited) / (k * Ni)) / Ti)
        if y_start === :steady
            push!(initialization_eqs, D(integral) ~ 0)
        elseif y_start !== nothing
            push!(initialization_eqs, y_unlimited ~ y_start)
        else
            push!(initial_conditions, integral => I_start)
        end
        if reset_when !== nothing
            append!(events, crossing!(discretes, :reset_side, quantity(:reset_when, reset_when), (; integral), (; to = quantity(:reset_to, reset_to) / k - P - slope); rise = now -> (; integral = now.to)))
        end
    elseif y_start !== nothing || reset_when !== nothing
        throw(ArgumentError("y_start and reset_when set the integral part: give Ti"))
    end
    limited = y_limited(y_unlimited, y_min, y_max)
    append!(eqs, [y_unlimited ~ k * (P + I + slope) + bias + feedforward, y ~ (on === nothing ? limited : ifelse(on > 0, limited, 0))])
    return System([q.equations; eqs], t, [q.variables; vars], [q.parameters; discretes]; name, initialization_eqs, initial_conditions, by_kind(events)...)
end
by_kind(events) = (; continuous_events = SymbolicContinuousCallback[e for e in events if e isa SymbolicContinuousCallback], discrete_events = SymbolicDiscreteCallback[e for e in events if e isa SymbolicDiscreteCallback])
# Without a limit there is nothing to compare
y_limited(y, y_min, y_max) = y_min == -Inf && y_max == Inf ? y : max(y_min, min(y_max, y))

"""
    Hysteresis(; name, signal = Input(), low, high, start = false, min_off = 0)

A switch: `y` becomes 1 when `signal` rises above `high` and 0 when it falls below `low`. In between it stays as it is, at the start as `start` says.
`min_off`: once off it stays off for at least this time in s, also at the start. With `low = -Inf` it never goes off again.
TRANSFORM: in `LimPID_Hysteresis`, `LimPID_HysteresisTimer` and `TankLevelControl`, and `Blocks.Logical.Latch`.
"""
@component function Hysteresis(; name, signal = Input(), low, high, start = false, min_off = 0)
    q = Quantities()
    signal, high = quantity!(q, :signal, signal), quantity!(q, :high, high)
    discretes = @discretes begin
        above(t) = Float64(start), [description = "1 from above high until below low"]
        rested(t) = Float64(min_off <= 0), [description = "1 if it was off for long enough"]
        ready_at(t) = Float64(min_off), [description = "Time at which it may go on, s"]
    end
    @variables y(t) [description = "1 on, 0 off"]
    goes_off = low != -Inf
    goes_off && (low = quantity!(q, :low, low))
    min_off = quantity!(q, :min_off, min_off)
    memory = (; above, rested, ready_at)
    start_value(now) = now.signal > now.high ? 1.0 : now.signal < now.low ? 0.0 : now.above
    events = crossing!(discretes, :above_high, signal - high, (; above), (; signal, low, high); rise = now -> (; above = 1.0), start = now -> (; above = start_value(now)))
    if goes_off
        append!(events, crossing!(discretes, :above_low, signal - low, memory, (; min_off, t); fall = now -> (; above = 0.0, rested = Float64(now.min_off <= 0), ready_at = now.t + now.min_off)))
    end
    append!(events, crossing!(discretes, :after_rest, t - ready_at, (; rested); rise = now -> (; rested = 1.0)))
    return System([q.equations; y ~ above * rested], t, [q.variables; y], [q.parameters; discretes]; name, by_kind(events)...)
end

"""
    TrackHold(; name, signal = Input(), trigger = Input())

`y` follows `signal`, and while `trigger` is above 0 it keeps the value from the moment when `trigger` rose through 0. TRANSFORM: `Blocks.Logical.LatchHold`.
"""
@component function TrackHold(; name, signal = Input(), trigger = Input())
    q = Quantities()
    signal, trigger = quantity!(q, :signal, signal), quantity!(q, :trigger, trigger)
    discretes = @discretes kept(t) = 0.0
    @variables y(t)
    keep(now) = (; kept = now.signal)
    events = crossing!(discretes, :side, trigger, (; kept), (; signal); rise = keep, start = keep)
    return System([q.equations; y ~ ifelse(trigger > 0, kept, signal)], t, [q.variables; y], [q.parameters; discretes]; name, by_kind(events)...)
end

"""
    SwitchHold(; name, at_rise = Input(), at_fall = Input(), trigger = Input())

`y` takes the value of `at_rise` when `trigger` rises through 0 and that of `at_fall` when it falls, and keeps it until the next time. TRANSFORM: `Blocks.Logical.SwitchHold`.
"""
@component function SwitchHold(; name, at_rise = Input(), at_fall = Input(), trigger = Input())
    q = Quantities()
    at_rise, at_fall, trigger = quantity!(q, :at_rise, at_rise), quantity!(q, :at_fall, at_fall), quantity!(q, :trigger, trigger)
    discretes = @discretes kept(t) = 0.0
    @variables y(t)
    rise(now) = (; kept = now.at_rise)
    fall(now) = (; kept = now.at_fall)
    events = crossing!(discretes, :side, trigger, (; kept), (; at_rise, at_fall, trigger); rise, fall, start = now -> now.trigger > 0 ? rise(now) : fall(now))
    return System([q.equations; y ~ kept], t, [q.variables; y], [q.parameters; discretes]; name, by_kind(events)...)
end

"""
    Stopwatch(; name, signal = Input())

`y` is the time in s since `signal` last fell through 0, or since 0 s. For a total time write `D(total) ~ ifelse(signal > 0, 1, 0)` instead.
TRANSFORM: `Blocks.OffTimer`; for `OffTimer_DerivativeInformed` the signal is an expression that holds the slope too.
"""
@component function Stopwatch(; name, signal = Input())
    q = Quantities()
    signal = quantity!(q, :signal, signal)
    discretes = @discretes from(t) = 0.0
    @variables y(t)
    events = crossing!(discretes, :side, signal, (; from), (; t); fall = now -> (; from = now.t))
    return System([q.equations; y ~ t - from], t, [q.variables; y], [q.parameters; discretes]; name, by_kind(events)...)
end

"""
    pump_speed(head, m_flow, dp, rho)

The speed over the nominal one at which a [`Pump`](@ref) with this `head` curve gives the flow of one pump in kg/s against the pressure rise `dp` in Pa. For a feed forward signal.
TRANSFORM: `Controls.FeedForward.getRPM_centrifugalPump`, which puts a parabola through the points of the curve.
"""
function pump_speed(head::AbstractPumpHead, m_flow::PlainReal, dp::PlainReal, rho::PlainReal)
    return solve_rising(speed -> pump_head(head, m_flow / rho, speed) * rho * 9.80665 - dp, 0.0, 1.0)
end
@register_symbolic pump_speed(head::AbstractPumpHead, m_flow, dp, rho)

"""
    valve_opening(part, characteristic = identity)

The opening from 0 to 1 at which a [`Valve`](@ref) with this `characteristic` passes the given part of its full flow. For a feed forward signal: the full flow of a `LiquidFlow(area)` is
`area * sqrt(rho * dp)`. TRANSFORM: `Controls.FeedForward.getOpening_ValveIncompressible`.
"""
valve_opening(part::PlainReal, characteristic = identity) = plain(part) <= 0 ? zero(part) : plain(part) >= 1 ? one(part) : solve_rising(x -> characteristic(x) - part, 0.0, 1.0)
@register_symbolic valve_opening(part, characteristic::Function)

# The x at which a rising function is 0. The last step is a Newton step, which carries the derivatives
function solve_rising(f, low, high)
    value(x) = plain(f(x))
    for _ in 1:60
        value(high) >= 0 && break
        low, high = high, 2high
    end
    for _ in 1:80
        middle = (low + high) / 2
        value(middle) < 0 ? (low = middle) : (high = middle)
        high - low <= 1.0e-14 * high && break
    end
    return high - f(high) / ForwardDiff.derivative(x -> f(x), high)
end

end
