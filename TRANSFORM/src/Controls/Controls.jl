"Controllers, and what remembers: switches, holds and a stopwatch."
module Controls

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D, SymbolicContinuousCallback, SymbolicDiscreteCallback, ImperativeAffect
using Symbolics: @register_symbolic, @register_derivative, Num
using ForwardDiff: ForwardDiff
using ModelingToolkit: SciMLBase
using ModelingToolkit.ModelingToolkitBase.DiffEqBase: BrownFullBasicInit
using ..Utilities
using ..Media: PlainReal, plain
using ..Fluid: AbstractPumpHead, pump_head

export Controller, Hysteresis, TrackHold, SwitchHold, Stopwatch, pump_speed, valve_opening

"""
    switching(memory; rises, rises_if, falls, falls_if, others = (;), read = (;), rise, fall)

Events that change `memory` from 0 to 1 and back. It becomes 1 when the condition `rises_if` holds and 0 when `falls_if` does; the expressions `rises` and `falls` pass 0 upwards there, by which
the solver finds the time. `rise(now)` and `fall(now)` return new values for `others`, more memories or states, from all values just after that time.
At the start of a run a memory has the value of its initial condition, an expression that is calculated together with the start of everything else.

The events set the memory and nothing else. An equation as an affect would not do: ModelingToolkit then solves all equations that hold the memory again, also for the states of other
components, and made the integral of a controller jump when it was switched on. Just after the crossing, because after an event just before a jump at a time in `tstops` the step left is too
small for the solver. The solver misses a crossing where the event of another component ends its step: a check after each step finds it. The tiny step afterwards lets what hangs on this
memory switch at the same time, whatever the order of the components.
"""
function switching(memory; rises, rises_if = rises > 0, falls = -rises, falls_if = !rises_if, others = (;), read = (;), rise = now -> (;), fall = now -> (;))
    due = ifelse(memory > 0, falls_if, rises_if)
    change = ImperativeAffect(; modified = (; others..., memory), observed = (; read..., due = ifelse(due, 1, 0), t)) do modified, observed, ctx, integrator
        now = merge(modified, observed)
        SciMLBase.set_proposed_dt!(integrator, max(1.0e-9, 1.0e4 * eps(now.t)))
        now.due > 0 || return modified # it only touched 0
        return now.memory > 0 ? merge(modified, fall(now), (; memory = 0.0)) : merge(modified, rise(now), (; memory = 1.0))
    end
    reinitializealg = BrownFullBasicInit() # keeps the states
    return [
        SymbolicContinuousCallback([ifelse(memory > 0, falls, rises) ~ 0], change; affect_neg = nothing, rootfind = SciMLBase.RightRootFind, reinitializealg),
        SymbolicDiscreteCallback(due, change; reinitializealg),
    ]
end
one_if(condition) = ifelse(condition, 1.0, 0.0)

"""
    Controller(; name, setpoint = Input(), measurement = Input(), k = 1, Ti = nothing, Td = nothing, options...)

A controller. Its output is `y = k * (P + I + D) + bias + feedforward`, within `y_min` and `y_max`:
`P = setpoint_weight * setpoint - measurement`, `I` the integral of the error `setpoint - measurement` over `Ti`, `D` the slope of `setpoint_weight_D * setpoint - measurement` times `Td`.
Without `Ti` or `Td` it has no such part. Join it with equations: `pid.measurement ~ tank.level` and `valve.opening ~ pid.y`.

- `k`: below 0 where a larger output lowers the measurement, as for a cooler.
- `y_min`, `y_max`: one alone does not set the other.
- `setpoint_weight = 1`, `setpoint_weight_D = 0`: how much a jump of the set point counts in `P` and `D`.
- `Nd = 10`: the slope is smoothed over `Td / Nd`. At the start it is 0, whatever the plant does.
- `Ni = 0.9`: at a limit the integral follows the limit, over `Ni * Ti`, and does not run away.
- `I_start = 0`; or `y_start`, the output at the start, from which the integral follows; or `y_start = :steady`, where the integral stands still: for a plant with a steady start.
- `on`: where this is 0 the output is 0 and the integral waits, or follows a limit that the output without `on` would pass; above 0 the controller works. See [`Hysteresis`](@ref).
- `reset_when`, `reset_to = 0`: when the expression `reset_when` rises above 0, the integral jumps so that `k * (P + I + D)` is `reset_to`.

TRANSFORM: `LimPID` and, with other settings, all controllers in `Controls`. Its factors `k_s` and `k_m` go into `setpoint` and `measurement`. Its `y_min` is `-y_max` unless given, it resets to
`k * I_start` unless told otherwise, and it can start from a given state of the derivative.
"""
@component function Controller(;
        name, setpoint = Input(), measurement = Input(), k = 1, Ti = nothing, Td = nothing, bias = 0, feedforward = 0, y_min = -Inf, y_max = Inf,
        setpoint_weight = 1, setpoint_weight_D = 0, Nd = 10, Ni = 0.9, I_start = 0, y_start = nothing, on = nothing, reset_when = nothing, reset_to = 0
    )
    q = Quantities()
    quantity(name, value) = quantity!(q, name, value)
    setpoint, measurement, k = quantity(:setpoint, setpoint), quantity(:measurement, measurement), quantity(:k, k)
    bias, feedforward, weight = quantity(:bias, bias), quantity(:feedforward, feedforward), quantity(:setpoint_weight, setpoint_weight)
    y_min, y_max = (isequal(abs(limit), Inf) ? limit : quantity(name, limit) for (name, limit) in ((:y_min, y_min), (:y_max, y_max)))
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
        push!(eqs, D(smoothed) ~ slope / max(Td, 1.0e-6)) # Td may be 0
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
            reset_when, reset_to = quantity(:reset_when, reset_when), quantity(:reset_to, reset_to)
            above = only(@discretes reset_above(t))
            push!(discretes, above)
            push!(initial_conditions, above => one_if(reset_when > 0))
            append!(events, switching(above; rises = reset_when, others = (; integral), read = (; to = reset_to / k - P - slope), rise = now -> (; integral = now.to)))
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
function y_limited(y, y_min, y_max)
    isequal(y_max, Inf) || (y = min(y_max, y))
    return isequal(y_min, -Inf) ? y : max(y_min, y)
end

"""
    Hysteresis(; name, signal = Input(), low, high, start = false, min_off = 0)

A switch: `y` becomes 1 when `signal` rises above `high` and 0 when it falls below `low`. In between it stays as it is, at the start as `start` says.
`min_off`: once off it stays off for at least this time in s, also if a run starts with it off. With `low = -Inf` it never goes off again.
TRANSFORM: in `LimPID_Hysteresis`, `LimPID_HysteresisTimer` and `TankLevelControl`, and `Blocks.Logical.Latch`.
"""
@component function Hysteresis(; name, signal = Input(), low, high, start = false, min_off = 0)
    q = Quantities()
    signal, high = quantity!(q, :signal, signal), quantity!(q, :high, high)
    goes_off = low != -Inf
    goes_off && (low = quantity!(q, :low, low))
    min_off = quantity!(q, :min_off, min_off)
    discretes = @discretes begin
        above(t), [description = "1 from above high until below low"]
        rested(t), [description = "1 if it was off for long enough"]
        ready_at(t), [description = "Time at which it may go on, s"]
    end
    @variables y(t) [description = "1 on, 0 off"]
    initial_conditions = [above => one_if(start ? (goes_off ? signal >= low : true) : signal > high), rested => one_if(min_off <= 0), ready_at => t + min_off]
    events = [
        switching(
            above; rises = signal - high, falls = goes_off ? low - signal : -1, falls_if = goes_off ? signal < low : false,
            others = (; rested, ready_at), read = (; min_off), fall = now -> (; rested = Float64(now.min_off <= 0), ready_at = now.t + now.min_off)
        )
        switching(rested; rises = t - ready_at, rises_if = t >= ready_at, falls = -1, falls_if = false, others = (; above, ready_at)) # the same as above, or `sol[y]` fails
    ]
    return System([q.equations; y ~ above * rested], t, [q.variables; y], [q.parameters; discretes]; name, initial_conditions, by_kind(events)...)
end

"""
    TrackHold(; name, signal = Input(), trigger = Input())

`y` follows `signal`, and while `trigger` is above 0 it keeps the value from the moment when `trigger` rose above 0. If both jump at that moment it is the value after the jump, in
TRANSFORM's `Blocks.Logical.LatchHold` the one before.
"""
@component function TrackHold(; name, signal = Input(), trigger = Input())
    q = Quantities()
    signal, trigger = quantity!(q, :signal, signal), quantity!(q, :trigger, trigger)
    discretes = @discretes above(t) kept(t)
    @variables y(t)
    events = switching(above; rises = trigger, others = (; kept), read = (; signal), rise = now -> (; kept = now.signal))
    return System(
        [q.equations; y ~ ifelse(above > 0, kept, signal)], t, [q.variables; y], [q.parameters; discretes];
        name, initial_conditions = [above => one_if(trigger > 0), kept => signal], by_kind(events)...
    )
end

"""
    SwitchHold(; name, at_rise = Input(), at_fall = Input(), trigger = Input())

`y` takes the value of `at_rise` when `trigger` rises above 0 and that of `at_fall` when it falls to 0, and keeps it until the next time. If they jump at that moment it is the value after the
jump, in TRANSFORM's `Blocks.Logical.SwitchHold` the one before.
"""
@component function SwitchHold(; name, at_rise = Input(), at_fall = Input(), trigger = Input())
    q = Quantities()
    at_rise, at_fall, trigger = quantity!(q, :at_rise, at_rise), quantity!(q, :at_fall, at_fall), quantity!(q, :trigger, trigger)
    discretes = @discretes above(t) kept(t)
    @variables y(t)
    value = ifelse(trigger > 0, at_rise, at_fall)
    keep(now) = (; kept = now.value)
    events = switching(above; rises = trigger, others = (; kept), read = (; value), rise = keep, fall = keep)
    return System([q.equations; y ~ kept], t, [q.variables; y], [q.parameters; discretes]; name, initial_conditions = [above => one_if(trigger > 0), kept => value], by_kind(events)...)
end

"""
    Stopwatch(; name, signal = Input())

`y` is the time in s since `signal` last fell to 0 or below, or since the start of the run. For a total time write `D(total) ~ ifelse(signal > 0, 1, 0)` instead.
TRANSFORM: `Blocks.OffTimer`; for `OffTimer_DerivativeInformed` the signal is an expression that holds the slope too.
"""
@component function Stopwatch(; name, signal = Input())
    q = Quantities()
    signal = quantity!(q, :signal, signal)
    discretes = @discretes above(t) from(t)
    @variables y(t)
    events = switching(above; rises = signal, others = (; from), fall = now -> (; from = now.t))
    return System([q.equations; y ~ t - from], t, [q.variables; y], [q.parameters; discretes]; name, initial_conditions = [above => one_if(signal > 0), from => t], by_kind(events)...)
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
`area * sqrt(rho * dp)`, where `dp` is well above its `dp_small`. A part below 0 or above 1 gives 0 or 1. TRANSFORM: `Controls.FeedForward.getOpening_ValveIncompressible`.
"""
valve_opening(part::PlainReal, characteristic = identity) = plain(part) <= 0 ? zero(part) : plain(part) >= 1 ? one(part) : solve_rising(x -> characteristic(x) - part, 0.0, 1.0)
@register_symbolic valve_opening(part, characteristic::Function)
valve_opening(part::Num) = valve_opening(part, identity)
opening_slope(part::Real, characteristic) = ForwardDiff.derivative(x -> valve_opening(x, characteristic), part)
@register_symbolic opening_slope(part, characteristic::Function)
@register_derivative valve_opening(part, characteristic) 1 opening_slope(part, characteristic)

# The x at which a rising function is 0. The last step is a Newton step, which carries the derivatives
function solve_rising(f, low, high)
    value(x) = plain(f(x))
    for _ in 1:60
        value(high) < 0 ? ((low, high) = (high, 2high)) : value(low) > 0 ? ((low, high) = (min(-1.0, 2low), low)) : break
    end
    for _ in 1:80
        middle = (low + high) / 2
        value(middle) < 0 ? (low = middle) : (high = middle)
        high - low <= 1.0e-14 * abs(high) && break
    end
    return high - f(high) / ForwardDiff.derivative(x -> f(x), high)
end

end
