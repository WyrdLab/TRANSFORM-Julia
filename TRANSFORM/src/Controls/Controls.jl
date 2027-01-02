"Controllers, and what remembers: switches, holds and a stopwatch."
module Controls

using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D, SymbolicContinuousCallback, SymbolicDiscreteCallback, ImperativeAffect
using Symbolics: @register_symbolic, @register_derivative, Num
using ForwardDiff: ForwardDiff
using ModelingToolkit: SciMLBase
using ModelingToolkit.ModelingToolkitBase.DiffEqBase: BrownFullBasicInit, initialize_dae!
using Base.ScopedValues: ScopedValue, with
using ..Utilities
using ..Media: PlainReal, plain
using ..Fluid: AbstractPumpHead, pump_head

export Controller, Hysteresis, TrackHold, SwitchHold, Stopwatch, pump_speed, valve_opening

"""
    Switching(memory; rises, rises_if, falls, falls_if, others = (;), read = (;), rise, fall)

A `memory`, a discrete parameter, that goes from 0 to 1 and back. It becomes 1 when the condition `rises_if` holds and 0 when `falls_if` does; the expressions `rises` and `falls` pass 0 upwards
there, by which the solver finds the time. `rise(now)` and `fall(now)` return new values for `others`, more such parameters, from all values at that time. With `jumps` they are states of the model.

Use its `is_on` in the equations and give the memory an initial condition, an expression. Between events `is_on` is the memory: a model where a heater warms its own thermostat would otherwise find
no consistent state at the threshold. At an event, [`settle!`](@ref) opens all switches of the model: `is_on` then follows from the signals. So switches that hang on each other find their new values
together, whatever their order, and close with them. Where they form a loop and never agree, the run stops with `InitialFailure`; where both off and on fit at the start of a run, either may come out. A signal in such a loop must not jump at a given time: the solver
stops there with `Unstable`; use a short ramp. An event of your own that changes a signal is seen at the end of the next step: put a time into `tstops` right after it.

The solution saves each event twice. At both `sol[x]` has the memories after the event; `sol(t; continuity = :left)` has those before it.
"""
struct Switching
    is_on
    events::Vector
end
function Switching(memory; rises, rises_if = rises > 0, falls = -rises, falls_if = !rises_if, others = (;), read = (;), rise = now -> (;), fall = now -> (;), jumps = false)
    # 0 off, 1 on; 2 and 3 are the same, but open; 4 goes on, and its jump is not done yet
    is_on = ifelse(memory > 1.5, ifelse(memory > 3.5, true, ifelse(memory > 2.5, !falls_if, rises_if)), memory > 0.5)
    due = ifelse(memory > 0.5, falls_if, rises_if)
    change = ImperativeAffect(; modified = (; others..., memory), observed = (; read..., is_on = one_if(is_on), t)) do modified, observed, ctx, integrator
        now = merge(modified, observed)
        (; phase, changed, jumping) = SETTLING[]
        if phase == :idle
            settle!(integrator)
        elseif phase == :open
            return now.memory == 4 ? (; memory = 3.0) : now.memory < 2 ? (; memory = now.memory + 2) : (;)
        elseif phase == :decide && jumps || phase == :close && now.memory > 1.5 && now.memory < 3.5
            now.is_on == now.memory - 2 && return (; memory = now.is_on)
            changed[] = true
            jumps && now.is_on > 0 && (jumping[] += 1; return (; memory = 4.0))
            return merge(now.is_on > 0 ? rise(now) : fall(now), (; memory = now.is_on))
        elseif phase == :jump && now.memory == 4
            return rise(now)
        end
        return (;)
    end
    # Never 0, so that the solver also sees a signal leave the threshold where it stayed
    distance = ifelse(memory > 0.5, falls, rises)
    events = [
        SymbolicContinuousCallback([ifelse(due, max(distance, 1.0e-100), min(distance, -1.0e-100)) ~ 0], change; affect_neg = nothing, rootfind = SciMLBase.RightRootFind, reinitializealg = KEEP_STATES),
        # After each step: a jump, or a crossing where the event of another component ends the step
        SymbolicDiscreteCallback(due, change; reinitializealg = KEEP_STATES),
    ]
    return Switching(is_on, events)
end
one_if(condition) = ifelse(condition, 1.0, 0.0)

const SETTLING = ScopedValue((; phase = :idle, changed = Ref(false), jumping = Ref(0)))
# The unusual tolerance marks the events of this file among those of a model
const KEEP_STATES = BrownFullBasicInit(; abstol = 1.0000001e-10)
function settle!(integrator)
    events = filter(event -> event.initializealg === KEEP_STATES, collect(integrator.opts.callback.discrete_callbacks))
    changed, jumping = Ref(true), Ref(0)
    function run!(phase)
        with(() -> foreach(event -> event.affect!(integrator), events), SETTLING => (; phase, changed, jumping))
        return initialize_dae!(integrator, KEEP_STATES) # the algebraic unknowns
    end
    for _ in 1:100
        changed[] = false
        run!(:open)
        for _ in 1:100 # a jump may cause another; nothing closes before the last
            jumping[] = 0
            run!(:decide)
            jumping[] == 0 && break
            foreach(_ -> run!(:jump), 1:jumping[]) # as often as there are: one may jump to what another has jumped to
            run!(:open)
        end
        run!(:close)
        if !changed[]
            foreach(event -> SciMLBase.save_discretes!(integrator, event), events)
            return
        end
    end
    throw(ErrorException("the switches of this model find no state at t = $(integrator.t): each change causes another"))
end
# For an output that hangs on discrete parameters alone: ModelingToolkit can only show one that also depends on the time or a state, if they change at the events of several components.
# A state for this purpose drifts to 1e-23, and with it an event that a model writes as an equation fails
shown(value) = ifelse(t < -1.0e300, 0, value)

"""
    Controller(; name, setpoint = Input(), measurement = Input(), k = 1, Ti = nothing, Td = nothing, options...)

A controller. Its output is `y = k * (P + I + D) + bias + feedforward`, within `y_min` and `y_max`:
`P = setpoint_weight * setpoint - measurement`, `I` the integral of the error `setpoint - measurement` over `Ti`, `D` the slope of `setpoint_weight_D * setpoint - measurement` times `Td`.
Without `Ti` or `Td` it has no such part. Join it with equations: `pid.measurement ~ tank.level` and `valve.opening ~ pid.y`.

- `k`: below 0 where a larger output lowers the measurement, as for a cooler.
- `y_min`, `y_max`: one alone does not set the other.
- `setpoint_weight = 1`, `setpoint_weight_D = 0`: how much a jump of the set point counts in `P` and `D`.
- `Nd = 10`: the slope is smoothed over `Td / Nd`, at least a microsecond. At the start it is 0, whatever the plant does.
- `Ni = 0.9`: at a limit the integral follows the limit, over `Ni * Ti`, and does not run away.
- `I_start = 0`; or `y_start`, the output at the start, from which the integral follows; or `y_start = :steady`, where the integral stands still: for a plant with a steady start.
- `on`: where this is 0 the output is 0 and the integral waits, or follows a limit that the output without `on` would pass; above 0 the controller works. See [`Hysteresis`](@ref).
- `reset_when`, `reset_to = 0`: when the expression `reset_when` rises above 0, the integral jumps so that `k * (P + I + D)` is `reset_to`.

TRANSFORM: `LimPID` and, with other settings, all controllers in `Controls`. Its factors `k_s` and `k_m` go into `setpoint` and `measurement`. Its `y_min` is `-y_max` unless given, its `reset_to` is
`I_start` unless given, and it can start from a given state of the derivative.
"""
@component function Controller(;
        name, setpoint = Input(), measurement = Input(), k = 1, Ti = nothing, Td = nothing, bias = 0, feedforward = 0, y_min = -Inf, y_max = Inf,
        setpoint_weight = 1, setpoint_weight_D = 0, Nd = 10, Ni = 0.9, I_start = 0, y_start = nothing, on = nothing, reset_when = nothing, reset_to = 0
    )
    q = Quantities()
    quantity(name, value) = quantity!(q, name, value)
    setpoint, measurement, k = quantity(:setpoint, setpoint), quantity(:measurement, measurement), quantity(:k, k)
    bias, feedforward, weight = quantity(:bias, bias), quantity(:feedforward, feedforward), quantity(:setpoint_weight, setpoint_weight)
    y_min, y_max = (limit isa Real && isequal(abs(limit), Inf) ? limit : quantity(name, limit) for (name, limit) in ((:y_min, y_min), (:y_max, y_max)))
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
    eqs, initialization_eqs, initial_conditions, events, memory = Equation[], Equation[], [], [], []
    if Td !== nothing
        Td, Nd, weight_D = quantity(:Td, Td), quantity(:Nd, Nd), quantity(:setpoint_weight_D, setpoint_weight_D)
        @variables smoothed(t) [description = "What the slope is taken of, smoothed"]
        input = weight_D * target - measurement
        smoothing = max(Td / Nd, 1.0e-6) # so that Td may be 0
        slope = Td * (input - smoothed) / smoothing
        push!(vars, smoothed)
        push!(eqs, D(smoothed) ~ (input - smoothed) / smoothing)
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
            @discretes reset_above(t)
            push!(memory, reset_above)
            push!(initial_conditions, reset_above => one_if(reset_when > 0))
            reset = Switching(reset_above; rises = reset_when, others = (; integral), read = (; to = reset_to / k - P - slope), rise = now -> (; integral = now.to), jumps = true)
            append!(events, reset.events)
        end
    elseif y_start !== nothing || reset_when !== nothing
        throw(ArgumentError("y_start and reset_when set the integral part: give Ti"))
    end
    limited = y_limited(y_unlimited, y_min, y_max)
    append!(eqs, [y_unlimited ~ k * (P + I + slope) + bias + feedforward, y ~ (on === nothing ? limited : ifelse(on > 0, limited, 0))])
    return System([q.equations; eqs], t, [q.variables; vars], [q.parameters; memory]; name, initialization_eqs, initial_conditions, by_kind(events)...)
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
    memory = @discretes begin
        above(t), [description = "1 from above high until below low"]
        rested(t), [description = "1 if it was off for long enough"]
        ready_at(t), [description = "Time at which it may go on, s"]
    end
    @variables y(t) [description = "1 on, 0 off"]
    initial_conditions = [above => one_if(start ? (goes_off ? signal >= low : true) : signal > high), rested => one_if(min_off <= 0), ready_at => t + min_off]
    high_enough = Switching(
        above; rises = signal - high, falls = goes_off ? low - signal : -1, falls_if = goes_off ? signal < low : false,
        others = (; rested, ready_at), read = (; min_off), fall = now -> (; rested = Float64(now.min_off <= 0), ready_at = now.t + now.min_off)
    )
    rest_over = Switching(rested; rises = t - ready_at, rises_if = t >= ready_at, falls = -1, falls_if = false)
    return System(
        [q.equations; y ~ shown(one_if(high_enough.is_on & rest_over.is_on))], t, [q.variables; y], [q.parameters; memory];
        name, initial_conditions, by_kind([high_enough.events; rest_over.events])...
    )
end

"""
    TrackHold(; name, signal = Input(), trigger = Input())

`y` follows `signal`, and while `trigger` is above 0 it keeps the value from the moment when `trigger` rose above 0. If both jump at that moment it is the value after the jump, in
TRANSFORM's `Blocks.Logical.LatchHold` the one before.
"""
@component function TrackHold(; name, signal = Input(), trigger = Input())
    q = Quantities()
    signal, trigger = quantity!(q, :signal, signal), quantity!(q, :trigger, trigger)
    memory = @discretes above(t) kept(t)
    @variables y(t)
    triggered = Switching(above; rises = trigger, others = (; kept), read = (; signal), rise = now -> (; kept = now.signal))
    was_on = (above > 2.5) | ((above > 0.5) & (above < 1.5)) # else the value is not kept yet
    return System(
        [q.equations; y ~ shown(ifelse(was_on, ifelse(triggered.is_on, kept, signal), signal))], t, [q.variables; y], [q.parameters; memory];
        name, initial_conditions = [above => one_if(trigger > 0), kept => signal], by_kind(triggered.events)...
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
    memory = @discretes above(t) kept(t)
    @variables y(t)
    value = ifelse(trigger > 0, at_rise, at_fall)
    keep(now) = (; kept = now.value)
    triggered = Switching(above; rises = trigger, others = (; kept), read = (; value), rise = keep, fall = keep)
    changed = ifelse(abs(one_if(triggered.is_on) - (above - 2)) > 0.5, value, kept)
    return System(
        [q.equations; y ~ shown(ifelse(above > 1.5, changed, kept))], t, [q.variables; y], [q.parameters; memory];
        name, initial_conditions = [above => one_if(trigger > 0), kept => value], by_kind(triggered.events)...
    )
end

"""
    Stopwatch(; name, signal = Input())

`y` is the time in s since `signal` last fell to 0 or below, or since the start of the run. For a total time write `D(total) ~ ifelse(signal > 0, 1, 0)` instead.
TRANSFORM: `Blocks.OffTimer`; for `OffTimer_DerivativeInformed` the signal is an expression that holds the slope too.
"""
@component function Stopwatch(; name, signal = Input())
    q = Quantities()
    signal = quantity!(q, :signal, signal)
    memory = @discretes above(t) from(t)
    @variables y(t)
    runs = Switching(above; rises = signal, others = (; from), fall = now -> (; from = now.t))
    return System(
        [q.equations; y ~ shown(ifelse(above > 2.5, ifelse(runs.is_on, t - from, 0), t - from))], t, [q.variables; y], [q.parameters; memory];
        name, initial_conditions = [above => one_if(signal > 0), from => t], by_kind(runs.events)...
    )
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
