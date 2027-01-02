export Turbine, MultiStageTurbine, Stodola, InletPressureFlow, stodola_area

"""
How much flows through a turbine. A new one defines `turbine_m_flow(option, parameters, a, b)` in kg/s with open nozzles, with the
pressure `p` and the density `rho` of the fluid that would enter at each side in `a` and `b`.
"""
abstract type AbstractTurbineFlow end

"""
    Stodola(area; dp_small = 10.0)

Stodola's law: `area * sqrt(p_a * rho_a * (1 - (p_b / p_a)^2))`, with the `area` in m² from [`stodola_area`](@ref). For a pressure
difference of around `dp_small` in Pa and less the root is rounded. Pushed back, the fluid flows by the same law with the pressure and density of the other side;
TRANSFORM takes those of side a there too.
"""
struct Stodola <: AbstractTurbineFlow
    area::Float64
    dp_small::Float64
    Stodola(area; dp_small = 10.0) = new(area, dp_small)
end
function turbine_m_flow(::Stodola, parameters, a, b)
    p = max(a.p, b.p)
    return parameters.area * signed_root((a.p - b.p) * (a.p + b.p) / p, a.rho, b.rho, parameters.dp_small)
end

"""
    stodola_area(; m_flow, p_in, p_out, rho)

The `area` in m² with which [`Stodola`](@ref) gives `m_flow` in kg/s between the pressures `p_in` and `p_out`, with the density `rho` at the inlet
and all nozzles open. Where `m_flow` is for an `admission` of a half, take it twice. The pressures must be further apart than some `dp_small`.
"""
stodola_area(; m_flow, p_in, p_out, rho) = m_flow / sqrt(p_in * rho * (1 - (p_out / p_in)^2))

"""
    InletPressureFlow(; m_flow, p)

A flow in proportion to the inlet pressure alone, `m_flow` at `p`. TRANSFORM: `use_Stodola = false`. Only for an outlet pressure far below.
"""
Base.@kwdef struct InletPressureFlow <: AbstractTurbineFlow
    m_flow::Float64
    p::Float64
end
turbine_m_flow(::InletPressureFlow, parameters, a, b) = parameters.m_flow / parameters.p * a.p

# The torque over that with the mechanical efficiency of a turbine turning forward: backward the loss has the other sign. At rest there is no loss. In between it changes within
# a thousandth of the nominal speed and not in a jump, so that a load can hold the turbine at rest
function loss_factor(x, efficiency)
    part = min(abs(x) * 1000, 1) * (1 - efficiency)
    least = 1.0e-6 # an efficiency of 0 is allowed
    return ifelse(x >= 0.001, 1, ifelse(x >= 0, (1 - part) / max(efficiency, least), 1 / (max(efficiency, least) * max(1 - part, least))))
end

# What 1 kg gives up between two pressures, in J/kg. Nothing where it is pushed back.
# `moisture`: the part of the efficiency lost for each part of water in the steam, as the mean of in- and outlet (Baumann).
# `turning`: the part of the drop that the fluid gives up at the present speed. It counts for the moisture at the outlet; the result is that at full speed
function enthalpy_drop(medium::AbstractMedium, efficiency::PlainReal, moisture, p_a::PlainReal, h_a::PlainReal, p_b::PlainReal, turning::PlainReal = 1)
    plain(p_b) < plain(p_a) || return zero(p_a * h_a * p_b * efficiency * turning)
    drop = efficiency * (h_a - isentropic_enthalpy(medium, p_a, h_a, p_b))
    moisture === nothing && return drop
    # Above the boiling pressures what is steam and what is liquid goes on from the highest one. Without any, all is dry
    a, b = (saturation_state(medium, min(p, highest_boiling_pressure(medium))) for p in (p_a, p_b))
    x = (h_a - a.h_l) / (a.h_v - a.h_l)
    x_a = isnan(plain(x)) ? one(x) : clamp(x, zero(x), one(x))
    with_outlet(x_b) = drop * (1 - moisture * (1 - (x_a + x_b) / 2))
    dry, liquid = with_outlet(1), with_outlet(0)
    (isnan(plain(b.h_v)) || plain(h_a - turning * dry) >= plain(b.h_v)) && return dry
    plain(h_a - turning * liquid) <= plain(b.h_l) && return liquid
    # The outlet is wet, and its moisture follows from the drop: one linear equation
    half = drop * moisture / (2 * (b.h_v - b.h_l))
    return (liquid + half * (h_a - b.h_l)) / (1 + half * turning)
end
@register_symbolic enthalpy_drop(medium::AbstractMedium, efficiency, moisture::Union{Nothing, Float64}, p_a, h_a, p_b, turning)

"""
    Turbine(; name, medium, flow, efficiency, admission = 1, moisture = nothing, efficiency_mech = 1, shaft = nothing, delay = nothing, W_start = nothing)

A turbine, or one stage of it, without volume. It sets the flow at both ends: join them to something that sets the pressure.
TRANSFORM: `Fluid.Machines.SteamTurbine` and `Turbine_SinglePhase_Stodola`.

- `flow`: [`Stodola`](@ref) or [`InletPressureFlow`](@ref).
- `admission`: the open part of the nozzles, for a governor; a number or an expression in time. TRANSFORM: `partialArc`.
- `efficiency`: the enthalpy that the fluid gives up over that of an ideal expansion; a number or an expression.
- `moisture`: with a fixed number, usually 1, each percent of water in the steam takes that many percent off the efficiency, by the mean of inlet and
  outlet (Baumann). TRANSFORM: `eta_Baumann`.
- `efficiency_mech`: the part of that power which the shaft gets; the rest is lost. Where the shaft turns the turbine backward, the part of its power that the fluid gets.
- `shaft = Shaft(w_nominal)`: a port `shaft` for a generator and an inertia. From `w_nominal` on the turbine gives its full power. Below, the power falls
  with the speed on a parabola and the torque rises in a straight line, to twice that at `w_nominal` at rest, or a little more with `moisture`. Turned backward it brakes.
  TRANSFORM: `omega_small`, by default 1 rad/s, which gives a turbine near rest a torque hundreds of times the nominal one.
- `delay`: the power at the shaft follows that of the fluid with this time constant in s. Or a list with the share and the time constant of each part,
  such as `[0.3 => 0.3, 0.7 => 7.0]`. It starts at the power of the fluid, or at `W_start` in W at full speed. This stands for steam stored between the stages, which
  the model does not have: energy on its way is kept at a constant speed, but not exactly while the speed changes. For that take volumes, as in [`MultiStageTurbine`](@ref).

`W` is the power at the shaft. Fluid that is pushed back through the turbine gives and takes no power.
"""
@component function Turbine(;
        name, medium, flow, efficiency, admission = 1, moisture = nothing, efficiency_mech = 1, shaft = nothing, delay = nothing, W_start = nothing
    )
    option = flow
    moisture === nothing || (moisture = Float64(moisture))
    q = Quantities()
    efficiency = quantity!(q, :efficiency, efficiency)
    admission = quantity!(q, :admission, admission)
    efficiency_mech = quantity!(q, :efficiency_mech, efficiency_mech)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    flow = closure_system(option; name = :flow)
    systems = [port_a, port_b, flow]
    vars = @variables begin
        m_flow(t), [description = "Mass flow rate from a to b"]
        h_in(t), [description = "Specific enthalpy before the turbine"]
        h_out(t), [description = "Specific enthalpy after it"]
        drop(t), [description = "Enthalpy that 1 kg would give up at full speed with the moisture of this speed, J/kg"]
        W(t), [description = "Power at the shaft"]
    end
    conditions = (; initialization_eqs = Equation[])
    side(port) = (; port.p, rho = fluid_state(medium, port.p, instream(port.h_outflow)).rho)
    eqs = [
        q.equations
        m_flow ~ admission * turbine_m_flow(option, flow, side(port_a), side(port_b))
        port_a.m_flow ~ m_flow
        h_in ~ instream(port_a.h_outflow)
    ]
    full = efficiency_mech * max(m_flow, 0) * drop # what the shaft gets at full speed
    if delay !== nothing
        parts = delay isa Number ? [1 => delay] : delay
        sum(first, parts) ≈ 1 || throw(ArgumentError("the shares of the delayed parts must add up to 1"))
        n = length(parts)
        pars = @parameters shares[1:n] = collect(Float64, first.(parts)) delays[1:n] = collect(Float64, last.(parts))
        @variables (W_part(t))[1:n] [description = "Power of each delayed part, at full speed"]
        append!(q.parameters, pars)
        vars = [vars; [W_part]]
        append!(eqs, [D(W_part[i]) ~ (shares[i] * full - W_part[i]) / delays[i] for i in 1:n])
        start = W_start === nothing ? full : W_start
        append!(conditions.initialization_eqs, [W_part[i] ~ shares[i] * start for i in 1:n])
        full = sum(W_part[i] for i in 1:n)
    end
    if shaft === nothing
        turning = 1
        push!(eqs, W ~ full)
    else
        w_nominal = quantity!(q, :w_nominal, shaft.w_nominal)
        @named shaft = Flange()
        push!(systems, shaft)
        @variables w(t) [description = "Speed of the shaft, rad/s"]
        vars = [vars; w]
        x = w / w_nominal
        # 1 / x from the nominal speed on; below it the straight line that meets it. Backward it fades with the speed as 1 / |x|
        torque = ifelse(x >= 1, 1 / max(x, 1), ifelse(x >= 0, 2 - x, ifelse(x >= -1, 2 - x - x^2 * (4 + 2x), -1 / min(x, -1))))
        turning = x * torque
        append!(eqs, [w ~ D(shaft.phi), shaft.tau ~ -full * loss_factor(x, efficiency_mech) / w_nominal * torque, W ~ -shaft.tau * w])
    end
    append!(eqs, [drop ~ enthalpy_drop(medium, efficiency, moisture, port_a.p, h_in, port_b.p, turning), h_out ~ h_in - turning * drop])
    append!(eqs, passes_through(port_a, port_b, medium; dh_a = 0, dh_b = h_out - h_in))
    return System(eqs, t, [q.variables; vars], q.parameters; name, systems, conditions...)
end

"""
    MultiStageTurbine(; name, medium, p, m_flow, T or h, efficiency, V_tap, options...)

Turbine stages in a row with a tap between each two, where steam is taken out. TRANSFORM: `Fluid.Machines.MultiStageTurbine`.

- `p`: the design pressures in Pa: inlet, each tap, outlet. `m_flow`: the design flow through each stage in kg/s, without what was taken out before.
- `T` or `h`: temperature or specific enthalpy at the inlet, by design. From there the state before each stage follows, and its `Stodola` area.
- `efficiency`: one for all stages, or one for each. `moisture` too counts for the design.
- `V_tap`: the volume of the steam between two stages in m³, one number or one for each tap.
- `options`: `admission` of the first stage; `shaft` and `efficiency_mech` as in [`Turbine`](@ref), for all.

It has the ports `port_a`, `port_b`, `tap_1`, `tap_2`, and with `shaft = Shaft(w_nominal)` a port `shaft`. A tap sets the pressure: join it to a valve or a flow source.
`W` is the power of all stages. It starts from the design state.
A parameter changed in the finished model, such as the `efficiency` of a stage, leaves the areas as designed. The stages are `stage_1`, `stage_2`, the volumes `volume_1`, ...
"""
@component function MultiStageTurbine(;
        name, medium, p, m_flow, T = nothing, h = nothing, efficiency, V_tap, admission = 1, moisture = nothing, efficiency_mech = 1, shaft = nothing
    )
    n = length(m_flow)
    length(p) == n + 1 || throw(ArgumentError("give one pressure more than there are stages"))
    efficiency, V_tap = filled(efficiency, n), filled(V_tap, n - 1)
    h = h === nothing ? enthalpy(medium, p[1], T) : h
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    stages, volumes, taps, eqs = [], [], [], Equation[]
    for i in 1:n
        area = stodola_area(; m_flow = m_flow[i], p_in = p[i], p_out = p[i + 1], fluid_state(medium, p[i], h).rho)
        push!(
            stages, Turbine(;
                name = Symbol(:stage_, i), medium, flow = Stodola(area), efficiency = efficiency[i], admission = i == 1 ? admission : 1,
                moisture, efficiency_mech, shaft
            )
        )
        h -= enthalpy_drop(medium, efficiency[i], moisture === nothing ? nothing : Float64(moisture), p[i], h, p[i + 1])
        i == n && break
        push!(volumes, MixingVolume(; name = Symbol(:volume_, i), medium, V = V_tap[i], n = 3, start = FixedStart(; p = p[i + 1], h)))
        push!(taps, FluidPort(; name = Symbol(:tap_, i), medium))
        append!(eqs, [connect(stages[i].port_b, volumes[i].port_1), connect(volumes[i].port_3, taps[i])])
    end
    append!(eqs, [connect(volumes[i].port_2, stages[i + 1].port_a) for i in 1:(n - 1)])
    append!(eqs, [connect(port_a, stages[1].port_a), connect(stages[n].port_b, port_b)])
    systems = [port_a; port_b; stages; volumes; taps]
    if shaft !== nothing
        @named shaft = Flange()
        push!(systems, shaft)
        push!(eqs, connect(shaft, (stage.shaft for stage in stages)...))
    end
    @variables W(t) [description = "Power at the shaft, all stages"]
    push!(eqs, W ~ sum(stage.W for stage in stages))
    return System(eqs, t, [W], []; name, systems)
end
