export Pump, Shaft, MassFlowPump, QuadraticHead, HeadCurve, PowerCurve, pump_head

"""
    AbstractPumpHead

How high a pump lifts the fluid. A new one defines `pump_head(option, V_flow, speed)` in m, for the volume flow rate in m³/s and the
speed over the nominal one, both declared as `::PlainReal`, and `flow_size(option)` and `head_size(option)`, a usual flow and head. By the affinity laws of a pump the flow grows with the
speed and the head with its square.
"""
abstract type AbstractPumpHead end

"""
    QuadraticHead(; V_flow, head, head_shutoff = 2head)

A parabola from `head_shutoff` in m without flow through one known point. At rest the pump is a resistance; turned backwards it pushes
backwards. TRANSFORM: `Head.Quadratic`.
"""
struct QuadraticHead <: AbstractPumpHead
    V_flow::Float64
    head::Float64
    head_shutoff::Float64
    QuadraticHead(; V_flow, head, head_shutoff = 2head) = new(V_flow, head, head_shutoff)
end
flow_size(curve::QuadraticHead) = curve.V_flow
head_size(curve::QuadraticHead) = curve.head_shutoff
function pump_head(curve::QuadraticHead, V_flow::PlainReal, speed::PlainReal)
    square(x, speed) = x * abs(x) + rounding(x, speed)
    fall = (curve.head_shutoff - curve.head) / square(1.0, 1.0)
    return curve.head_shutoff * speed * abs(speed) - fall * square(V_flow / curve.V_flow, speed)
end
# What `flow * |flow|` gets so that it is not flat at 0, where nothing else may resist the flow: it bends in a range of a hundredth of the speed, both over their usual size. With
# a fixed range it was larger than all the head of a pump that turns with a thousandth of its speed
function rounding(flow, speed)
    range = 1.0e-4 * (speed^2 + 1.0e-6)
    return flow * range / (sqrt(flow^2 + range) + abs(flow))
end
rounding_at_rest(flow, speed) = rounding(flow, speed) * max(0, 1 - (speed / 0.05)^2)^2 # for curves that are not flat in a pump that runs

"""
    HeadCurve(V_flows, heads)

A smooth curve through points at the nominal speed, the flows in m³/s rising and the heads in m. Past both ends it goes on straight and then bends
down like a parabola, so a pump at rest is a resistance. Two equal heads make a constant one, which needs another
resistance to limit its flow. Not for a pump that turns backwards. TRANSFORM: `Head.PerformanceCurve`.
"""
struct HeadCurve <: AbstractPumpHead
    V_flows::Vector{Float64}
    heads::Vector{Float64}
    slopes::Vector{Float64}
    HeadCurve(V_flows, heads) = new(collect(Float64, V_flows), collect(Float64, heads), smooth_slopes(V_flows, heads)) # copies
end
flow_size(curve::HeadCurve) = maximum(abs, curve.V_flows)
head_size(curve::HeadCurve) = max(1.0, pump_head(curve, 0.0, 1.0), maximum(abs, curve.heads)) # above 0 also if nothing is left at 0 flow
function pump_head(curve::HeadCurve, V_flow::PlainReal, speed::PlainReal)
    (; V_flows, heads, slopes) = curve
    speed = plain(speed) >= 0 ? speed : zero(speed)
    # Resistance of the parabola through both ends, or for a curve with a peak at least from all its heads. Above 0, so that a flat curve does not divide by 0
    ends, range = abs(heads[1] - heads[end]), maximum(heads) - minimum(heads)
    fall = max(1.0e-30, ends / max(1.0e-30, abs(V_flows[end] * abs(V_flows[end]) - V_flows[1] * abs(V_flows[1]))), range > ends ? range / flow_size(curve)^2 : 0.0)
    bend(x) = plain(x) < 0 ? zero(x) : fall * x^2
    # No division by the speed, except between the ends, where it is not 0. `plain`: a derivative must not choose the branch
    below, above = speed * V_flows[1] - V_flow, V_flow - speed * V_flows[end]
    head = if plain(above) >= 0
        speed^2 * heads[end] + speed * slopes[end] * above - bend(above - speed * max(0, -slopes[end]) / 2fall)
    elseif plain(below) > 0
        from = speed * (V_flows[1] + min(0, slopes[1]) / 2fall)
        speed^2 * heads[1] - speed * slopes[1] * below + bend((plain(from) <= 0 ? from : zero(from)) - V_flow)
    else
        speed^2 * along(V_flows, heads, slopes, V_flow / speed)
    end
    return head - fall * flow_size(curve)^2 * rounding_at_rest(V_flow / flow_size(curve), speed)
end
function along(xs, ys, slopes, x)
    i = clamp(searchsortedlast(xs, plain(x)), 1, length(xs) - 1)
    return cubic_hermite(x, xs[i], xs[i + 1], ys[i], ys[i + 1], slopes[i], slopes[i + 1])[1]
end
@register_symbolic pump_head(curve::AbstractPumpHead, V_flow, speed)

"""
    PowerCurve(V_flows, powers; rho)

The power in W that a pump takes at the nominal speed for a fluid of density `rho`, as a smooth curve through points, straight past both ends but never
below 0. It grows with the density and with the third power of the speed. TRANSFORM: `Power.PerformanceCurve`.
"""
struct PowerCurve
    V_flows::Vector{Float64}
    powers::Vector{Float64}
    slopes::Vector{Float64}
    rho::Float64
    PowerCurve(V_flows, powers; rho) = new(collect(Float64, V_flows), collect(Float64, powers), smooth_slopes(V_flows, powers), rho) # copies
end
function pump_power(curve::PowerCurve, V_flow::PlainReal, speed::PlainReal)
    (; V_flows, powers, slopes) = curve
    speed = plain(speed) >= 0 ? speed : zero(speed)
    below, above = V_flow - speed * V_flows[1], V_flow - speed * V_flows[end]
    plain(above) >= 0 && return max(0, speed^3 * powers[end] + speed^2 * slopes[end] * above)
    plain(below) < 0 && return max(0, speed^3 * powers[1] + speed^2 * slopes[1] * below)
    return speed^3 * along(V_flows, powers, slopes, V_flow / speed)
end
@register_symbolic pump_power(curve::PowerCurve, V_flow, speed)

"    Shaft(w_nominal)\n\nFor the `speed` of a [`Pump`](@ref) that a shaft drives, with its nominal speed in rad/s."
struct Shaft
    w_nominal::Float64
end

"""
    Pump(; name, medium, head, efficiency, speed = 1, check = false, n_parallel = 1, g_n = 9.80665)
    Pump(; name, medium, head, power, ...)
    Pump(; name, medium, head::PumpMap, ...)

A pump without volume, from `port_a` to `port_b`. It sets the flow at both ends: join them to something that sets the pressure.
TRANSFORM: `Fluid.Machines.Pump` and `Pump_Controlled` with `controlType = "RPM"`.

- `head`: a [`QuadraticHead`](@ref) or a [`HeadCurve`](@ref), for one pump. Or a [`PumpMap`](@ref), for a pump that may also be driven backwards; it holds the power too.
- `speed`: over the nominal one; a number or an expression in time. `Input()`: the speed that one more equation of yours asks for, such as `pump.m_flow ~ 5` or `pump.port_b.p ~ 3.0e5`. Or [`Shaft`](@ref): then the pump has a port `shaft`, a `Flange` of ModelingToolkitStandardLibrary, for a motor and an inertia.
  It takes the torque `W / w`, which goes to 0 with the speed; of a `PumpMap` that of the map, also at rest. The shaft drives one pump, also with `n_parallel`: for a common shaft join several pumps to it. TRANSFORM: `Pump_wShaft`, `Pump_Mechanical`.
- `efficiency`, for a pump that pushes forward: the shaft power is the flow times the pressure rise over `rho * efficiency`. Where the flow
  turns back or the pressure falls it is 0, as in a pump at rest; for a running pump it is not right there.
- `power`: in its place a [`PowerCurve`](@ref), for any flow. All the power heats the fluid. Below a hundredth of the `V_flow` of the parabola or of the largest
  flow of the curve, part of it is lost, because the fluid would become infinitely hot without flow. Where that matters, give the lost part as heat to a
  `MixingVolume` behind the pump.
- `check`: whether nothing may flow back. This takes 0.005 % of the head without flow; of a `HeadCurve`, of the largest head in size, or of 1 m if that is more.
- The density is that of the fluid that would enter at `port_a`, also when the flow turns back, as in `Pump_Controlled`.
- `n_parallel`: number of equal pumps. The ports carry the flow of all, `m_flow` and `W` are of one.
"""
@component function Pump(; name, medium, head, efficiency = nothing, power = nothing, speed = 1, check = false, n_parallel = 1, g_n = 9.80665)
    count(!isnothing, (efficiency, power, head isa PumpMap ? head : nothing)) == 1 ||
        throw(ArgumentError("give a pump either an efficiency or a power curve, and with a PumpMap neither"))
    q = Quantities()
    systems = []
    w_nominal = nothing
    if speed isa Shaft
        @named shaft = Flange()
        push!(systems, shaft)
        w_nominal = quantity!(q, :w_nominal, speed.w_nominal)
        speed = D(shaft.phi) / w_nominal
    end
    if speed isa Input
        speed = only(@variables speed(t) [description = "Speed over the nominal one", guess = 1.0])
        push!(q.variables, speed)
    else
        speed = quantity!(q, :speed, speed)
    end
    efficiency === nothing || (efficiency = quantity!(q, :efficiency, efficiency))
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    pars = @parameters n_parallel = n_parallel g_n = g_n
    # Where the search for a start begins; from 0 it could end at a flow far beyond the curve
    rho_guess, V_guess = fluid_state(medium, 1.0e5, 1.0e5).rho, flow_size(head)
    vars = @variables begin
        m_flow(t), [description = "Mass flow rate from a to b, one pump", guess = rho_guess * V_guess]
        V_flow(t), [description = "Volume flow rate, one pump, with the density before the pump", guess = V_guess]
        rho(t), [description = "Density before the pump", guess = rho_guess]
        dp(t), [description = "Pressure rise"]
        W(t), [description = "Shaft power, one pump"]
    end
    eqs = [
        q.equations
        rho ~ fluid_state(medium, port_a.p, instream(port_a.h_outflow)).rho
        m_flow ~ rho * V_flow
        dp ~ port_b.p - port_a.p
        port_a.m_flow ~ n_parallel * m_flow
    ]
    if check
        # Either the flow or the missing head follows from s, as in `CheckValve`; an open one costs 0.005 % of `head_size`
        @variables s(t) [description = "Flow over its usual size, or below 0 the missing head over a tenth of its usual size", guess = 1.0]
        push!(vars, s)
        flow = ramp(s, 1.0e-3)
        push!(eqs, V_flow ~ flow_size(head) * flow)
        push!(eqs, dp ~ rho * g_n * (pump_head(head, V_flow, speed) - 0.1 * head_size(head) * (s - flow)))
    else
        push!(eqs, dp ~ rho * g_n * pump_head(head, V_flow, speed))
    end
    # The torque of a shaft is W / w, without a division by 0 at rest. W is reduced with it, so that the fluid gets what the shaft gives
    turning = w_nominal === nothing ? 1 : speed^2 / (speed^2 + 1.0e-6)
    small = 0.01 * rho * flow_size(head)
    per_flow = W / ifelse(abs(m_flow) > small, abs(m_flow), (m_flow^2 / small + small) / 2)
    if head isa PumpMap
        dh_a = dh_b = per_flow
        torque = rho / head.rho * pump_torque(head, V_flow, speed)
        push!(eqs, W ~ speed * torque)
        w_nominal === nothing || push!(eqs, only(systems).tau ~ torque / w_nominal)
        full = nothing
    elseif power === nothing
        dh_a, dh_b = 0, turning * max(dp, 0) / (rho * efficiency)
        full = max(m_flow, 0) * max(dp, 0) / (rho * efficiency)
    else
        full = rho / power.rho * pump_power(power, V_flow, speed)
        dh_a = dh_b = per_flow
    end
    full === nothing || push!(eqs, W ~ turning * full)
    w_nominal === nothing || full === nothing || push!(eqs, only(systems).tau ~ speed / (speed^2 + 1.0e-6) * full / w_nominal)
    append!(eqs, passes_through(port_a, port_b, medium; dh_a, dh_b))
    return System(eqs, t, [q.variables; vars], [q.parameters; pars]; name, systems = [port_a; port_b; systems])
end

"""
    MassFlowPump(; name, medium, m_flow, efficiency = nothing)

Moves the mass flow rate `m_flow` from `port_a` to `port_b`, whatever the pressures are; a number or an expression in time. With an `efficiency` the
fluid takes up the shaft power, as in a [`Pump`](@ref). TRANSFORM: `Fluid.Machines.Pump_SimpleMassFlow`, which adds no heat.
"""
@component function MassFlowPump(; name, medium, m_flow, efficiency = nothing)
    q = Quantities()
    m_flow = quantity!(q, :m_flow, m_flow)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    rho = fluid_state(medium, port_a.p, instream(port_a.h_outflow)).rho
    dh_b = efficiency === nothing ? 0 : max(port_b.p - port_a.p, 0) / (rho * quantity!(q, :efficiency, efficiency))
    eqs = [q.equations; port_a.m_flow ~ m_flow; passes_through(port_a, port_b, medium; dh_b)]
    return System(eqs, t, q.variables, q.parameters; name, systems = [port_a, port_b])
end
