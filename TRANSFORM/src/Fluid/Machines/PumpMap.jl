export PumpMap, pump_torque, specific_speed, suction_head, resized, PressurePump, DrySteamBackflow, Compressor

include("pump_sets.jl")

const Spline = NTuple{3, Vector{Float64}} # places, values, slopes

"""
    PumpMap(set = :radial; V_flow, head, rho, efficiency = 0.8, curve = nothing, power = nothing)

Head and torque of a pump whatever way it turns and the fluid flows: also as a brake, as a turbine, or with a flow driven backwards. Give it as `head` of
a [`Pump`](@ref), which then needs neither `efficiency` nor `power`. TRANSFORM: `Pump_FourQuadrant`, `TurboPump` and `TurboPump_homologouscurves`.

- `set`: measured behaviour of a pump of the same kind, made relative to its best point. `:radial`, `:mixed` and `:axial` are of Wylie and Streeter (1978), for a
  `specific_speed` of 35, 147 and 261 in rpm, m³/s and m; `:bingham`, `:loft`, `:semiscale` and `:westinghouse` are pumps of reactors, from the TRACE manual (NRC, ML071720510). Or a
  set of your own, `(; theta_h, h, theta_beta, beta)`: over the angle `π + atan(flow, speed)` from 0 to 2π, both relative, the head and the torque over `flow² + speed²`.
- `V_flow`, `head`, `efficiency` and `rho`: flow in m³/s, head in m, efficiency and density of the fluid at the nominal speed, where the pump is at its best.
- `curve`: a [`HeadCurve`](@ref) of this very pump at the nominal speed, which the map then follows between its ends. Beyond them it goes over to the set. The torque follows from the head and the
  `efficiency`, a number or a vector with one for each flow of the curve. From no flow to its second point, or to half the nominal flow if that is less, it goes over from the torque of the set.
- `power`: a [`PowerCurve`](@ref) of this pump, in place of the `efficiency`. A `curve` with flows below 0 needs it.

Between two points a curve of this pump never leaves the range of their values. In TRANSFORM one that both rises and falls may (3 % less torque at one place of its `Pump_FourQuadrant_CurveSweep`),
and it takes the nominal torque from a straight line between two points of a power curve. The `:westinghouse` set has only one point between speeds of 0 and -1 times the flow. What lies between is a guess, and
the torque there can be several times that of TRANSFORM's guess.

In a pump on a [`Shaft`](@ref) the torque is that of the map, also at rest.
"""
struct PumpMap{O} <: AbstractPumpHead
    V_flow::Float64
    head::Float64
    torque::Float64 # the power at the best point, in W
    rho::Float64
    set_head::Spline
    set_torque::Spline
    own_head::Union{Nothing, Spline} # over the relative flow
    own_torque::O
end
function PumpMap(set = :radial; V_flow, head, rho, curve = nothing, power = nothing, efficiency = power === nothing ? 0.8 : nothing)
    (power === nothing) == (efficiency === nothing) && throw(ArgumentError("give either an efficiency or a power curve"))
    (; theta_h, h, theta_beta, beta) = set isa Symbol ? PUMP_SETS[set] : set
    own(V_flows, values, usual) = (V_flows ./ V_flow, values ./ usual, smooth_slopes(V_flows ./ V_flow, values ./ usual))
    set_head, set_torque = around(theta_h, h, monotone_slopes), around(theta_beta, beta, akima_slopes)
    own_head = curve === nothing ? nothing : own(curve.V_flows, curve.heads, head)
    hydraulic = rho * 9.80665 * head * V_flow
    if power !== nothing
        torque = pump_power(power, V_flow, 1.0) * rho / power.rho
        own_torque = own(power.V_flows, power.powers .* (rho / power.rho), torque)
    elseif curve === nothing
        torque, own_torque = hydraulic / efficiency, nothing
    else
        curve.V_flows[1] < 0 && throw(ArgumentError("a curve with flows below 0 needs the power: there an efficiency says nothing about it"))
        efficiencies = own(curve.V_flows, filled(efficiency, length(curve.V_flows)), 1)
        nominal = spline(efficiencies, 1.0)[1]
        torque, own_torque = hydraulic / nominal, EfficiencyTorque(own_head, efficiencies, nominal, set_torque)
    end
    return PumpMap(V_flow, head, torque, rho, set_head, set_torque, own_head, own_torque)
end

# Two points more at each end, so that the slopes are the same where the circle closes. In TRANSFORM they are those of a line that ends there
function around(angles, values, slopes)
    n = length(angles) - 1
    angles = [angles[n - 1] - 2π; angles[n] - 2π; 0.0; angles[2:n]; 2π; angles[2] + 2π; angles[3] + 2π]
    values = [values[n - 1]; values[n]; values[1:n]; values[1]; values[2]; values[3]]
    return (angles, collect(Float64, values), slopes(angles, values))
end
# As the tables of TRANSFORM: of Fritsch and Butland (1984) for the head, which has no hump where the points have none, and of Akima (1970) for the torque
function monotone_slopes(x, y)
    h, s = diff(x), diff(y) ./ diff(x)
    return [s[1]; [s[i] * s[i + 1] <= 0 ? 0.0 : 3 * (h[i] + h[i + 1]) / ((h[i] + 2h[i + 1]) / s[i] + (h[i + 1] + 2h[i]) / s[i + 1]) for i in 1:(length(s) - 1)]; s[end]]
end
function akima_slopes(x, y)
    s = diff(y) ./ diff(x)
    s = [3s[1] - 2s[2]; 2s[1] - s[2]; s; 2s[end] - s[end - 1]; 3s[end] - 2s[end - 1]]
    return map(eachindex(x)) do i
        before, after = abs(s[i + 1] - s[i]), abs(s[i + 3] - s[i + 2])
        before + after == 0 ? (s[i + 1] + s[i + 2]) / 2 : (after * s[i + 1] + before * s[i + 2]) / (before + after)
    end
end

# The torque from the head and the efficiency at the nominal speed. Without flow they say nothing about it
struct EfficiencyTorque
    head::Spline
    efficiency::Spline
    nominal::Float64
    from::Float64 # the flow from which on it holds
    join::NTuple{4, Float64} # value and slope without flow, value and slope there
end
function EfficiencyTorque(head, efficiency, nominal, set_torque)
    flows = head[1]
    flows[1] > 0 && return EfficiencyTorque(head, efficiency, nominal, -Inf, (0.0, 0.0, 0.0, 0.0)) # the curve begins with a flow, and below it `over_squares` goes on from there
    from = min(flows[2], 0.5)
    return EfficiencyTorque(head, efficiency, nominal, from, (spline(set_torque, float(π))..., of_efficiency(head, efficiency, nominal, from)...))
end
function of_efficiency(head, efficiency, nominal, v)
    (h, dh), (e, de) = spline(head, v), spline(efficiency, v)
    return nominal * h * v / e, nominal * ((dh * v + h) / e - h * v * de / e^2)
end
ends(own::Spline) = (own[1][1], own[1][end])
ends(own::EfficiencyTorque) = ends(own.head)
at_flow(own::Spline, v) = spline(own, v)
at_flow(own::EfficiencyTorque, v) = plain(v) < own.from ? cubic_hermite(v, 0.0, own.from, own.join[1], own.join[3], own.join[2], own.join[4]) : of_efficiency(own.head, own.efficiency, own.nominal, v)

flow_size(map::PumpMap) = map.V_flow
head_size(map::PumpMap) = max(pump_head(map, 0.0, 1.0), map.head)

# The head or the torque over flow² + speed², at an angle
function over_squares(set, own, theta)
    value, _ = spline(set, theta)
    own === nothing && return value
    # Within the own curve its value. Beyond, the set, plus the difference and its slope at the end of the curve, which fade until the speed is 0
    from, to = π .+ atan.(ends(own))
    at = clamp(theta, from, to)
    v = tan(at - π)
    y, dy = at_flow(own, v)
    value_at, slope_at = spline(set, at)
    away = plain(theta) < from ? (from - theta) / (from - π / 2) : plain(theta) > to ? (theta - to) / (3π / 2 - to) : zero(theta)
    plain(away) >= 1 && return value
    return value + (1 - away^2 * (3 - 2away)) * (y / (1 + v^2) - value_at + (dy - 2v * y / (1 + v^2) - slope_at) * (theta - at))
end
function spline((xs, ys, slopes)::Spline, x)
    i = clamp(searchsortedlast(xs, plain(x)), 1, length(xs) - 1)
    return cubic_hermite(x, xs[i], xs[i + 1], ys[i], ys[i + 1], slopes[i], slopes[i + 1])
end
function of_squares(set, own, flow, speed)
    squares = flow^2 + speed^2
    plain(squares) == 0 && return zero(squares) # no angle
    return squares * over_squares(set, own, π + atan(flow, speed))
end
function pump_head(map::PumpMap, V_flow::PlainReal, speed::PlainReal)
    flow = V_flow / map.V_flow
    return map.head * (of_squares(map.set_head, map.own_head, flow, speed) - rounding_at_rest(flow, speed))
end

"""
    pump_torque(map, V_flow, speed)

The torque of a [`PumpMap`](@ref) for the density of its best point, times the nominal speed in rad/s: in W. Times the `speed` over the nominal one it is the power.
"""
pump_torque(map::PumpMap, V_flow::PlainReal, speed::PlainReal) = map.torque * of_squares(map.set_torque, map.own_torque, V_flow / map.V_flow, speed)
@register_symbolic pump_torque(map::PumpMap, V_flow, speed)

"""
    specific_speed(w, V_flow, head)

Of a pump at its best point, in rpm, m³/s and m, from the speed in rad/s. It says which set of a [`PumpMap`](@ref) is the nearest. Times 51.6 it is in rpm, US gallons per minute and feet.
"""
specific_speed(w, V_flow, head) = 30 / π * w * sqrt(V_flow) / head^0.75

"""
    suction_head(medium, p, T; g_n = 9.80665)

How far in m the pressure before a pump is above that at which the liquid boils (net positive suction head available). Compare it with what the maker asks for.
"""
suction_head(medium, p, T; g_n = 9.80665) = head_above_boiling(medium, p, T) / g_n
head_above_boiling(medium::AbstractMedium, p::PlainReal, T::PlainReal) = (p - saturation_pressure(medium, T)) / density(medium, p, enthalpy(medium, p, T))
@register_symbolic head_above_boiling(medium::AbstractMedium, p, T)

"""
    resized(curve, ratio; trimmed = false)

The curve of a pump with an impeller `ratio` times as wide: the head grows with its square, and the flow with its third power if the whole pump has grown. With `trimmed = true` only the
impeller was turned down in the same casing, and the flow goes with the ratio itself. For every kind of head, and for a [`PowerCurve`](@ref). TRANSFORM: `diameter` and `ImpellerScaling`.
"""
function resized(curve, ratio; trimmed = false)
    flow, head = ratio^(trimmed ? 1 : 3), ratio^2
    curve isa QuadraticHead && return QuadraticHead(; V_flow = flow * curve.V_flow, head = head * curve.head, head_shutoff = head * curve.head_shutoff)
    curve isa HeadCurve && return HeadCurve(flow * curve.V_flows, head * curve.heads)
    curve isa PowerCurve && return PowerCurve(flow * curve.V_flows, flow * head * curve.powers; curve.rho)
    return PumpMap(flow * curve.V_flow, head * curve.head, flow * head * curve.torque, curve.rho, curve.set_head, curve.set_torque, curve.own_head, curve.own_torque)
end

"""
    PressurePump(; name, medium, p_out or dp)

An ideal pump that holds the pressure `p_out` behind it, or the pressure rise `dp`, in Pa: a number or an expression in time. What flows follows from the rest of the circuit.
It adds no heat to the fluid. TRANSFORM: `Fluid.Machines.Pump_PressureBooster`.
"""
@component function PressurePump(; name, medium, p_out = nothing, dp = nothing)
    (p_out === nothing) == (dp === nothing) && throw(ArgumentError("give either p_out or dp"))
    q = Quantities()
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    p = dp === nothing ? quantity!(q, :p_out, p_out) : port_a.p + quantity!(q, :dp, dp)
    eqs = [q.equations; port_b.p ~ p; passes_through(port_a, port_b, medium)]
    return System(eqs, t, q.variables, q.parameters; name, systems = [port_a, port_b])
end

"""
    DrySteamBackflow(; name, medium)

Lets steam pass from `port_a` to `port_b` as it is. What flows back leaves `port_a` as steam that is just dry, whatever is behind `port_b`: between a turbine and the
liquid and steam of a condenser. The heat this needs is not taken from anywhere. TRANSFORM: `Fluid.Machines.ReverseVapourEnthalpy`.
"""
@component function DrySteamBackflow(; name, medium)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    dh_a = saturation_state(medium, port_a.p).h_v - instream(port_b.h_outflow)
    return System([port_a.p ~ port_b.p; passes_through(port_a, port_b, medium; dh_a)], t, [], []; name, systems = [port_a, port_b])
end

"""
    Compressor(; name, medium, efficiency, m_flow or p_ratio, efficiency_mech = 1, shaft = nothing, w_small = 1.0)

Compresses a gas from `port_a` to `port_b`. TRANSFORM has only its base model, `PartialCompressor`.

- `efficiency`: the enthalpy rise without losses over the real one. A number or an expression in time, like all that follow.
- `m_flow` in kg/s, or the pressure ratio `p_ratio`; the other one follows from the circuit. Each may be an expression of the variables of other components, as of a compressor map.
- `shaft = Shaft(w_nominal)`: the compressor has a port `shaft`, where it takes the torque that gives this power. Below the speed `w_small` in rad/s torque and enthalpy rise go to 0. The torque turns round with the rotation.
  The nominal speed does not count. For a start from rest let the flow or the pressure ratio follow the speed, or set a large `w_small`: with a given flow the torque at 1 rad/s is the whole power.
- `W`: the power at the shaft; `efficiency_mech` of it reaches the gas. Gas that flows back is not compressed and takes no power.
"""
@component function Compressor(; name, medium, efficiency, m_flow = nothing, p_ratio = nothing, efficiency_mech = 1, shaft = nothing, w_small = 1.0)
    (m_flow === nothing) == (p_ratio === nothing) && throw(ArgumentError("give either m_flow or p_ratio"))
    q = Quantities()
    efficiency = quantity!(q, :efficiency, efficiency)
    efficiency_mech = quantity!(q, :efficiency_mech, efficiency_mech)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    systems = [port_a, port_b]
    given = m_flow === nothing ? port_b.p ~ quantity!(q, :p_ratio, p_ratio) * port_a.p : port_a.m_flow ~ quantity!(q, :m_flow, m_flow)
    @variables dh(t) [description = "Enthalpy rise, J/kg"] W(t) [description = "Power at the shaft"]
    h_in = instream(port_a.h_outflow)
    full = isentropic_rise(medium, port_a.p, h_in, port_b.p) / efficiency
    power = max(port_a.m_flow, 0) * full / efficiency_mech
    turning = 1 # 0 at rest
    eqs = [q.equations; given]
    if shaft !== nothing
        w_small = quantity!(q, :w_small, w_small)
        @named shaft = Flange()
        push!(systems, shaft)
        w = D(shaft.phi)
        per_speed = ifelse(abs(w) >= w_small, 1 / ifelse(abs(w) >= w_small, w, 1), w * (3 - 2abs(w) / w_small) / w_small^2)
        turning = w * per_speed
        push!(eqs, shaft.tau ~ power * per_speed)
    end
    append!(eqs, [dh ~ turning * full, W ~ turning * power, passes_through(port_a, port_b, medium; dh_b = dh)...])
    return System(eqs, t, [q.variables; dh; W], q.parameters; name, systems)
end
isentropic_rise(medium::AbstractMedium, p::PlainReal, h::PlainReal, p_out::PlainReal) = isentropic_enthalpy(medium, p, h, p_out) - h
@register_symbolic isentropic_rise(medium::AbstractMedium, p, h, p_out)
