export Valve, CheckValve, LinearFlow, LiquidFlow, GasFlow, VaporizingFlow, KineticFlow, TemperatureDrivenFlow, flow_area, flow_area_Kv, flow_area_Cv, equal_percentage, quadratic_opening

"""
    AbstractValveFlow

How much flows through a valve. A new one defines `valve_m_flow(option, parameters, a, b, check)` in kg/s for the open valve, with
the pressure `p`, density `rho` and temperature `T` of the fluid that would enter at each side in `a` and `b`, and the `medium`. `check` is `true` if nothing may flow from
`b` to `a`.
"""
abstract type AbstractValveFlow end

"    LinearFlow(R)\n\nA flow in proportion to the pressure loss: `R` in Pa/(kg/s), above 0. With a check function less flows below 10 Pa. TRANSFORM: `ValveLinear`, `SpecifiedResistance`."
struct LinearFlow <: AbstractValveFlow
    R::Float64
end
function valve_m_flow(::LinearFlow, parameters, a, b, check)
    dp = a.p - b.p
    return (check ? one_way(dp, 10.0) : dp) / parameters.R # without a kink at 0, see `signed_root`
end

"""
    LiquidFlow(A; dp_small = 10.0)

`A * sqrt(rho * dp)`, for a fluid whose density hardly changes in the valve. `A` is the flow coefficient in m², called Av in
TRANSFORM's `ValveIncompressible`; find it with [`flow_area`](@ref). Below the pressure loss `dp_small` in Pa the root is rounded, see
`signed_root`.
"""
struct LiquidFlow <: AbstractValveFlow
    A::Float64
    dp_small::Float64
    LiquidFlow(A; dp_small = 10.0) = new(A, dp_small)
end
valve_m_flow(::LiquidFlow, parameters, a, b, check) =
    parameters.A * signed_root(a.p - b.p, a.rho, check ? 0 : b.rho, parameters.dp_small)

"""
    GasFlow(A; choked = 0.5, dp_small = 10.0)

As [`LiquidFlow`](@ref) for a gas or steam, which expands in the valve. The flow is largest (choked) where the pressure loss is the part
`choked` of the pressure before the valve, called `Fxt` in TRANSFORM's `ValveCompressible` (IEC 60534). Keep `dp_small` far below that.
"""
struct GasFlow <: AbstractValveFlow
    A::Float64
    choked::Float64
    dp_small::Float64
    GasFlow(A; choked = 0.5, dp_small = 10.0) = new(A, choked, dp_small)
end
function valve_m_flow(::GasFlow, parameters, a, b, check)
    (; A, choked, dp_small) = parameters
    p = max(a.p, b.p)
    x = max(-choked, min(choked, (a.p - b.p) / p))
    return A * (1 - abs(x) / (3choked)) * signed_root(p * x, a.rho, check ? 0 : b.rho, dp_small)
end

"""
    VaporizingFlow(A; F_L = 0.9, dp_small = 10.0)

As [`LiquidFlow`](@ref) for hot water or another liquid that boils where it is fastest. The flow no longer grows (choked) from the pressure loss `F_L^2 * (p - F_F * p_sat)` on, with the pressure `p` before the valve, the boiling
pressure `p_sat` of the liquid there and `F_F = 0.96 - 0.28 * sqrt(p_sat / p_critical)` (IEC 60534). `F_L`: the pressure recovery factor of the valve. Only for a liquid before the valve; for steam take a [`GasFlow`](@ref).
TRANSFORM: `ValveVaporizing`, which does not limit a flow that turns back.
"""
struct VaporizingFlow <: AbstractValveFlow
    A::Float64
    F_L::Float64
    dp_small::Float64
    VaporizingFlow(A; F_L = 0.9, dp_small = 10.0) = new(A, F_L, dp_small)
end
function valve_m_flow(::VaporizingFlow, parameters, a, b, check)
    (; A, F_L, dp_small) = parameters
    function largest(side)
        p_sat = saturation_pressure(side.medium, side.T)
        return F_L^2 * max(0, side.p - (0.96 - 0.28 * sqrt(p_sat / saturation_state(side.medium, p_sat).p_critical)) * p_sat)
    end
    dp = a.p - b.p
    return A * signed_root(ifelse(dp >= 0, min(dp, largest(a)), -min(-dp, largest(b))), a.rho, check ? 0 : b.rho, dp_small)
end

"""
    KineticFlow(area; R_gas, share = 1)

Molecules that fly from one side to the other, as at a surface where a liquid evaporates, in a very thin gas: `share * area * sqrt(1 / (2π * R_gas * T)) * dp`. `R_gas`: the gas constant over the molar mass in J/(kg·K).
TRANSFORM: `GasKineticTheory`.
"""
struct KineticFlow <: AbstractValveFlow
    area::Float64
    share::Float64
    R_gas::Float64
    KineticFlow(area; R_gas, share = 1) = new(area, share, R_gas)
end
function valve_m_flow(::KineticFlow, parameters, a, b, check)
    dp = a.p - b.p
    return parameters.share * parameters.area * (check ? one_way(dp, 10.0) : dp) / sqrt(2π * parameters.R_gas * ifelse(dp >= 0, a.T, b.T))
end

"    TemperatureDrivenFlow(k)\n\nA flow from the warm to the cold side, whatever the pressures: `k` in kg/(s·K). With a check less flows below 0.01 K. TRANSFORM: `MassTranportCoefficient`, where `k` is `alphaM0 * surfaceArea`."
struct TemperatureDrivenFlow <: AbstractValveFlow
    k::Float64
end
valve_m_flow(::TemperatureDrivenFlow, parameters, a, b, check) = parameters.k * (check ? one_way(a.T - b.T, 0.01) : a.T - b.T)

"""
    flow_area(; m_flow, dp, rho)
    flow_area(; m_flow, dp, rho, p, choked = 0.5)

The flow coefficient `A` in m² of an open valve that passes `m_flow` in kg/s at the pressure loss `dp`, with the density `rho` before
it. For a `dp` (and a `choked * p`) far above the `dp_small` of the valve. With the pressure `p` before it: for a [`GasFlow`](@ref). `flow_area_Kv(Kv)` and `flow_area_Cv(Cv)` convert a
coefficient in m³/h or in US gallons per minute.
"""
function flow_area(; m_flow, dp, rho, p = Inf, choked = 0.5)
    x = min(dp / p, choked)
    return m_flow / ((1 - x / (3choked)) * sqrt(rho * min(dp, choked * p)))
end
flow_area_Kv(Kv) = 27.7e-6 * Kv
flow_area_Cv(Cv) = 24.0e-6 * Cv

"Opening characteristic: the square of the opening."
quadratic_opening(opening) = opening^2
"""
    equal_percentage(opening; range = 20, linear = 0.01)

Opening characteristic: each step of the opening changes the flow by the same percentage, `range`-fold in all. Below the opening
`linear` it falls in a straight line to 0. For other numbers: `characteristic = x -> equal_percentage(x; range = 30)`.
"""
equal_percentage(opening; range = 20, linear = 0.01) =
    ifelse(opening > linear, float(range)^(opening - 1), opening / linear * float(range)^(linear - 1))

"""
    Valve(; name, medium, flow, opening = 1, characteristic = identity, check = false)

A valve without volume and without heat loss, which sets the flow at both ends: join them to something that sets the pressure.
With the default opening it is a fixed resistance. TRANSFORM: `ValveLinear`, `ValveIncompressible`, `ValveCompressible`, `ValveVaporizing`,
`StopValve`, `SpecifiedResistance`.

- `flow`: a [`LinearFlow`](@ref), [`LiquidFlow`](@ref), [`GasFlow`](@ref), [`VaporizingFlow`](@ref), [`KineticFlow`](@ref) or [`TemperatureDrivenFlow`](@ref).
- `opening`: 1 is open, and 0 closed with the characteristics here; a number or an expression in time.
- `characteristic`: the part of the full flow at an opening, such as [`quadratic_opening`](@ref) or [`equal_percentage`](@ref).
- `check`: whether nothing may flow from `b` to `a`.
"""
@component function Valve(; name, medium, flow, opening = 1, characteristic = identity, check = false)
    option = flow
    q = Quantities()
    opening = quantity!(q, :opening, opening)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    flow = closure_system(option; name = :flow)
    @variables m_flow(t) [description = "Mass flow rate from a to b"]
    side(port) = (; medium, port.p, fluid_state(medium, port.p, instream(port.h_outflow))...)
    eqs = [
        q.equations
        m_flow ~ characteristic(opening) * valve_m_flow(option, flow, side(port_a), side(port_b), check)
        port_a.m_flow ~ m_flow
        passes_through(port_a, port_b, medium)
    ]
    return System(eqs, t, [q.variables; m_flow], q.parameters; name, systems = [port_a, port_b, flow])
end

"""
    CheckValve(; name, medium, R = 0, dp_open = 100.0)

Lets fluid pass from `port_a` to `port_b` only. Its pressure loss in Pa is `dp_open` and `R` for each kg/s, which
may be 0. Below `dp_open` it opens gradually, and passes at most 1 g/s for each 100 Pa of `dp_open`. TRANSFORM: `Fluid.Valves.CheckValve`, which opens at 0 Pa. There the solver here stopped next to a small resistance.
"""
@component function CheckValve(; name, medium, R = 0, dp_open = 100.0)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    pars = @parameters R = R dp_open = dp_open
    # Either the flow or the missing pressure follows from s, so R = 0 divides nothing by 0
    @variables s(t) [description = "Mass flow rate in kg/s, or below 0 the missing pressure in bar", guess = 0.0]
    flow = ramp(s, 2dp_open / 1.0e5)
    eqs = [
        port_a.m_flow ~ flow
        port_a.p - port_b.p ~ R * flow + 1.0e5 * (s - flow)
        passes_through(port_a, port_b, medium)
    ]
    return System(eqs, t, [s], pars; name, systems = [port_a, port_b])
end

"What flows in at one port leaves at the other, with `dh_a` J/kg more at `port_a` and `dh_b` at `port_b`."
function passes_through(port_a, port_b, medium; dh_a = 0, dh_b = 0)
    traces_a, traces_b = outflow_traces(port_a, medium), outflow_traces(port_b, medium)
    return [
        port_a.m_flow + port_b.m_flow ~ 0
        port_a.h_outflow ~ instream(port_b.h_outflow) + dh_a
        port_b.h_outflow ~ instream(port_a.h_outflow) + dh_b
        Equation[a ~ instream(b) for (a, b) in zip(traces_a, traces_b)]
        Equation[b ~ instream(a) for (a, b) in zip(traces_a, traces_b)]
    ]
end
