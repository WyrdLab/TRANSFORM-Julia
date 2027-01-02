export Fitting, FluidInertia

"""
    Fitting(; name, medium, loss, dheight = 0, buoyant = false, dp_small = 1.0, g_n = 9.80665)

A bend, a change of diameter, an orifice or another short part with a pressure loss. Without volume and without heat loss. It sets the flow at both
ends: join them to something that sets the pressure. TRANSFORM: the models in `Fluid.FittingsAndResistances`.

- `loss`: a [`FixedLoss`](@ref), [`Bend`](@ref), [`Cone`](@ref), [`SuddenChange`](@ref), [`SpacerGrid`](@ref) or [`PipeLoss`](@ref), with its numbers at `fitting.loss`. The velocities are not part of the pressure: where
  the diameter changes, `port_a.p - port_b.p` is the loss only, as everywhere in TRANSFORM.
- `dheight`: how much higher `port_b` is than `port_a` in m. The fluid on the way is that which would enter at `port_a`, also when the flow turns back. TRANSFORM: `ElevationChange`.
- `buoyant = true`: only the difference of the densities on both sides drives the flow, over the height `dheight`, whatever the pressures. Light fluid rises from `port_a` to a `port_b` above it while heavier fluid is there; otherwise
  nothing flows. It stands for a whole loop, so the fluid keeps its enthalpy. TRANSFORM: `Buoyancy_withFriction` and `Buoyancy_specifyFriction`.
- `dp_small`: below this loss in Pa less flows, see `signed_root`.

Below a Reynolds number of 10 the coefficients stay as they are at 10, except in a `PipeLoss`. A coefficient K below 1e-6, as of a cone that does not change the diameter, counts as 1e-6.
"""
@component function Fitting(; name, medium, loss, dheight = 0, buoyant = false, dp_small = 1.0, g_n = 9.80665)
    option = loss
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    loss = closure_system(option; name = :loss)
    pars = @parameters dheight = dheight dp_small = dp_small g_n = g_n
    vars = @variables begin
        m_flow(t), [description = "Mass flow rate from a to b"]
        dp(t), [description = "Pressure loss, without the height"]
    end
    a = fluid_state(medium, port_a.p, instream(port_a.h_outflow))
    b = fluid_state(medium, port_b.p, instream(port_b.h_outflow))
    lift = buoyant ? 0 : g_n * dheight
    eqs = [
        dp ~ (buoyant ? max(0, g_n * dheight * (b.rho - a.rho)) : port_a.p - port_b.p - a.rho * g_n * dheight)
        m_flow ~ fitting_m_flow(option, loss, dp, a, b, m_flow, dp_small)
        port_a.m_flow ~ m_flow
        passes_through(port_a, port_b, medium; dh_a = lift, dh_b = -lift)
    ]
    return System(eqs, t, vars, pars; name, systems = [port_a, port_b, loss])
end

function small_step(modified, observed, context, integrator)
    set_proposed_dt!(integrator, 1.0e-6)
    return modified
end

"""
    FluidInertia(; name, medium, length, area, m_flow_start = 0, check = false, m_flow_small = 1.0e-3)

The inertia of the fluid in a pipe of this `length` and flow `area`, without volume and without friction: what keeps a loop flowing after its pump has
stopped. Put it in a row with the pipe; one for all pipes of a loop will do, with the sum of their `length / area`. The run starts with the flow `m_flow_start`
in kg/s.

`check`: whether nothing may flow back, as with a check valve in the pipe. The flow then fades out below twice `m_flow_small` in kg/s, and the check opens gradually over the first 10 Pa: too much for a flow that so
little drives. A start with a flow backward begins at 0. At rest the solver can step over a short push of the pressure: give it the time with `tstops`, or a `dtmax`. Use this, and not a one-way valve, a
pump with `check` or a valve that closes, directly next to the inertia: the two would both set the flow, and the run stops when it reaches 0.
"""
@component function FluidInertia(; name, medium, length, area, m_flow_start = 0, check = false, m_flow_small = 1.0e-3)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    pars = @parameters length = length area = area m_flow_small = m_flow_small
    @variables m_flow(t) [description = "Mass flow rate from a to b"]
    dp = port_a.p - port_b.p
    events = []
    if check
        # Pressure backward slows the flow down, but less and less below `m_flow_small`, so that it ends at 0. Without a kink where it opens, or the solver stops
        opening, x = one_way(dp, 10.0), m_flow / m_flow_small
        # At rest nothing tells the solver that the check is about to open, and it stepped over a whole swing of the pressure. So it starts again there with a
        # small step. Above 0 while it flows, so that a steady flow makes no events. `NoInit`: no value changes, and the check of them stopped runs
        push!(events, SymbolicContinuousCallback([dp / 10.0 + x ~ 0], ImperativeAffect(small_step); reinitializealg = NoInit()))
        # The last term only leads back to 0 from below: without it a large step may end at a flow backward where dp is 0
        dp = opening + (dp - opening) * (1 - ramp(2 - x, 2)) + 10 * ramp(-x, 1)
    end
    eqs = [
        D(m_flow) ~ area / length * dp
        port_a.m_flow ~ m_flow
        passes_through(port_a, port_b, medium)
    ]
    return System(eqs, t, [m_flow], pars; name, systems = [port_a, port_b], initial_conditions = [m_flow => check ? max(0, m_flow_start) : m_flow_start], continuous_events = events)
end
