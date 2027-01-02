export PlugFlowPipe, FlowDivider

"""
    PlugFlowPipe(; name, medium, V)

A long pipe of `V` m³ in which nothing mixes: what enters comes out as it was after one filling of the pipe has passed, whichever way it flows. At the start it is filled with a straight line between what stands at both
ends. It holds the same mass at all times, so unlike a [`GenericPipe`](@ref) it does not set a pressure, and it needs no fine division to carry a front. It has no friction: put a [`Fitting`](@ref) with a [`PipeLoss`](@ref)
in a row with it. TRANSFORM: `TransportDelayPipe`.

Variables: `m_flow` from a to b and `x`, the fillings that have passed. A jump that comes in is taken as a straight line over the step of the solver before it, and leaves as it came in: `dtmax` says how sharp it is.
"""
@component function PlugFlowPipe(; name, medium, V)
    @named port_a = FluidPort(; medium)
    @named port_b = FluidPort(; medium)
    pars = @parameters begin
        V = V, [description = "Volume in m³"]
        past::PlugPath = PlugPath(), [tunable = false, description = "What has entered so far"]
    end
    entering(port) = [instream(port.h_outflow); [instream(C) for C in outflow_traces(port, medium)]]
    n = length(entering(port_a))
    vars = @variables begin
        m_flow(t), [description = "Mass flow rate from a to b"]
        x(t), [description = "Fillings of the pipe that have passed from a to b"]
        (at_a(t))[1:n], [description = "Specific enthalpy, and the concentrations, of what stands outside at a"]
        (at_b(t))[1:n], [description = "The same at b"]
    end
    rho = ifelse(m_flow >= 0, fluid_state(medium, port_a.p, at_a[1]).rho, fluid_state(medium, port_b.p, at_b[1]).rho)
    now = [t; x; collect(at_a); collect(at_b)]
    leaves(k, at_end) = leaving(past, k, at_end, now)
    eqs = [
        [at_a[k] ~ value for (k, value) in enumerate(entering(port_a))]
        [at_b[k] ~ value for (k, value) in enumerate(entering(port_b))]
        D(x) ~ m_flow / (rho * V)
        port_a.m_flow ~ m_flow
        port_b.m_flow ~ -m_flow
        port_a.p ~ port_b.p
        [out ~ leaves(k, false) for (k, out) in enumerate([port_a.h_outflow; outflow_traces(port_a, medium)])]
        [out ~ leaves(k, true) for (k, out) in enumerate([port_b.h_outflow; outflow_traces(port_b, medium)])]
    ]
    # After each step the path gets one point more. The integrator need not start again for it: nothing it has seen changes
    record = ImperativeAffect(; observed = (; now = now, past)) do modified, observed, ctx, integrator
        push_point!(observed.past, observed.now)
        derivative_discontinuity!(integrator, false)
        return modified
    end
    first = ImperativeAffect(; modified = (; past), observed = (; now = now)) do modified, observed, ctx, integrator
        return (; past = PlugPath([collect(Float64, observed.now)])) # a new one: a solution of an earlier run keeps its own
    end
    each_step = SymbolicDiscreteCallback(t > -Inf, record; initialize = first, reinitializealg = NoInit())
    return System(eqs, t, vars, pars; name, systems = [port_a, port_b], initial_conditions = [x => 0.0], discrete_events = [each_step])
end

# Points (t, x, what stands at a, what stands at b), one for each step
struct PlugPath
    points::Vector{Vector{Float64}}
end
PlugPath() = PlugPath(Vector{Float64}[])
push_point!(path::PlugPath, now) = push!(path.points, collect(Float64, now))

# What was at place z of the pipe when x was X stays at z - X. So what is at an end now entered when x was last equal to what it is now (at this end), or one filling away (at the other)
function leaving(path::PlugPath, k::Real, at_b::Bool, now::AbstractVector)
    n = (length(now) - 2) ÷ 2
    a, b = 2 + Int(k), 2 + n + Int(k)
    here, there, filling = at_b ? (b, a, -1) : (a, b, 1)
    points, x = path.points, now[2]
    i = searchsortedlast(points, now; by = first, lt = (u, v) -> plain(u) < plain(v))
    isempty(points) && return now[here]
    later, place, moved = now, x, false # `place`: x where the last rest ended, so that no step of the path is left out behind it
    while i >= 1
        earlier = points[i]
        i -= 1
        # At rest what stands outside does not matter. The solver lets the fluid drift a little there, which is no flow that comes in
        if abs(plain(earlier[2]) - plain(place)) <= 1.0e-6 + 1.0e-9 * abs(plain(x))
            later = earlier
            continue
        end
        # It flows in at this end, or did so before it stopped
        !moved && (plain(x) > plain(earlier[2])) != at_b && return later[here]
        passed(target) = (plain(earlier[2]) - plain(target)) * (plain(place) - plain(target)) <= 0
        between(target, j) = earlier[j] + (later[j] - earlier[j]) * (target - earlier[2]) / (place - earlier[2])
        # One filling away: it entered at the other end. Or it came in here and has turned round on its way
        passed(x + filling) && return between(x + filling, there)
        moved && passed(x) && return between(x, here)
        later, place, moved = earlier, earlier[2], true
    end
    # It was in the pipe at the start
    z, start = (at_b ? 1 : 0) - x, points[1]
    return start[a] + (start[b] - start[a]) * clamp(z, 0, 1)
end
@register_symbolic leaving(path::PlugPath, k::Real, at_b::Bool, now::AbstractVector)

"""
    FlowDivider(; name, medium, n)

Between the flow at `port_all` and one of `n` equal flows at `port_one`, for parts that have no `n_parallel`. Put one at each end. TRANSFORM: `parallelFlow`.
"""
@component function FlowDivider(; name, medium, n)
    @named port_all = FluidPort(; medium)
    @named port_one = FluidPort(; medium)
    @parameters n = n [description = "Number of equal flows"]
    eqs = [
        port_all.m_flow + n * port_one.m_flow ~ 0
        port_all.p ~ port_one.p
        port_all.h_outflow ~ instream(port_one.h_outflow)
        port_one.h_outflow ~ instream(port_all.h_outflow)
        [a ~ instream(b) for (a, b) in zip(outflow_traces(port_all, medium), outflow_traces(port_one, medium))]
        [b ~ instream(a) for (a, b) in zip(outflow_traces(port_all, medium), outflow_traces(port_one, medium))]
    ]
    return System(eqs, t, [], [n]; name, systems = [port_all, port_one])
end
