export TwoRegionVessel, RisingBubbles, FallingDrops, SurfaceExchange, KineticExchange

"    RisingBubbles(diameter)\n\nSteam leaves boiling water as bubbles of this diameter in m, which rise by Stokes' law. That holds up to a Reynolds number of 1, in water at 70 bar for bubbles of 0.03 mm; larger ones rise slower than this says. TRANSFORM: `PhaseSeparationHypothesis`, from NUREG/CR-4449."
struct RisingBubbles
    diameter::Float64
end
"    FallingDrops(velocity = 0.79248)\n\nWater leaves wet steam as drops that fall with this velocity in m/s. TRANSFORM: `PhaseSeparation_TerminalVelocity`, from NUREG/CR-4449."
struct FallingDrops
    velocity::Float64
end
FallingDrops() = FallingDrops(0.79248)
"""
    SurfaceExchange(; condensation = 0, heat = 0, at_boiling_point = true)

What passes through the surface between water and steam: steam condenses on water below the boiling point, `condensation` in kg/(s·m²·K), and steam hotter than the boiling point gives off heat to it, `heat` in W/(m²·K), as in TRANSFORM's `BoilerDrum`.
With `at_boiling_point = false` both follow the difference between steam and water, as in its `Pressurizer`: then hot steam condenses faster, and water evaporates only if it is hotter than the steam.
"""
Base.@kwdef struct SurfaceExchange{C, H}
    condensation::C = 0
    heat::H = 0
    at_boiling_point::Bool = true
end
"    KineticExchange(; fraction = 1, heat = 0)\n\nAs [`SurfaceExchange`](@ref), but as much steam condenses as molecules strike the surface, times the `fraction` of them that stay. TRANSFORM: `GasKineticTheory`. It needs the gas constant per kg: `R_gas`, of water if not given."
Base.@kwdef struct KineticExchange{F, H}
    fraction::F = 1
    heat::H = 0
    R_gas::Float64 = 461.526
end

evaporating(delay, r) = r.x_l * r.m_l / delay
function evaporating(law::RisingBubbles, r)
    velocity = r.g_n * law.diameter^2 * (r.sat.rho_l - r.sat.rho_v) / (18 * r.sat.mu_l)
    void = r.x_l * r.rho_l / r.sat.rho_v
    return ifelse(r.x_l < 1, velocity * min(1.9 * void, 0.9 + 0.1 * void) * r.sat.rho_v * r.V_l / r.level, 0)
end
condensing(delay, r) = (1 - r.x_v) * r.m_v / delay
condensing(law::FallingDrops, r) = (1 - r.x_v) * r.m_v * law.velocity / (r.height - r.level)
surface_condensing(law::SurfaceExchange, r) = law.condensation * r.area * ((law.at_boiling_point ? r.sat.T : r.T_v) - r.T_l)
surface_heat(law::SurfaceExchange, r) = law.heat * r.area * (r.T_v - (law.at_boiling_point ? r.sat.T : r.T_l))
surface_heat(law::KineticExchange, r) = law.heat * r.area * (r.T_v - r.sat.T)
surface_condensing(law::KineticExchange, r) = law.fraction * r.area / sqrt(2π * law.R_gas * r.T_v) * (r.p - saturation_pressure(r.medium, r.T_l))

# What enters or leaves at a port with this enthalpy of what enters: the share `into` of what enters that gets to the water, the share `drawn` of what leaves that is water, the energy to both, and the steam that condenses for it
function split_flow(place::Union{InLiquid, InSteam}, m_flow, h_in, r)
    drawn, into = liquid_drawn(place, r.level), place isa InLiquid ? 1 : 0
    return (; into, drawn, H_l = semi_linear(m_flow, into * h_in, drawn * r.h_l), H_v = semi_linear(m_flow, (1 - into) * h_in, (1 - drawn) * r.h_v), condensed = 0)
end
function split_flow(::Spray, m_flow, h_in, r)
    x = clamp((h_in - r.sat.h_l) / (r.sat.h_v - r.sat.h_l), 0, 1)
    # The steam that heats the water to the boiling point
    condensed = semi_linear(m_flow, max(0, r.sat.h_l - h_in) / (r.h_v - r.sat.h_l), 0)
    return (;
        into = 1 - x, drawn = 0, condensed,
        H_l = semi_linear(m_flow, (1 - x) * r.sat.h_l, 0) + condensed * r.sat.h_l,
        H_v = semi_linear(m_flow, x * max(h_in, r.sat.h_v), r.h_v) - condensed * r.h_v,
    )
end
function split_flow(place::Riser, m_flow, h_in, r)
    x = max(0, (h_in - r.sat.h_l) / (r.sat.h_v - r.sat.h_l))
    x_steam = max(1 - (r.rho_v / r.rho_l)^place.exponent, x, 1.0e-9) # not drier than the mixture itself
    h_steam = r.sat.h_l + x_steam * (r.sat.h_v - r.sat.h_l)
    drawn, into = liquid_drawn(place, r.level), 1 - x / x_steam
    return (; into, drawn, H_l = semi_linear(m_flow, into * min(h_in, r.sat.h_l), drawn * r.h_l), H_v = semi_linear(m_flow, (1 - into) * h_steam, (1 - drawn) * r.h_v), condensed = 0)
end

"""
    TwoRegionVessel(; name, medium, shape, level_start, p_start, start_liquid = nothing, start_steam = nothing, ports, evaporation = 15, condensation = 15, surface = SurfaceExchange(), wall = nothing, heat_ports = false, g_n = 9.80665)

A vessel with water and steam that may have different temperatures, at one pressure. TRANSFORM: `Volumes.BoilerDrum`, `Pressurizer` and `Pressurizer_withWall`.

- `shape`: a [`VesselShape`](@ref). `ports`: a name and a place for each, see [`InLiquid`](@ref), as in `ports = (surge = InLiquid(), spray = Spray(), steam = InSteam())`.
- `start_liquid`, `start_steam`: a [`FixedStart`](@ref) for each region, or `nothing`, for the boiling point at `p_start`. Without `p_start` the pressure is that of the first one given.
- `evaporation`: how steam leaves water that boils: its delay in s, or [`RisingBubbles`](@ref). `condensation`: how water leaves wet steam: its delay in s, or [`FallingDrops`](@ref).
- `surface`: what passes between both through the surface, [`SurfaceExchange`](@ref) or [`KineticExchange`](@ref).
- `wall = (liquid = 200, steam = 200)`: heat transfer coefficients in W/(m²·K) to a wall of one temperature, at the heat port `wall`. How much of the wall is wet follows from the level. Join it to a `HeatCapacitor`.
- `heat_ports`: the heat ports `heat_liquid` and `heat_steam` at the temperatures of both, for heaters.

Variables: `p`, `level`, `V_liquid`, `V_steam`, and `h`, `T`, `rho`, `m` of both, as in `h_liquid`. The run stops when one of the regions is gone.
"""
@component function TwoRegionVessel(;
        name, medium, shape, level_start, p_start = nothing, start_liquid = nothing, start_steam = nothing, ports, evaporation = 15, condensation = 15, surface = SurfaceExchange(), wall = nothing, heat_ports = false,
        g_n = 9.80665
    )
    fluid_ports = System[FluidPort(; name = Symbol(:port_, place), medium) for place in keys(ports)]
    p_start = p_start !== nothing ? p_start : (start_liquid === nothing ? start_steam : start_liquid).p
    pars = @parameters begin
        level_start = level_start, [description = "Level at the start in m"]
        p_start = p_start, [description = "Pressure at the start in Pa"]
        g_n = g_n, [description = "Gravitational acceleration in m/s²"]
    end
    first = saturation_state(medium, p_start)
    function start_enthalpy(start, boiling, name)
        start === nothing && return boiling
        # At the boiling point itself the temperature does not tell water from steam
        value = start.h !== nothing ? start.h : (name == :h_steam_start ? max : min)(boiling, enthalpy(medium, p_start, start.T))
        return only(@parameters $name = value [description = "Start specific enthalpy in J/kg"])
    end
    vars = @variables begin
        p(t), [description = "Pressure of the steam"]
        level(t), [description = "Level above the bottom"]
        V_liquid(t), [description = "Volume of the water"]
        V_steam(t), [description = "Volume of the steam"]
        h_liquid(t), [description = "Specific enthalpy of the water"]
        h_steam(t), [description = "Specific enthalpy of the steam"]
        T_liquid(t), [description = "Temperature of the water"]
        T_steam(t), [description = "Temperature of the steam"]
        rho_liquid(t), [description = "Density of the water"]
        rho_steam(t), [description = "Density of the steam"]
        m_liquid(t), [description = "Mass of the water"]
        m_steam(t), [description = "Mass of the steam"]
        m_evaporating(t), [description = "Mass flow rate of steam that leaves the boiling water"]
        m_condensing(t), [description = "Mass flow rate of water that leaves the wet steam"]
        m_surface(t), [description = "Mass flow rate of steam that condenses on the surface"]
        Q_liquid(t), [description = "Heat flow rate into the water"]
        Q_steam(t), [description = "Heat flow rate into the steam"]
        mb_liquid(t), [description = "Net mass flow rate into the water"]
        mb_steam(t), [description = "Net mass flow rate into the steam"]
        Eb_liquid(t), [description = "Net energy flow rate into the water, less h times mb"]
        Eb_steam(t), [description = "Net energy flow rate into the steam, less h times mb"]
    end
    V = vessel_volume(shape) - shape.V_inside
    liquid, steam, sat = fluid_state(medium, p, h_liquid), fluid_state(medium, p, h_steam), saturation_state(medium, p)
    quality_of(h) = clamp((h - sat.h_l) / (sat.h_v - sat.h_l), 0, 1)
    region = (;
        medium, p, sat, level, g_n, height = vessel_height(shape), area = level_area(shape, level), V_l = V_liquid, m_l = m_liquid, m_v = m_steam, h_l = h_liquid, h_v = h_steam, T_l = T_liquid, T_v = T_steam,
        rho_l = rho_liquid, rho_v = rho_steam, x_l = quality_of(h_liquid), x_v = quality_of(h_steam),
    )
    flows = [split_flow(place, port.m_flow, instream(port.h_outflow), region) for (place, port) in zip(values(ports), fluid_ports)]
    Q_surface = surface_heat(surface, region)
    # dh = (Eb / V + dp) / rho and rho dV = mb - V (rho_p dp + rho_h dh) for each, and both volumes together stay
    yields(r, V) = V * (r.rho_p + r.rho_h / r.rho) / r.rho
    swells(r, mb, Eb) = (mb - r.rho_h * Eb / r.rho) / r.rho
    eqs = [
        level ~ liquid_level(shape, V_liquid)
        V_steam ~ V - V_liquid
        rho_liquid ~ liquid.rho
        rho_steam ~ steam.rho
        T_liquid ~ liquid.T
        T_steam ~ steam.T
        m_liquid ~ rho_liquid * V_liquid
        m_steam ~ rho_steam * V_steam
        m_evaporating ~ evaporating(evaporation, region)
        m_condensing ~ condensing(condensation, region)
        m_surface ~ surface_condensing(surface, region)
        mb_liquid ~ sum((semi_linear(port.m_flow, f.into, f.drawn) + f.condensed for (f, port) in zip(flows, fluid_ports)); init = Num(0)) - m_evaporating + m_condensing + m_surface
        mb_steam ~ sum((semi_linear(port.m_flow, 1 - f.into, 1 - f.drawn) - f.condensed for (f, port) in zip(flows, fluid_ports)); init = Num(0)) + m_evaporating - m_condensing - m_surface
        Eb_liquid ~ sum((f.H_l for f in flows); init = Num(0)) + m_condensing * sat.h_l + (m_surface - m_evaporating) * sat.h_v + Q_liquid + Q_surface - h_liquid * mb_liquid
        Eb_steam ~ sum((f.H_v for f in flows); init = Num(0)) - m_condensing * sat.h_l - (m_surface - m_evaporating) * sat.h_v + Q_steam - Q_surface - h_steam * mb_steam
        D(p) ~ (swells(liquid, mb_liquid, Eb_liquid) + swells(steam, mb_steam, Eb_steam)) / (yields(liquid, V_liquid) + yields(steam, V_steam))
        D(V_liquid) ~ (swells(liquid, mb_liquid, Eb_liquid) - yields(liquid, V_liquid) * D(p)) * holds(V_liquid, V)
        D(h_liquid) ~ (Eb_liquid / V_liquid + D(p)) / rho_liquid
        D(h_steam) ~ (Eb_steam / V_steam + D(p)) / rho_steam
    ]
    for (place, port) in zip(values(ports), fluid_ports)
        drawn = liquid_drawn(place, level)
        append!(eqs, [port.p ~ p + rho_liquid * g_n * liquid_above(place, level), port.h_outflow ~ drawn * h_liquid + (1 - drawn) * h_steam])
    end
    # Trace substances: what passes from one region to the other takes the concentration of the region it leaves
    nC = length(trace_sizes(medium))
    C_l, C_v = collect(only(@variables (C_liquid(t))[1:max(nC, 1)])), collect(only(@variables (C_steam(t))[1:max(nC, 1)]))
    inside_k(k) = (m_condensing + sum((f.condensed for f in flows); init = Num(0))) * C_v[k] - m_evaporating * C_l[k] + semi_linear(m_surface, C_v[k], C_l[k])
    C_in(port, k) = instream(outflow_traces(port, medium)[k])
    traces = [
        lumped_traces(:C_liquid, medium, start_liquid === nothing ? 0 : start_liquid.C, m_liquid, mb_liquid, k -> sum(semi_linear(port.m_flow, f.into * C_in(port, k), f.drawn * C_l[k]) for (f, port) in zip(flows, fluid_ports); init = Num(0)) + inside_k(k)),
        lumped_traces(:C_steam, medium, start_steam === nothing ? 0 : start_steam.C, m_steam, mb_steam, k -> sum(semi_linear(port.m_flow, (1 - f.into) * C_in(port, k), (1 - f.drawn) * C_v[k]) for (f, port) in zip(flows, fluid_ports); init = Num(0)) - inside_k(k)),
    ]
    for (f, port) in zip(flows, fluid_ports), (k, C_out) in enumerate(outflow_traces(port, medium))
        push!(eqs, C_out ~ f.drawn * C_l[k] + (1 - f.drawn) * C_v[k])
    end
    systems = copy(fluid_ports)
    heat = Dict(region => Num[] for region in (:liquid, :steam)) # what each region gets
    if heat_ports
        @named heat_liquid = HeatPort(; n = 1)
        @named heat_steam = HeatPort(; n = 1)
        append!(systems, [heat_liquid, heat_steam])
        append!(eqs, [heat_liquid.T[1] ~ T_liquid, heat_steam.T[1] ~ T_steam])
        push!(heat[:liquid], heat_liquid.Q_flow[1])
        push!(heat[:steam], heat_steam.Q_flow[1])
    end
    q = Quantities()
    if wall !== nothing
        wall_port = HeatPort(; name = :wall, n = 1)
        push!(systems, wall_port)
        wet = wetted_area(shape, level)
        push!(heat[:liquid], quantity!(q, :alpha_liquid, wall.liquid) * wet * (wall_port.T[1] - T_liquid))
        push!(heat[:steam], quantity!(q, :alpha_steam, wall.steam) * (vessel_wall_area(shape) - wet) * (wall_port.T[1] - T_steam))
        push!(eqs, wall_port.Q_flow[1] ~ heat[:liquid][end] + heat[:steam][end])
    end
    append!(eqs, [Q_liquid ~ sum(heat[:liquid]; init = Num(0)), Q_steam ~ sum(heat[:steam]; init = Num(0))])
    pars = [pars; q.parameters]
    h_l = start_enthalpy(start_liquid, first.h_l, :h_liquid_start)
    h_v = start_enthalpy(start_steam, first.h_v, :h_steam_start)
    append!(pars, [h for h in (h_l, h_v) if !any(isequal(h), (first.h_l, first.h_v))])
    return System(
        [eqs; q.equations; (tr.eqs for tr in traces)...], t, [vars; q.variables; (tr.vars for tr in traces)...], [pars; (tr.pars for tr in traces)...]; name, systems,
        initial_conditions = [p => p_start; V_liquid => level_volume(shape, level_start); h_liquid => h_l; h_steam => h_v; (tr.values for tr in traces)...]
    )
end
