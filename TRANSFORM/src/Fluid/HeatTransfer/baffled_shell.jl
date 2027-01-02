export BaffledShell, baffled_shell_loss, baffled_shell_nusselt

"""
    BaffledShell(; diameter, baffle_diameter, cut, n_baffles, spacing, spacing_a, spacing_b = spacing_a, tube_diameter, hole_diameter, across, along, staggered = true,
        n_tubes, n_window, bundle_diameter, outer_bundle_diameter = bundle_diameter, gap, n_gaps, n_rows, n_rows_end, n_rows_window, n_strips = 0, nozzle_a, nozzle_b = nozzle_a)

The shell side of a heat exchanger with baffles that leave out a segment, so that the fluid crosses the tubes from side to side (Gaddis and Gnielinski, VDI Heat Atlas 2010, after Bell and Delaware). Give the same one twice:

    shell = (; medium, geometry = Shell(...), friction = baffles, heat_transfer = baffles, start)

- `diameter` inside the shell; `baffle_diameter`; `cut`: height of the segment left out; `n_baffles`; `spacing` between two of them, `spacing_a` and `spacing_b` from the ends of the shell to the nearest.
- `tube_diameter` outside; `hole_diameter` in the baffles; `across` and `along`: pitch of the tubes along the edge of a baffle and across it; `staggered` or in line.
- `n_tubes` in all; `n_window`: those in the two windows together; `bundle_diameter`: circle around the tubes between two baffle edges; `outer_bundle_diameter`: around all tubes.
- `gap` between the outermost tube and the shell, and `n_gaps` between neighbouring tubes, both on the middle line; `n_rows` crossed between two baffle edges, `n_rows_end` in front of the first and
  behind the last baffle, `n_rows_window` in one window; `n_strips`: pairs of sealing strips. The numbers may be averages.
- `nozzle_a`, `nozzle_b`: diameters of the nozzles, 0 for no loss there.

All lengths in m. The loss of the whole shell is spread evenly over its length. Made for `spacing` of 0.2 to 1 and a `cut` of 0.15 to 0.4 diameters, and a pitch of 1.2 to 2 tube diameters.
TRANSFORM: `BaffledShell_BellDelaware` of pressure loss and of heat transfer, with the record `BaffledShell`.
"""
Base.@kwdef struct BaffledShell <: AbstractFriction
    diameter::Float64
    baffle_diameter::Float64
    cut::Float64
    n_baffles::Float64
    spacing::Float64
    spacing_a::Float64
    spacing_b::Float64 = spacing_a
    tube_diameter::Float64
    hole_diameter::Float64
    across::Float64
    along::Float64
    staggered::Bool = true
    n_tubes::Float64
    n_window::Float64
    bundle_diameter::Float64
    outer_bundle_diameter::Float64 = bundle_diameter
    gap::Float64
    n_gaps::Float64
    n_rows::Float64
    n_rows_end::Float64
    n_rows_window::Float64
    n_strips::Float64 = 0
    nozzle_a::Float64
    nozzle_b::Float64 = nozzle_a
end
# No parameters: the sizes depend on each other
Utilities.closure_system(::BaffledShell; name) = System(Equation[], t, [], []; name)

# What follows from the sizes
function baffle_areas(s::BaffledShell)
    d, a, b = s.tube_diameter, s.across / s.tube_diameter, s.along / s.tube_diameter
    diagonal = sqrt((a / 2)^2 + b^2)
    narrow = s.staggered && b < sqrt(2a + 1) / 2 # the narrowest gap is the one to the next row
    gap = (narrow ? diagonal : a) * d - d
    segment = 2 * acos(1 - 2 * s.cut / s.baffle_diameter) # angle of the cut
    cross = s.spacing * (2 * s.gap + s.n_gaps * gap)
    window = s.diameter^2 * segment / 8 - (s.baffle_diameter - 2 * s.cut) * s.baffle_diameter / 4 * sin(segment / 2) - π / 4 * d^2 * s.n_window / 2
    leak_shell = π / 4 * (s.diameter^2 - s.baffle_diameter^2) * (1 - segment / 2π)
    leak_tubes = (s.n_tubes - s.n_window / 2) * π / 4 * (s.hole_diameter^2 - d^2)
    strips = s.n_strips / s.n_rows
    around = s.spacing * max(0, s.diameter - s.bundle_diameter - gap) / cross
    bypass = strips <= 0 ? around : strips < 0.5 ? around * (1 - cbrt(2strips)) : 0.0
    (gap > 0 && window > 0) || throw(ArgumentError("the tubes of the baffled shell touch, or fill the windows"))
    return (; a, b, diagonal, narrow, gap, segment, cross, window, leak_shell, leak_tubes, leak = leak_shell + leak_tubes, bypass)
end

"""
    baffled_shell_loss(s::BaffledShell, m_flow, rho, mu, mu_wall)

Pressure loss in Pa from nozzle to nozzle; `mu_wall` is the viscosity at the temperature of the tubes. Negative for a flow from `b` to `a`.
"""
function baffled_shell_loss(s::BaffledShell, m_flow, rho, mu, mu_wall)
    (; a, b, diagonal, narrow, gap, segment, cross, window, leak_shell, leak, bypass) = baffle_areas(s)
    d, m = s.tube_diameter, abs(m_flow)
    # Viscosity at the wall, in laminar and in turbulent flow
    wall(Re) = (mu_wall / mu)^(0.57 / ((4a * b / π - 1) * (Re^4 + 0.5^4)^0.25)^0.25), (mu_wall / mu)^0.14
    f_laminar = 280π * ((sqrt(b) - 0.6)^2 + 0.75) / ((4a * b - π) * (narrow ? diagonal : a)^1.6)
    function row(Re) # drag of one row times Re²
        R = max(Re, 1.0e-9) # so that the loss is linear near zero flow
        laminar, turbulent = wall(R)
        drag = if s.staggered
            f = 2.5 + 1.2 / (a - 0.85)^1.08 + 0.4 * (b / a - 1)^3 - 0.01 * (a / b - 1)^3
            f / R^0.25 * (1 - exp(-(R + 200) / 1000))
        else
            f = (0.22 + 1.2 * (1 - 0.94 / b)^0.6 / (a - 0.85)^1.3) * exp10(0.47 * (b / a - 1.5)) + 0.03 * (a - 1) * (b - 1)
            f / R^(0.1b / a) * (1 - exp(-(R + 1000) / 2000))
        end
        return Re * R * (f_laminar / R * laminar + drag * turbulent) * exp(-splice_tanh(3.7, 4.5, Re - 100, 20) * bypass)
    end
    part = leak_shell / leak
    f_leak = leak < 1.0e-9 * cross ? 1.0 : exp(-1.33 * (1 + part) * (leak / cross)^(0.8 - 0.15 * (1 + part)))
    Re = m * d / (mu * cross)
    total = (s.n_baffles - 1) * s.n_rows * f_leak * row(Re) + s.n_rows_end * (row(Re * s.spacing / s.spacing_a) + row(Re * s.spacing / s.spacing_b))
    # Windows
    Re = m * d / (mu * sqrt(cross * window))
    R = max(Re, 1.0e-9)
    wetted = 4 * window / (s.diameter * segment / 2 + π * d * s.n_window / 2)
    rows = min(0.8 * s.cut / s.along, 2 * s.n_rows_window)
    f = hypot(56d / (gap * R) * rows + 52d / (wetted * R) * s.spacing / wetted + 2, 0.6rows + 2)
    laminar, turbulent = wall(R)
    total += s.n_baffles * Re * R * f * splice_tanh(turbulent, laminar, Re - 100, 20) * f_leak
    # Nozzles: the one where the fluid enters loses more
    for (nozzle, K) in ((s.nozzle_a, m_flow >= 0 ? 3.308 : 2.482), (s.nozzle_b, m_flow >= 0 ? 2.482 : 3.308))
        nozzle > 0 || continue
        Re = 4 / π * m / (nozzle * mu)
        open = nozzle^2 / (s.diameter^2 - s.n_tubes * d^2)
        total += Re^2 * K * open^1.14 * nozzle / s.diameter * (s.outer_bundle_diameter / nozzle)^2.4 * (d / nozzle)^2
    end
    return (m_flow >= 0 ? 1 : -1) * mu^2 / (2 * rho * d^2) * total
end

# The viscosity at the wall is that of the side the fluid comes from, as is the density
function segment_m_flow(s::BaffledShell, parameters, dp, a, b, g)
    return baffled_shell_m_flow(s, a.medium, [dp / g.share, a.p, a.rho, a.mu, a.T_wall, b.p, b.rho, b.mu, b.T_wall])
end
@noinline function baffled_shell_m_flow(s::BaffledShell, medium, numbers)
    dp = numbers[1]
    p, rho, mu, T_wall = dp >= 0 ? numbers[2:5] : numbers[6:9]
    mu_wall = fluid_state(medium, p, enthalpy(medium, p, T_wall)).mu
    way = dp >= 0 ? 1 : -1
    return way * solve_rising(m -> way * baffled_shell_loss(s, way * m, rho, mu, mu_wall) - abs(dp), 0.0, 1.0)
end
@register_symbolic baffled_shell_m_flow(s::BaffledShell, medium::AbstractMedium, numbers::AbstractVector)

"""
    baffled_shell_nusselt(s::BaffledShell, Re, Pr, Pr_wall)

Mean Nusselt number of all tubes. The length in it and in `Re = m_flow * length / (diameter * spacing * mu)` is half the circumference of a tube.
"""
function baffled_shell_nusselt(s::BaffledShell, Re, Pr, Pr_wall)
    (; a, b, cross, leak_tubes, leak, bypass) = baffle_areas(s)
    void = 1 - π / (4a * min(b, 1)) |> v -> b >= 1 ? 1 - π / 4a : v
    R = ((Re / void)^4 + 1)^0.25
    laminar = 0.664 * sqrt(R) * cbrt(Pr)
    turbulent = 0.037 * R^0.8 * Pr / (1 + 2.443 * R^(-0.1) * (Pr^(2 / 3) - 1))
    arrangement = s.staggered ? 1 + 2 / 3b : 1 + 0.7 * (b / a - 0.3) / (void^1.5 * (b / a + 0.7)^2)
    in_window = s.n_window / s.n_tubes
    windows = 1 - in_window + 0.524 * in_window^0.32
    part = 0.4 * leak_tubes / leak
    f_leak = leak < 1.0e-9 * cross ? 1.0 : part + (1 - part) * exp(-1.5 * leak / cross)
    f_bypass = exp(-splice_tanh(1.35, 1.5, R - 100, 20) * bypass)
    return windows * f_leak * f_bypass * (Pr / Pr_wall)^(Pr > Pr_wall ? 0.25 : 0.11) * arrangement * (0.3 + hypot(laminar, turbulent))
end
heat_transfer_coefficient(s::BaffledShell, parameters, f) = baffled_shell_coefficient(s, f.medium, [f.m_flow, f.p, f.mu, f.Pr, f.lambda, f.T_wall])
@noinline function baffled_shell_coefficient(s::BaffledShell, medium, numbers)
    m_flow, p, mu, Pr, lambda, T_wall = numbers
    half = π / 2 * s.tube_diameter
    return baffled_shell_nusselt(s, m_flow * half / (s.diameter * s.spacing * mu), Pr, at_wall((; medium, p, T_wall)).Pr) * lambda / half
end
@register_symbolic baffled_shell_coefficient(s::BaffledShell, medium::AbstractMedium, numbers::AbstractVector)
