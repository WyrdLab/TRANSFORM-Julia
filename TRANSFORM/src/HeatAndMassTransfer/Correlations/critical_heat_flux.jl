# Where boiling no longer wets a heated wall, and what follows. `G` is the mass flux in kg/(m² s), heat fluxes are in W/m²
export biasi_dryout_quality, epri_dryout_quality, epri_critical_flux, groeneveld_critical_flux, groeneveld_downflow_flux, groeneveld_factor, groeneveld_film, nusselt_film_condensation

"""
    biasi_dryout_quality(p, G, D, L_boiling, h_fg; wetted = 1, peaking = 1)

Steam quality at which a round tube with the diameter `D` dries out, for the length `L_boiling` over which it boils, by Biasi. `wetted`: wetted over heated perimeter; `peaking`: of the heat flux
across a bundle. 0.75 where nothing boils. TRANSFORM: `CHF.Biasi_quality`.
"""
function biasi_dryout_quality(p, G, D, L_boiling, h_fg; wetted = 1, peaking = 1)
    L_boiling <= 0 && return 0.75 * one(p)
    G, bar = max(abs(G), 1), p / 1.0e5
    size = D < 0.01 ? (100D)^0.2 : one(D)
    f = 0.7249 + 0.099 * bar * exp(-0.032 * bar)
    h = -1.159 + 0.149 * bar * exp(-0.019 * bar) + 8.99 * bar / (10 + bar^2)
    high = 1 / (1.048e-8 * G^1.6 * D^1.4 * size * h_fg / h + L_boiling)
    low = 1.468 * f / G^(1 / 6) / (5.707e-8 * G^(7 / 6) * D^1.4 * size * h_fg + L_boiling)
    return (G < 300 ? high : max(high, low)) * L_boiling / wetted / sqrt(peaking)
end

"""
    epri_dryout_quality(q, G, p_reduced; q_mean = nothing, spacer = 1, cold_wall = false)
    epri_critical_flux(q, G, p_reduced, x, x_in; ...)

The correlation of EPRI for bundles of fuel rods: the quality at which a wall with the heat flux `q` dries out, or the heat flux at which it does so at the quality `x`, for the quality `x_in` at the
inlet. `p_reduced` is the pressure over the critical one. `q_mean`, the mean heat flux from the inlet to here, corrects for an uneven one; `spacer` is the loss coefficient of a grid, and
`cold_wall` is for channels beside an unheated wall. TRANSFORM: `CHF.EPRI_quality` and `EPRI_flux`.
"""
function epri_dryout_quality(q, G, p_reduced; options...)
    A, C = epri(q, G, p_reduced; options...)
    return A - 3.169983306e-7 * q * C
end
function epri_critical_flux(q, G, p_reduced, x, x_in; options...)
    A, C = epri(q, G, p_reduced; options...)
    return (A - x_in) / (3.169983306e-7 * C + (x - x_in) / max(1.0e-4, q))
end
@doc (@doc epri_dryout_quality) epri_critical_flux
function epri(q, G, p_reduced; q_mean = nothing, spacer = 1, cold_wall = false)
    G = max(abs(G), 1) * 7.3733812e-4 # million pounds per hour and square foot
    A = 0.5328 * p_reduced^0.1212 * G^(-0.304 - 0.3285 * p_reduced)
    C = 1.6151 * p_reduced^1.4066 * G^(0.4843 - 2.0749 * p_reduced)
    uneven = q_mean === nothing ? 1 : 1 + (1 - q_mean / max(1.0e-4, q)) / (1 + G)
    return A * (cold_wall ? G^0.1 : 1), C * (1.3 - 0.3 * spacer) * (cold_wall ? 1.183 * G^0.1 : 1) * uneven
end

"""
    groeneveld_critical_flux(p, G, x)

The critical heat flux of water that flows up in a round tube of 8 mm, from the look-up table of Groeneveld and others (2006), for 0.1 to 21 MPa, 0 to 8000 kg/(m² s) and a steam quality `x` of -0.5 to
1; outside it takes the edge. Other channels: times [`groeneveld_factor`](@ref). TRANSFORM: `Groeneveld2006LUT`, also with smooth curves (Akima) between the points.
"""
@noinline function groeneveld_critical_flux(p, G, x)
    (; q) = GROENEVELD
    # Akima's curves are not linear: another order of the three would change the result by up to 0.2 %
    at_p(i, k) = akima(GROENEVELD.p, view(q, i, :, k), p)
    at_x(i) = akima(GROENEVELD.x, [at_p(i, k) for k in near(GROENEVELD.x, x)], x, near(GROENEVELD.x, x))
    return 1.0e3 * max(0, akima(GROENEVELD.G, [at_x(i) for i in near(GROENEVELD.G, abs(G))], abs(G), near(GROENEVELD.G, abs(G))))
end
@register_symbolic groeneveld_critical_flux(p, G, x)
const GROENEVELD = (
    p = 1.0e6 .* [0.1, 0.3, 0.5, 1, 2, 3, 5, 7, 10, 12, 14, 16, 18, 20, 21],
    G = [0.0, 50, 100, 300, 500, 750, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 5500, 6000, 6500, 7000, 7500, 8000],
    x = [-0.5, -0.4, -0.3, -0.2, -0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9, 1],
    q = let file = joinpath(@__DIR__, "groeneveld_2006.txt")
        include_dependency(file)
        rows = [parse.(Float64, split(line)) for line in eachline(file) if !startswith(line, '#')]
        reshape(permutedims(stack(rows)), 21, 15, 23)
    end,
)

# Akima's curve through the points `x`, `y` at the place `at`. It needs the six points around that place, and `y` holds those of `places` only
near(x, at) = (i = clamp(searchsortedlast(x, at), 1, length(x) - 1); max(1, i - 2):min(length(x), i + 3))
function akima(x, y, at, places = near(x, at))
    at = clamp(at, x[1], x[end])
    i = clamp(searchsortedlast(x, at), 1, length(x) - 1)
    value(k) = length(y) == length(x) ? y[k] : y[k - first(places) + 1]
    # Beyond the ends the secants go on in a straight line
    function secant(k)
        k < 1 && return 2 * secant(k + 1) - secant(k + 2)
        k >= length(x) && return 2 * secant(k - 1) - secant(k - 2)
        return (value(k + 1) - value(k)) / (x[k + 1] - x[k])
    end
    function tangent(k)
        a, b, c, d = secant(k - 2), secant(k - 1), secant(k), secant(k + 1)
        left, right = abs(d - c), abs(b - a)
        return left + right == 0 ? (b + c) / 2 : (left * b + right * c) / (left + right)
    end
    return cubic_hermite(at, x[i], x[i + 1], value(i), value(i + 1), tangent(i), tangent(i + 1))[1]
end

"""
    groeneveld_factor(x; diameter, bundle, spacer, heated_length, axial, radial, horizontal)

The factors K1 to K7 of Groeneveld for channels other than the tube of [`groeneveld_critical_flux`](@ref), multiplied. `x` is the steam quality. Give those that apply:

- `diameter`: the hydraulic diameter in m (K1)
- `bundle = (; D, pitch)` of the rods (K2)
- `spacer = (; loss, distance, D, G)`: the loss coefficient of a grid, how far behind it, and the hydraulic diameter (K3). K4 then does not count
- `heated_length = (; L, D, rho_l, rho_v)` (K4)
- `axial`: the heat flux here over its mean along the part that boils (K5)
- `radial`: the mean heat flux around a rod or channel over the largest (K6)
- `horizontal = (; D, f, G, rho_l, rho_v)`, with the friction factor `f` (K7). The void fraction in it is that of steam as fast as the water, as in TRANSFORM; Groeneveld takes that of Premoli, which
  is smaller and makes K7 smaller too (0.42 in place of 0.57 for 500 kg/(m² s) in a 12 mm tube at 7 MPa)
"""
function groeneveld_factor(x; diameter = nothing, bundle = nothing, spacer = nothing, heated_length = nothing, axial = 1, radial = 1, horizontal = nothing)
    x = clamp(x, 0, 1)
    void(l, v) = x * l / (x * l + (1 - x) * v)
    K = one(x)
    diameter === nothing || (K *= diameter < 0.002 ? 1 : diameter > 0.025 ? 0.57 : sqrt(0.008 / diameter))
    bundle === nothing || (K *= min(1, (0.5 + 2 * (bundle.pitch - bundle.D) / bundle.D) * exp(-cbrt(x) / 2)))
    spacer === nothing || (K *= 1 + 1.5 * sqrt(spacer.loss) * (abs(spacer.G) / 1000)^0.2 * exp(-0.1 * spacer.distance / spacer.D))
    if heated_length !== nothing && spacer === nothing
        (; L, D, rho_l, rho_v) = heated_length
        L / D >= 5 && (K *= exp(D / L * exp(2 * void(rho_l, rho_v))))
    end
    x > 0 && (K *= max(0, axial) * max(0, radial))
    if horizontal !== nothing && x > 0
        (; D, f, G, rho_l, rho_v) = horizontal
        speed = (x * rho_l + (1 - x) * rho_v) / rho_v * G
        K *= 1 - exp(-sqrt(speed^2 * f / (9.80665 * D * rho_l * (rho_l - rho_v) * sqrt(void(rho_l, rho_v))) / 3))
    end
    return K
end

"""
    groeneveld_downflow_flux(p, G, x, rho_l, rho_v)

[`groeneveld_critical_flux`](@ref) for water that flows slowly downward, `G` from -400 to 0: between the table there and the boiling of a pool, with the factor K8. Elsewhere the table.
"""
function groeneveld_downflow_flux(p, G, x, rho_l, rho_v)
    -400 < G < 0 && x >= 0 || return groeneveld_critical_flux(p, G, x)
    void = min(x, 1) * rho_l / (min(x, 1) * rho_l + (1 - min(x, 1)) * rho_v)
    K = (1 - void) * (void < 0.8 ? 1 : (0.8 + 0.2 * rho_l / rho_v) / (void + (1 - void) * rho_l / rho_v))
    return (-G * groeneveld_critical_flux(p, G, x) + (400 + G) * K * groeneveld_critical_flux(p, 0, 0)) / 400
end

"""
    groeneveld_film(sat, D, G, x, Pr_wall)

Coefficient in W/(m² K) after dryout, for the temperature of the wall above saturation, by Groeneveld. `Pr_wall` is the Prandtl number of steam at the wall temperature. For a density of the
liquid up to 6 times that of the steam and at least 2000 kg/(m² s). TRANSFORM: `PostCHF.alpha_Groeneveld`. See also [`groeneveld_delorme_film`](@ref).
"""
function groeneveld_film(sat, D, G, x, Pr_wall)
    s = sat.rho_l / sat.rho_v
    Y = max(0.25, 1 - 0.1 * ((s - 1) * (1 - x))^0.4)
    return sat.lambda_v / D * 0.00327 * (D * abs(G) / sat.mu_v * (x + (1 - x) / s))^0.9 * Pr_wall^1.32 * Y^-1.5
end

"""
    nusselt_film_condensation(sat, L, dT; g_n = 9.80665)

Mean coefficient in W/(m² K) of steam at rest that condenses on an upright wall of the height `L`, by Nusselt, with the heat that cools the film (Rohsenow). `dT`: saturation less wall temperature.
TRANSFORM: `alpha_NusseltTheory_Condensation`.
"""
function nusselt_film_condensation(sat, L, dT; g_n = 9.80665)
    h = sat.h_v - sat.h_l + 0.68 * sat.cp_l * dT
    return 0.943 * (sat.rho_l * g_n * (sat.rho_l - sat.rho_v) * h * sat.lambda_l^3 / (sat.mu_l * L * max(dT, 0.001)))^0.25
end
