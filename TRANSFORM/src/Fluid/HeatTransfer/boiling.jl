export BoilingTube

"""
    BoilingTube(; Nu_laminar = 4.36, q_dryout = 5.0e5, dx_dryout = 0.1)

Heat transfer for a fluid that may boil or condense along a tube: liquid, boiling (Chen), dried out (Groeneveld and Delorme),
steam, and steam that condenses on a wall colder than saturation (Shah), with smooth changes between them. TRANSFORM:
`Alphas_TwoPhase_5Region`.

- Boiling ends where the film on the wall dries out, by default at the quality of Kon'kov for the heat flux `q_dryout` in
  W/m², at most 0.9. The change is `dx_dryout` wide to both sides, from 0.001 to 0.5. The heat flux of the wall itself has no effect on it, and the
  critical heat flux at low quality is not covered.
- Liquid takes part in boiling from a quality of -0.04 on.
- A pipe in which steam becomes dry has drops left up to a quality of 1.2; one that holds only steam has none.
- The correlations are for water. Where there is no boiling line (above 16.5 MPa for `Water()`), the fluid counts as one phase. At that
  pressure the coefficient jumps if the liquid is close to boiling and the wall hotter.
"""
Base.@kwdef struct BoilingTube <: AbstractHeatTransfer
    Nu_laminar::Float64 = 4.36
    q_dryout::Float64 = 5.0e5
    dx_dryout::Float64 = 0.1
    function BoilingTube(Nu_laminar, q_dryout, dx_dryout)
        0.001 <= dx_dryout <= 0.5 || throw(ArgumentError("dx_dryout must be from 0.001 to 0.5"))
        return new(Nu_laminar, q_dryout, dx_dryout)
    end
end
function heat_transfer_coefficient(::BoilingTube, parameters, f)
    (; Nu_laminar, q_dryout, dx_dryout) = parameters
    return boiling_tube_coefficient(f.medium, [f.p, f.h, f.G, f.diameter, f.T_wall, f.first..., f.last..., Nu_laminar, q_dryout, dx_dryout])
end

# The numbers come as one vector, because `@register_symbolic` makes a method for every mix of symbols and numbers
@noinline function boiling_tube_coefficient(medium, numbers)
    p, h, G, D, T_wall, p_first, h_first, p_last, h_last, Nu_laminar, q_dryout, dx = numbers
    sat = saturation_state(medium, p)
    0.001 <= plain(dx) <= 0.5 || return oftype(h, NaN) # so that the run stops
    one_phase(mu, cp, lambda) = lambda / D * nusselt_two_region(G * D / mu, mu * cp / lambda, Nu_laminar)
    laminar(lambda) = lambda / D * Nu_laminar
    bulk = fluid_state(medium, p, h)
    isnan(sat.T) && return one_phase(bulk.mu, bulk.cp, bulk.lambda)

    x = quality(sat, h)
    xs = clamp(x, 0, 1)
    X = plain(x) # at exactly 0 and 1 the fluid counts as a mixture, as in `fluid_state`
    # The liquid: the whole flow as saturated liquid where the fluid is a mixture. The steam: saturated, as fast as the mixture
    liquid = X >= 0 ? one_phase(sat.mu_l, sat.cp_l, sat.lambda_l) : one_phase(bulk.mu, bulk.cp, bulk.lambda)
    mu_steam = sat.mu_v / (xs + (1 - xs) * sat.rho_v / sat.rho_l)
    lambda_steam = X <= 1 ? sat.lambda_v : bulk.lambda
    steam = X <= 1 ? sat.lambda_v / D * nusselt_two_region(G * D / mu_steam, sat.mu_v * sat.cp_v / sat.lambda_v, Nu_laminar) : one_phase(bulk.mu, bulk.cp, bulk.lambda)

    # A wall that is not colder than saturation
    begins(boiling) = splice_tanh(boiling, liquid, x + 0.02, 0.02)
    chen = x > -0.04 ? chen_boiling(sat, D, G, xs, T_wall - sat.T, saturation_pressure(medium, T_wall) - p) : zero(liquid)
    liquid_laminar = laminar(X >= 0 ? sat.lambda_l : bulk.lambda)
    wet = begins(max(chen, liquid_laminar))
    dry_from = clamp(min(0.9, konkov_dryout_quality(p, G, D, q_dryout)), dx, 1 - dx)
    warm = if xs - dry_from <= -dx
        wet
    else
        entered_wet = splice_tanh(1, 0, 0.95 - min(end_quality(medium, p_first, h_first, sat), end_quality(medium, p_last, h_last, sat)), 0.05)
        drops = entered_wet * splice_tanh(1, 0, T_wall - bulk.T + 1, 1)
        center, width = 0.95 + 0.15drops, 0.05 + 0.05drops
        film = x - center < width ? max(groeneveld_delorme_film(medium, sat, p, D, G, xs, T_wall), laminar(lambda_steam)) : steam
        splice_tanh(splice_tanh(steam, film, x - center, width), wet, xs - dry_from, dx)
    end
    T_wall >= sat.T && return warm

    p_reduced = p / sat.p_critical
    film = begins(max(shah_condensation(sat, D, G, xs, p_reduced), liquid_laminar, 4.36 * sat.lambda_l / D))
    return condensing_wall(warm, film, steam, bulk.T, sat.T, T_wall, p_reduced)
end
quality(sat, h) = (h - sat.h_l) / (sat.h_v - sat.h_l)
# At its own pressure, or at the highest one where the boiling line is known; where that is not known either, at that of `sat`
function end_quality(medium, p, h, sat)
    x = quality(saturation_state(medium, min(p, highest_boiling_pressure(medium))), h)
    return isnan(x) ? quality(sat, h) : x
end
@register_symbolic boiling_tube_coefficient(m::AbstractMedium, numbers::AbstractVector)
