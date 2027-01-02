# Heat transfer where a fluid boils or condenses in a tube. Plain functions of numbers; `sat` is the `SaturationState` of the
# fluid, `G` the mass flux in kg/(m² s), whose sign has no effect, `D` the diameter and `x` the steam quality.
export chen_boiling, konkov_dryout_quality, groeneveld_delorme_film, shah_condensation, condensing_wall

"The change of TRANSFORM's `Math.spliceSigmoid`, from `neg` at `x < 0` to `pos` at `x > 0`, without its cut at 1e-9 of the way."
splice_sigmoid(pos, neg, x) = neg + (pos - neg) / (1 + exp(-100x))
# Dittus-Boelter, and a straight line below Re = 0.001: at 0 the slope of `Re^0.8` is infinite, which the solver cannot use
turbulent(Re, Pr) = nusselt_dittus_boelter(max(1.0e-3, Re), Pr) * min(1, Re / 1.0e-3)

"""
    chen_boiling(sat, D, G, x, dT, dp)

Coefficient of saturated boiling in W/(m² K) by Chen (1966): convection of the liquid, raised by the steam, and nucleate boiling,
held down by the flow. `dT` is the wall temperature above saturation, `dp` the saturation pressure at the wall less that of
the fluid. Below a Reynolds number of 0.001 the convection falls in a straight line to 0. For qualities of about 1 to 70 % below the critical heat flux. TRANSFORM: `alpha_Chen_TubeFlow`.
"""
chen_boiling(sat, D, G, x, dT, dp) = chen_parts(sat, D, G, x, dT, dp).alpha
function chen_parts(sat, D, G, x, dT, dp)
    Re = abs(G) * (1 - x) * D / sat.mu_l
    Pr = sat.cp_l * sat.mu_l / sat.lambda_l
    x_limit = splice_sigmoid(0.98, x, x - 0.96)
    martinelli = (x_limit / (1 - x_limit))^0.9 * (sat.rho_l / sat.rho_v)^0.5 * (sat.mu_v / sat.mu_l)^0.1 # its inverse
    F = splice_sigmoid(2.35 * (martinelli + 0.213)^0.736, 1, martinelli - 0.1)
    S = 1 / (1 + 2.53e-6 * (Re * F^1.25)^1.17)
    convection = sat.lambda_l / D * turbulent(Re, Pr) * F
    pool = 0.00122 * sat.lambda_l^0.79 * sat.cp_l^0.45 * sat.rho_l^0.49 /
        (sat.sigma^0.5 * sat.mu_l^0.29 * (sat.h_v - sat.h_l)^0.24 * sat.rho_v^0.24)
    # (`plain`: at exactly 0 the derivative of the power is infinite)
    nucleate = Media.plain(dT) > 0 && Media.plain(dp) > 0 ? pool * dT^0.24 * dp^0.75 * S : zero(S)
    return (; alpha = convection + nucleate, F, S)
end

"""
    konkov_dryout_quality(p, G, D, q)

Steam quality at which the film of water on a heated tube dries out, by Kon'kov, for the heat flux `q` in W/m². For water in
tubes of 4 to 32 mm, 0.5 to 20 MPa, 200 to 5000 kg/(m² s) and less than 1.2 MW/m². It can exceed 1 at low flow.
"""
function konkov_dryout_quality(p, G, D, q)
    f = min(10.795 * exp(1.715e-7 * p), 19.398 * exp(-2.55e-8 * p), 32.302 * exp(-7.95e-8 * p))
    return f / (max(abs(G), 1)^(1 / 3) * (1000D)^0.07 * (max(abs(q), 1) / 1000)^0.125)
end

"""
    groeneveld_delorme_film(medium, sat, p, D, G, x, T_wall; T_max = 1073)

Coefficient after dryout, when only steam touches the wall and drops flow in the core, for the wall temperature above
saturation, by Groeneveld and Delorme (1976). The steam is then hotter than in equilibrium, more so the higher the heat flux,
which therefore stands on both sides and is searched for. For water in upright tubes above about 0.5 MPa.
"""
function groeneveld_delorme_film(medium, sat, p, D, G, x, T_wall; T_max = 1073)
    h_fg = sat.h_v - sat.h_l
    s = sat.rho_v / sat.rho_l
    xe = clamp(x, 0.05, 1)
    B = xe + s * (1 - xe)
    dT = max(2, min(T_wall, T_max) - sat.T)
    G = max(1.0e-3, abs(G))
    wall = fluid_state(medium, p, enthalpy(medium, p, sat.T + dT))
    h_film = enthalpy(medium, p, sat.T + dT / 2)
    film = fluid_state(medium, p, h_film)
    # Temperature and density of the hot steam follow from its enthalpy by curves through three points: saturation, the wall
    # temperature and the mean of both
    dh_wall = enthalpy(medium, p, sat.T + dT) - sat.h_v
    cp, cp_wall, cp_film = sat.cp_v, dh_wall / dT, (h_film - sat.h_v) / (dT / 2)
    z_film = cp_film / cp_wall / 2
    b = max(0, (cp - cp_wall) * (1 - z_film) / max(1.0e-3 * cp_wall, cp_film - cp_wall) - 1) / z_film
    v_1 = (sat.rho_v / film.rho - 1) / z_film
    v_2 = sat.rho_v * (1 / wall.rho - 1 / film.rho) / (1 - z_film) - v_1
    alpha_v = 0.008348 * film.lambda / D * (G * D / film.mu)^0.8774 * (film.mu * film.cp / film.lambda)^0.6112
    c = 0.13864 * (sat.mu_v * cp / sat.lambda_v)^0.2031 * (G * D / sat.mu_v * B)^0.20006 *
        (1.3072 - 1.0833xe + 0.8455xe^2) * (D * cp / (sat.lambda_v * h_fg))^(-0.09232)
    dh_max = h_fg * exp(-(3 * max(0.1, xe / B))^(-4))
    x_low = max(0.05, x)

    numbers = (; c, dh_max, h_fg, x_low, s, alpha_v, dT, dh_wall, cp, cp_wall, b, z_film, v_1, v_2)
    plain = map(Media.plain, numbers)
    # The logarithm y of the heat flux in W/m²: the error rises with it, so that there is one solution, between these two ends
    high = log(plain.alpha_v * plain.dT)
    low = high - 20
    for _ in 1:50
        y = (low + high) / 2
        film_error(y, plain) > 0 ? (high = y) : (low = y)
    end
    y = (low + high) / 2
    # One Newton step, in which also the derivatives of the numbers take part
    slope = ForwardDiff.derivative(y -> film_error(y, plain), y)
    y -= film_error(y, numbers) / slope
    return exp(y) / dT
end

function film_error(y, n)
    dh = n.dh_max * exp(-tan(min(1.57, n.c * exp(-0.09232y)))) # enthalpy of the steam above saturation
    x = min(1, n.x_low * n.h_fg / (n.h_fg + dh))
    z = min(1, dh / n.dh_wall)
    dT_v = dh / (n.cp_wall + (n.cp - n.cp_wall) * (1 - z) / (1 + n.b * z))
    s = n.s / max(1, 1 + z * (n.v_1 + n.v_2 * (z - n.z_film)))
    return y - log(n.alpha_v * (x + s * (1 - x))^0.8774 * max(1.0e-6 * n.dT, n.dT - dT_v))
end

"""
    shah_condensation(sat, D, G, x, p_reduced)

Coefficient of steam that condenses in a tube while it flows, for the temperature of saturation less that of the wall, by Shah
(1979). `p_reduced` is the pressure over the critical pressure, 0.002 to 0.44 in Shah's data. TRANSFORM: `alpha_Shah_Condensation`.
"""
function shah_condensation(sat, D, G, x, p_reduced)
    x = clamp(x, 1.0e-4, 0.99)
    liquid = sat.lambda_l / D * turbulent(abs(G) * D / sat.mu_l, sat.cp_l * sat.mu_l / sat.lambda_l)
    return liquid * ((1 - x)^0.8 + 3.8 * x^0.76 * (1 - x)^0.04 / clamp(p_reduced, 1.0e-4, 1)^0.38)
end

"""
    condensing_wall(alpha, alpha_condensation, alpha_vapor, T, T_sat, T_wall, p_reduced)

Coefficient for the fluid temperature `T` less `T_wall`: it changes from `alpha` to condensation while the wall falls from 0 to
2 K below saturation. The film on the wall takes up the heat of condensation, and that of steam hotter than saturation.
"""
function condensing_wall(alpha, alpha_condensation, alpha_vapor, T, T_sat, T_wall, p_reduced)
    cold = splice_tanh(1, 0, T_sat - T_wall - 1, 1) * splice_tanh(1, 0, 0.98 - p_reduced, 0.02)
    T = max(T, T_sat)
    film = alpha_condensation * max(0, T_sat - T_wall) + alpha_vapor * (T - T_sat)
    return cold * film / max(1.0e-3, T - T_wall) + (1 - cold) * alpha
end
