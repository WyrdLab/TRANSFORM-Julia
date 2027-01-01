# Surface tension, viscosity and thermal conductivity of water and steam, the last two as functions of temperature and density. Viscosity: IAPWS R12-08. Conductivity: IAPWS R15-11. Surface tension: IAPWS R1-76.

"Surface tension of boiling water in N/m from the temperature in K."
water_surface_tension(T) = (tau = 1 - T / 647.096; 0.2358 * tau^1.256 * (1 - 0.625 * tau))

const MU_0 = (1.67752, 2.20462, 0.6366564, -0.241605)
const MU_1 = ( # (i, j, H)
    (0, 0, 5.20094e-1), (1, 0, 8.50895e-2), (2, 0, -1.08374), (3, 0, -2.89555e-1),
    (0, 1, 2.22531e-1), (1, 1, 9.99115e-1), (2, 1, 1.88797), (3, 1, 1.26613), (5, 1, 1.20573e-1),
    (0, 2, -2.81378e-1), (1, 2, -9.06851e-1), (2, 2, -7.72479e-1), (3, 2, -4.89837e-1), (4, 2, -2.5704e-1),
    (0, 3, 1.61913e-1), (1, 3, 2.57399e-1), (0, 4, -3.25372e-2), (3, 4, 6.98452e-2),
    (4, 5, 8.72102e-3), (3, 6, -4.35673e-3), (5, 6, -5.93264e-4),
)

"Viscosity of water in Pa·s from temperature in K and density in kg/m³."
function water_viscosity(T, rho)
    Tr = T / 647.096
    d = rho / 322.0
    mu0 = 100 * sqrt(Tr) / evalpoly(1 / Tr, MU_0)
    a = 1 / Tr - 1
    s = zero(a * d)
    for (i, j, H) in MU_1
        s += H * a^i * (d - 1)^j
    end
    return 1.0e-6 * mu0 * exp(d * s)
end

const LAMBDA_0 = (2.443221e-3, 1.323095e-2, 6.770357e-3, -3.454586e-3, 4.096266e-4)
const LAMBDA_1 = (
    (1.60397357, -0.646013523, 0.111443906, 0.102997357, -0.0504123634, 0.00609859258),
    (2.33771842, -2.78843778, 1.53616167, -0.463045512, 0.0832827019, -0.00719201245),
    (2.19650529, -4.54580785, 3.55777244, -1.40944978, 0.275418278, -0.0205938816),
    (-1.21051378, 1.60812989, -0.621178141, 0.0716373224, 0.0, 0.0),
    (-2.720337, 4.57586331, -3.18369245, 1.1168348, -0.19268305, 0.012913842),
)

"Thermal conductivity of water in W/(m·K) from temperature in K and density in kg/m³, without [`critical_conductivity`](@ref)."
function water_conductivity(T, rho)
    Tr = T / 647.096
    d = rho / 322.0
    l0 = sqrt(Tr) / evalpoly(1 / Tr, LAMBDA_0)
    s = evalpoly(1 / Tr - 1, map(row -> evalpoly(d - 1, row), LAMBDA_1))
    return 1.0e-3 * l0 * exp(d * s)
end

# Table 6 of R15-11: one over the compressibility at 1.5 times the critical temperature, for five ranges of the density
const COMPRESSIBILITY_REF = (
    (6.53786807199516, -5.61149954923348, 3.39624167361325, -2.27492629730878, 10.2631854662709, 1.97815050331519),
    (6.52717759281799, -6.30816983387575, 8.08379285492595, -9.82240510197603, 12.1358413791395, -5.54349664571295),
    (5.35500529896124, -3.96415689925446, 8.91990208918795, -12.033872950579, 9.19494865194302, -2.16866274479712),
    (1.55225959906681, 0.464621290821181, 8.93237374861479, -11.0321960061126, 6.1678099993336, -0.965458722086812),
    (1.11999926419994, 0.595748562571649, 9.8895256507892, -10.325505114704, 4.66861294457414, -0.503243546373828),
)

"""
What the conductivity of water has more near the critical point, in W/(m·K), for the state `s` of `region1_pT` or `region2_pT`.
For boiling steam 3 % of the whole at 7 MPa and 22 % at 16 MPa. Where two of the five ranges meet, the release itself makes the
conductivity jump by up to 0.03 %.
"""
function critical_conductivity(T, s)
    Tr, d = T / 647.096, 1 / (322.0 * s.v)
    compressibility = -s.v_p * d^2 * 322.0 * 22.064e6 # of the reduced density with the reduced pressure
    row = 1 + (plain(d) > 0.310559006) + (plain(d) > 0.776397516) + (plain(d) > 1.242236025) + (plain(d) > 1.863354037)
    excess = d * (compressibility - 1.5 / Tr / evalpoly(d, COMPRESSIBILITY_REF[row]))
    plain(excess) > 0 || return zero(excess)
    y = 0.13 / 0.4 * (excess / 0.06)^(0.63 / 1.239)
    plain(y) < 1.2e-7 && return zero(y)
    cv_cp = 1 + T * s.v_T^2 / (s.v_p * s.cp)
    Z = 2 / (pi * y) * ((1 - cv_cp) * atan(y) + cv_cp * y - 1 + exp(-1 / (1 / y + y^2 / (3 * d^2))))
    return 1.0e-3 * 177.8514 * d * (s.cp / 461.51805) * Tr / (water_viscosity(T, 1 / s.v) / 1.0e-6) * Z
end
water_conductivity(T, s::NamedTuple) = water_conductivity(T, 1 / s.v) + critical_conductivity(T, s)
