# IAPWS-IF97, region 1 (liquid water below 623.15 K and 100 MPa). Coefficients: "Revised Release on the IAPWS Industrial
# Formulation 1997", tables 2 and 6, taken over from SteamTables.jl (MIT license, Copyright (c) 2018 Braam van Dyk).
# The tests compare the results with the check values printed in the release. Each row is (n, I, J).

const R_WATER = 461.526 # J/(kg K)

# The number without its derivatives: which formula holds at a state must not depend on what is differentiated. (At equal
# values ForwardDiff compares the derivatives too.)
plain(x) = float(x)
plain(x::ForwardDiff.Dual) = plain(ForwardDiff.value(x))

const REGION1_GIBBS = (
    (0.14632971213167, 0, -2),
    (-0.84548187169114, 0, -1),
    (-3.756360367204, 0, 0),
    (3.3855169168385, 0, 1),
    (-0.95791963387872, 0, 2),
    (0.15772038513228, 0, 3),
    (-0.016616417199501, 0, 4),
    (0.00081214629983568, 0, 5),
    (0.00028319080123804, 1, -9),
    (-0.00060706301565874, 1, -7),
    (-0.018990068218419, 1, -1),
    (-0.032529748770505, 1, 0),
    (-0.021841717175414, 1, 1),
    (-5.283835796993e-5, 1, 3),
    (-0.00047184321073267, 2, -3),
    (-0.00030001780793026, 2, 0),
    (4.7661393906987e-5, 2, 1),
    (-4.4141845330846e-6, 2, 3),
    (-7.2694996297594e-16, 2, 17),
    (-3.1679644845054e-5, 3, -4),
    (-2.8270797985312e-6, 3, 0),
    (-8.5205128120103e-10, 3, 6),
    (-2.2425281908e-6, 4, -5),
    (-6.5171222895601e-7, 4, -2),
    (-1.4341729937924e-13, 4, 10),
    (-4.0516996860117e-7, 5, -8),
    (-1.2734301741641e-9, 8, -11),
    (-1.7424871230634e-10, 8, -6),
    (-6.8762131295531e-19, 21, -29),
    (1.4478307828521e-20, 23, -31),
    (2.6335781662795e-23, 29, -38),
    (-1.1947622640071e-23, 30, -39),
    (1.8228094581404e-24, 31, -40),
    (-9.3537087292458e-26, 32, -41),
)

const REGION1_T_PH = (
    (-238.72489924521, 0, 0),
    (404.21188637945, 0, 1),
    (113.49746881718, 0, 2),
    (-5.8457616048039, 0, 6),
    (-0.0001528548241314, 0, 22),
    (-1.0866707695377e-6, 0, 32),
    (-13.391744872602, 1, 0),
    (43.211039183559, 1, 1),
    (-54.010067170506, 1, 2),
    (30.535892203916, 1, 3),
    (-6.5964749423638, 1, 4),
    (0.0093965400878363, 1, 10),
    (1.157364750534e-7, 1, 32),
    (-2.5858641282073e-5, 2, 10),
    (-4.0644363084799e-9, 2, 32),
    (6.6456186191635e-8, 3, 10),
    (8.0670734103027e-11, 3, 32),
    (-9.3477771213947e-13, 4, 32),
    (5.8265442020601e-15, 5, 32),
    (-1.5020185953503e-17, 6, 32),
)

"Dimensionless Gibbs energy of region 1 and its derivatives: (gπ, gππ, gτ, gττ, gπτ), and π and τ."
function region1_gibbs(p, T)
    pi_ = p / 16.53e6
    tau = 1386.0 / T
    a = 7.1 - pi_
    b = tau - 1.222
    gp = gpp = gt = gtt = gpt = zero(a * b)
    for (n, i, j) in REGION1_GIBBS
        # a^(i-2) b^(j-2) once, then multiplied up: five powers fewer per term
        c = n * a^(i - 2) * b^(j - 2)
        gp -= c * i * a * b^2
        gpp += c * i * (i - 1) * b^2
        gt += c * j * a^2 * b
        gtt += c * j * (j - 1) * a^2
        gpt -= c * i * j * a * b
    end
    return gp, gpp, gt, gtt, gpt, pi_, tau
end

"Specific volume, enthalpy, and heat capacity of region 1, with dv/dp at constant T and dv/dT at constant p."
function region1_pT(p, T)
    gp, gpp, gt, gtt, gpt, pi_, tau = region1_gibbs(p, T)
    v = R_WATER * T * pi_ * gp / p
    h = R_WATER * T * tau * gt
    cp = -R_WATER * tau^2 * gtt
    v_p = R_WATER * T * pi_^2 * gpp / p^2
    v_T = R_WATER * pi_ / p * (gp - tau * gpt)
    return (; v, h, cp, v_p, v_T)
end

"Specific entropy of region 1: (h - g) / T"
function region1_entropy(p, T)
    a, b = 7.1 - p / 16.53e6, 1386.0 / T - 1.222
    return region1_pT(p, T).h / T - R_WATER * sum(n * a^i * b^j for (n, i, j) in REGION1_GIBBS)
end

"""
Temperature from pressure and enthalpy. The backward equation of the release is off by up to 25 mK, which would make
`T`, `h` and the density disagree; two Newton steps remove that.
"""
function region1_T_ph(p, h)
    T = backward(REGION1_T_PH, p / 1.0e6, h / 2.5e6 + 1)
    for _ in 1:2
        s = region1_pT(p, T)
        T -= (s.h - h) / s.cp
    end
    return T
end

function backward(rows, a, b)
    T = zero(a * b)
    for (n, i, j) in rows
        T += n * a^i * b^j
    end
    return T
end

const REGION4 = (
    1167.0521452767, -724213.16703206, -17.073846940092, 12020.82470247, -3232555.0322333, 14.91510861353,
    -4823.2657361591, 405113.40542057, -0.23855557567849, 650.17534844798,
)

# The boiling line, IAPWS-IF97 region 4. Without limits; see Water.jl for those.
function region4_p(T)
    n = REGION4
    x = T + n[9] / (T - n[10])
    A = x^2 + n[1] * x + n[2]
    B = n[3] * x^2 + n[4] * x + n[5]
    C = n[6] * x^2 + n[7] * x + n[8]
    return 1.0e6 * (2C / (-B + sqrt(B^2 - 4A * C)))^4
end

function region4_T(p)
    n = REGION4
    b = (p / 1.0e6)^(1 // 4)
    E = b^2 + n[3] * b + n[6]
    F = n[1] * b^2 + n[4] * b + n[7]
    G = n[2] * b^2 + n[5] * b + n[8]
    d = 2G / (-F - sqrt(F^2 - 4E * G))
    return (n[10] + d - sqrt((n[10] + d)^2 - 4 * (n[9] + n[10] * d))) / 2
end
