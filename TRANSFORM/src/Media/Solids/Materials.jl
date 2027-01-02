export Solid

"""
    Solid(rho, cp, lambda; T_min = 0, T_max = Inf)

A solid with the density `rho` in kg/m³ and the heat capacity `cp(T)` in J/(kg·K) and conductivity `lambda(T)` in W/(m·K) as functions of the
temperature in K, or as numbers. Outside `T_min` to `T_max` the values at the end hold.
"""
struct Solid{C, L} <: AbstractSolid
    rho::Float64
    cp::C
    lambda::L
    T_min::Float64
    T_max::Float64
end
Solid(rho, cp, lambda; T_min = 0, T_max = Inf) = Solid(Float64(rho), cp, lambda, Float64(T_min), Float64(T_max))
solid_density(s::Solid) = s.rho
solid_heat_capacity(s::Solid, T) = of_temperature(s.cp, T, s.T_min, s.T_max)
solid_conductivity(s::Solid, T) = of_temperature(s.lambda, T, s.T_min, s.T_max)
of_temperature(x::Real, T, T_min, T_max) = x
of_temperature(f::Function, T::PlainReal, T_min, T_max) = f(clamp(T, T_min, T_max))
@register_symbolic of_temperature(f::Function, T, T_min::Float64, T_max::Float64)

# The materials of TRANSFORM's `Media.Solids`, with its numbers and limits
export AlloyN, HastelloyN, Inconel625, Inconel690, SS304, SS304_TRACE, SS316_TRACE, HT9, Cr225Mo1
export Copper, Molybdenum, Tungsten, Rhenium, Beryllium, Graphite, Alumina, B4C, YSZ, Concrete, FOAMGLAS, FiberGlass
export SodiumSolid, UC, UN, UPuZr, UZr, ZircHydride, GenericSolid

# The parabola nearest to the points of a table. TRANSFORM: `PartialSimpleAlloy_TableBased`.
function parabola(table)
    c = Tuple([x^k for (x, _) in table, k in 0:2] \ last.(table))
    return T -> evalpoly(T, c)
end

# The cubic spline through a table, constant outside it. TRANSFORM: `PartialSimpleAlloy_SplineBased`, whose slopes are the mean of
# those on both sides. Not `smooth_slopes`, which lowers some of them: the values would differ.
function spline(table)
    x, y = first.(table), last.(table)
    s = diff(y) ./ diff(x)
    d = [s[1]; (s[1:(end - 1)] + s[2:end]) / 2; s[end]]
    return function (T)
        T = clamp(T, x[1], x[end])
        i = clamp(searchsortedfirst(x, T) - 1, 1, length(x) - 1)
        return cubic_hermite(T, x[i], x[i + 1], y[i], y[i + 1], d[i], d[i + 1])[1]
    end
end

"Alloy N (Hastelloy N), a nickel alloy for molten fluoride salts. TRANSFORM: `Media.Solids.AlloyN`, density from Haynes brochure H-2052."
AlloyN() = Solid(
    8860, T -> 4.614019521e-4 * T^2 - 0.3402230706309 * T + 488.9450478878976,
    T -> 1.4642857143e-5 * T^2 - 3.20821428571e-4 * T + 9.766543865178583; T_min = 273.15, T_max = 1773.15
)

"Hastelloy N with the values of the supplier; the heat capacity has a step near 845 K. TRANSFORM: `Media.Solids.Hastelloy_N_Haynes`, from Haynes brochure H-2052 and INL/EXT-11-23076."
HastelloyN() = Solid(
    8860, T -> 409.9 + 0.142 * T + 39.25 * (T - 845) / sqrt((T - 845)^2 + 100),
    T -> 1.928571e-5 * T^2 - 7.407214e-3 * T + 1.235864e1; T_min = 273.15, T_max = 1773.15
)

"Inconel 625, a nickel alloy. TRANSFORM: `Media.Solids.Inconel625`, from the product bulletin of Special Metals."
function Inconel625()
    cp = [
        (294.15, 410.0), (366.15, 427.0), (477.15, 456.0), (589.15, 481.0), (700.15, 511.0), (811.15, 536.0), (922.15, 565.0),
        (1033.15, 590.0), (1144.15, 620.0), (1255.15, 645.0), (1366.15, 670.0),
    ]
    lambda = [
        (294.15, 9.8), (366.15, 10.8), (477.15, 12.5), (589.15, 14.1), (700.15, 15.7), (811.15, 17.5), (922.15, 19.0),
        (1033.15, 20.8), (1144.15, 22.8), (1255.15, 25.2),
    ]
    return Solid(8440, parabola(cp), parabola(lambda); T_min = 273.15, T_max = 1773.15)
end

"Inconel 690, a nickel alloy. TRANSFORM: `Media.Solids.Inconel690`, from Special Metals bulletin SMC-079."
function Inconel690()
    cp = [
        (298.15, 450.0), (373.15, 471.0), (473.15, 497.0), (573.15, 525.0), (673.15, 551.0), (773.15, 578.0), (873.15, 604.0),
        (973.15, 631.0), (1073.15, 658.0), (1173.15, 684.0), (1273.15, 711.0), (1373.15, 738.0),
    ]
    lambda = [
        (373.15, 13.5), (473.15, 15.4), (573.15, 17.3), (673.15, 19.1), (773.15, 21.0), (873.15, 22.9), (973.15, 24.8),
        (1073.15, 26.6), (1173.15, 28.5), (1273.15, 30.1),
    ]
    return Solid(8190, parabola(cp), parabola(lambda); T_min = 273.15, T_max = 1773.15)
end

"Stainless steel 304. TRANSFORM: `Media.Solids.SS304`, from aksteel.com."
SS304() = Solid(8030, 500, T -> 11.34905 + 0.013 * T; T_min = 273.15, T_max = 1773.15)

"Stainless steel 304 with a heat capacity that depends on the temperature. TRANSFORM: `Media.Solids.SS304_TRACE`, from Kim, ANL-75-55, 1975. The density is that at `T_density`."
SS304_TRACE(; T_density = 298.15) = Solid(
    7984 - 2.651e-1 * T_density - 1.158e-4 * T_density^2, T -> 4184 * (0.1122 + 3.222e-5 * T), T -> 8.116 + 1.618e-2 * T;
    T_min = 273.15, T_max = 3273.15
)

"Stainless steel 316 with a heat capacity that depends on the temperature. TRANSFORM: `Media.Solids.SS316_TRACE`, from Kim, ANL-75-55, 1975. The density is that at `T_density`."
SS316_TRACE(; T_density = 298.15) = Solid(
    8084 - 4.209e-1 * T_density - 3.894e-5 * T_density^2, T -> 4184 * (0.1097 + 3.174e-5 * T), T -> 9.248 + 1.571e-2 * T;
    T_min = 273.15, T_max = 3273.15
)

"HT9, a steel with 12 % chromium for fuel cladding; it turns to austenite near 1040 K. TRANSFORM: `Media.Solids.HT9`, conductivity from Leibowitz and Blomquist, 1988."
HT9() = Solid(
    7470, 460, T -> splice_tanh(12.027 + 1.218e-2 * T, 17.622 + 2.428e-2 * T - 1.696e-5 * T^2, T - 1038.5, 11.5);
    T_min = 273.15, T_max = 1773.15
)

"Steel with 2.25 % chromium and 1 % molybdenum. TRANSFORM: `Media.Solids.Cr225Mo1`, from IAEA-THPH, 2008, and the Metals Design Handbook, DOE/HTGR-88106. From 1088.71 K the conductivity is constant."
function Cr225Mo1()
    cp = [
        (293.15, 458.0), (373.15, 474.0), (473.15, 507.0), (573.15, 555.0), (673.15, 617.0), (773.15, 694.0), (873.15, 786.0),
        (973.15, 893.0), (1073.15, 1015.0), (1173.15, 1152.0), (1273.15, 1303.0), (1373.15, 1469.0),
    ]
    table = [
        (294.26, 36.17), (310.93, 36.35), (338.71, 36.69), (366.48, 36.86), (394.26, 37.04), (422.04, 37.21), (449.82, 37.21),
        (477.59, 37.21), (505.37, 37.21), (533.15, 37.04), (560.93, 36.86), (588.71, 36.52), (616.48, 36.17), (644.26, 35.83),
        (672.04, 35.48), (699.82, 34.96), (727.59, 34.61), (755.37, 34.1), (783.15, 33.58), (810.93, 33.06), (838.71, 32.54),
        (866.48, 32.02), (894.26, 31.67), (922.04, 31.15), (949.82, 30.63), (977.59, 29.77), (1005.37, 28.38), (1033.15, 27.0),
        (1060.93, 26.65), (1088.71, 26.48),
    ]
    lambda = parabola(table)
    return Solid(7800, parabola(cp), T -> lambda(min(T, 1088.71)); T_min = 273.15, T_max = 1773.15)
end

"Oxygen-free copper of high conductivity, residual resistivity ratio 200, 0 to 750 K. TRANSFORM: `Media.Solids.Copper.OFHC_RRR200`, conductivity above 400 K from Ho et al., 1972; below, no source given. Below 50 K the conductivity is constant."
function Copper()
    lambda = [
        (50.0, 1100.0), (55.0, 911.0), (60.0, 783.0), (70.0, 625.0), (80.0, 543.0), (90.0, 498.0), (100.0, 471.0), (125.0, 434.0),
        (150.0, 424.0), (200.0, 411.0), (250.0, 404.0), (300.0, 399.0), (400.0, 393.0), (500.0, 386.0), (600.0, 379.0),
        (700.0, 373.0), (800.0, 366.0),
    ]
    einstein(x) = x^2 * exp(x) / (exp(x) - 1)^2
    cp(T) = 324.7 * einstein(257.4 / T) + 65.91 * einstein(118.4 / T) + 0.05575 * T
    return Solid(8917, T -> cp(max(T, 1)), spline(lambda); T_min = 0, T_max = 750)
end

"Molybdenum, 13 to 2800 K. TRANSFORM: `Media.Solids.Molybdenum`, from the TPRC Data Series, volumes 1 and 4."
function Molybdenum()
    cp = [
        (1.0, 0.0), (13.23, 0.795), (14.14, 0.913), (14.38, 0.942), (15.27, 1.089), (16.1, 1.256), (16.61, 1.357), (16.71, 1.373),
        (18.34, 1.721), (19.24, 1.968), (19.39, 1.997), (19.46, 2.018), (21.3, 2.629), (23.16, 3.442), (26.81, 5.472),
        (31.13, 9.01), (35.98, 14.537), (40.77, 21.713), (46.62, 32.339), (51.85, 43.208), (57.56, 55.768), (62.6, 67.031),
        (67.52, 77.707), (68.42, 79.8), (73.46, 90.895), (73.53, 90.812), (80.61, 105.465), (86.23, 116.728), (91.57, 127.53),
        (96.69, 136.071), (102.73, 144.989), (108.36, 152.693), (113.27, 160.061), (118.39, 166.007), (125.51, 174.338),
        (131.14, 179.865), (136.73, 185.685), (142.22, 191.044), (149.98, 197.073), (155.8, 202.139), (161.44, 205.069),
        (166.97, 208.838), (174.57, 212.313), (180.88, 215.285), (186.74, 218.258), (192.37, 220.854), (200.32, 224.036),
        (201.57, 224.873), (202.37, 224.999), (202.63, 226.59), (207.25, 227.092), (208.03, 226.841), (212.53, 229.018),
        (212.74, 229.437), (215.86, 230.19), (218.05, 231.572), (221.86, 232.786), (225.64, 234.0), (227.59, 234.042),
        (231.42, 236.052), (235.29, 236.805), (236.95, 237.894), (241.36, 238.689), (244.84, 238.648), (247.05, 239.485),
        (250.64, 241.16), (256.22, 242.206), (256.31, 242.248), (262.57, 243.337), (264.8, 243.546), (268.3, 244.384),
        (270.89, 244.718), (300.0, 248.277), (400.0, 260.0), (500.0, 263.35), (600.0, 267.537), (700.0, 272.142), (800.0, 276.329),
        (900.0, 282.609), (1000.0, 288.052), (1100.0, 294.332), (1200.0, 301.868), (1300.0, 309.823), (1400.0, 319.872),
        (1500.0, 329.082), (1600.0, 339.968), (1700.0, 350.854), (1800.0, 363.414), (1900.0, 375.137), (2000.0, 388.535),
        (2100.0, 404.026), (2200.0, 418.68), (2300.0, 435.427), (2400.0, 456.361), (2500.0, 481.482), (2600.0, 510.79),
        (2700.0, 544.284), (2800.0, 581.965), (2860.0, 607.086),
    ]
    lambda = [
        (0.0, 0.0), (1.0, 14.6), (2.0, 29.2), (3.0, 43.8), (4.0, 58.4), (5.0, 73.0), (6.0, 87.6), (7.0, 102.0), (8.0, 117.0),
        (9.0, 131.0), (10.0, 145.0), (11.0, 160.0), (12.0, 174.0), (13.0, 188.0), (14.0, 201.0), (15.0, 215.0), (16.0, 228.0),
        (18.0, 253.0), (20.0, 277.0), (25.0, 325.0), (30.0, 355.0), (35.0, 362.0), (40.0, 351.0), (45.0, 326.0), (50.0, 300.0),
        (60.0, 269.0), (70.0, 230.0), (80.0, 209.0), (90.0, 192.0), (100.0, 179.0), (150.0, 149.0), (200.0, 143.0), (250.0, 140.0),
        (273.2, 139.0), (300.0, 138.0), (350.0, 136.0), (400.0, 134.0), (500.0, 130.0), (600.0, 126.0), (700.0, 122.0),
        (800.0, 118.0), (900.0, 115.0), (1000.0, 112.0), (1100.0, 108.0), (1200.0, 105.0), (1300.0, 102.0), (1400.0, 99.6),
        (1500.0, 97.0), (1600.0, 94.6), (1700.0, 92.5), (1800.0, 90.7), (1900.0, 89.3), (2000.0, 88.3), (2200.0, 85.8),
        (2400.0, 84.0), (2600.0, 82.5), (2800.0, 81.3),
    ]
    return Solid(10220, spline(cp), spline(lambda); T_min = 13.23, T_max = 2800)
end

"Tungsten, 4 to 3100 K. TRANSFORM: `Media.Solids.Tungsten`, from the TPRC Data Series, volumes 1 and 4."
function Tungsten()
    cp = [
        (1.0, 0.0), (11.81, 0.394), (11.87, 0.392), (12.46, 0.446), (12.57, 0.458), (14.07, 0.619), (14.24, 0.658), (14.46, 0.681),
        (14.65, 0.704), (14.82, 0.724), (15.92, 0.899), (16.51, 0.993), (17.05, 1.093), (17.62, 1.205), (18.03, 1.298),
        (18.38, 1.369), (19.06, 1.505), (19.42, 1.624), (20.23, 1.847), (20.44, 1.892), (20.5, 1.938), (22.44, 2.68),
        (25.85, 4.375), (29.74, 7.147), (33.74, 10.752), (38.22, 15.747), (43.0, 21.847), (48.5, 29.584), (53.94, 37.275),
        (59.4, 44.757), (59.8, 45.385), (64.47, 51.916), (65.57, 52.963), (70.83, 59.453), (74.51, 63.723), (79.97, 69.668),
        (85.29, 74.609), (91.31, 80.387), (96.69, 84.992), (101.99, 88.509), (107.25, 92.319), (113.74, 96.003), (119.4, 98.934),
        (125.05, 101.949), (130.67, 104.084), (137.97, 107.266), (144.02, 110.029), (149.89, 111.829), (155.81, 113.127),
        (163.16, 115.179), (169.36, 116.812), (175.38, 117.984), (182.89, 119.408), (189.29, 120.664), (195.41, 121.417),
        (198.67, 121.878), (201.36, 122.757), (202.1, 122.255), (204.38, 123.134), (207.7, 123.469), (209.94, 124.097),
        (213.17, 124.515), (215.33, 124.557), (219.42, 125.102), (222.53, 125.855), (225.11, 126.19), (228.57, 126.525),
        (230.61, 126.609), (234.27, 127.153), (237.34, 127.53), (243.1, 127.949), (248.71, 128.995), (254.97, 129.581),
        (260.78, 129.875), (268.65, 130.293), (273.15, 130.586), (373.15, 135.945), (473.15, 137.955), (573.15, 139.965),
        (650.0, 141.556), (700.0, 142.77), (750.0, 143.942), (800.0, 145.156), (850.0, 146.371), (900.0, 147.585),
        (950.0, 148.799), (1000.0, 150.013), (1100.0, 152.483), (1200.0, 154.953), (1300.0, 157.466), (1400.0, 159.978),
        (1500.0, 162.532), (1600.0, 165.086), (1700.0, 167.681), (1800.0, 170.277), (1900.0, 172.915), (2000.0, 175.553),
        (2100.0, 178.232), (2200.0, 180.912), (2300.0, 184.052), (2400.0, 186.313), (2500.0, 189.076), (2600.0, 191.839),
        (2700.0, 194.644), (2800.0, 197.449), (2900.0, 200.255), (3000.0, 203.102), (3100.0, 205.991),
    ]
    lambda = [
        (0.0, 0.0), (1.0, 1440.0), (2.0, 2870.0), (3.0, 4260.0), (4.0, 5560.0), (5.0, 6710.0), (6.0, 7620.0), (7.0, 8240.0),
        (8.0, 8530.0), (9.0, 8510.0), (10.0, 8240.0), (12.0, 7240.0), (14.0, 6040.0), (16.0, 4930.0), (18.0, 4000.0),
        (20.0, 3260.0), (25.0, 2040.0), (30.0, 1310.0), (35.0, 890.0), (40.0, 650.0), (50.0, 417.0), (60.0, 318.0), (70.0, 276.0),
        (80.0, 256.0), (90.0, 244.0), (100.0, 235.0), (150.0, 210.0), (200.0, 197.0), (250.0, 186.0), (273.2, 182.0),
        (300.0, 178.0), (350.0, 170.0), (400.0, 162.0), (500.0, 149.0), (600.0, 139.0), (700.0, 133.0), (800.0, 128.0),
        (900.0, 124.0), (1000.0, 121.0), (1200.0, 115.0), (1400.0, 111.0), (1600.0, 107.0), (1800.0, 103.0), (2000.0, 100.0),
        (2200.0, 97.7), (2400.0, 95.7), (2600.0, 93.8), (2800.0, 92.4), (3000.0, 91.3), (3500.0, 89.8), (3653.0, 89.5),
    ]
    return Solid(19300, spline(cp), spline(lambda); T_min = 4, T_max = 3100)
end

"Rhenium. TRANSFORM: `Media.Solids.Rhenium`, heat capacity from report AD0806940, conductivity above 400 K from Ho et al., 1972; below, no source given."
Rhenium() = Solid(
    20800, T -> (3.023e-2 + 5.81e-6 * T) * 4186.8, T -> 31.424 + 6.266e-3 * T + 1.2609e-6 * T^2 + 6542 / (T + 150);
    T_min = 273.15, T_max = 3453
)

"Beryllium, 250 to 1560 K, with the heat of its change of structure at 1527 K. TRANSFORM: `Media.Solids.Beryllium`, from NIST-JANAF, 1998, and IAEA-THPH, 2008."
function Beryllium()
    shomate(t, A, B, C, D, E, F) = A * t + B / 2 * t^2 + C / 3 * t^3 + D / 4 * t^4 - E / t + F
    low(T) = shomate(T / 1000, 21.20694, 5.68819, 0.968019, -0.001749, -0.587526, -8.554858)
    high(T) = shomate(T / 1000, 30.00037, -0.000396, 0.000169, -0.000026, -0.000105, -6.970377)
    # The heat capacity is the slope of the enthalpy, here in J/kg, so that it holds the heat of the change; also in UPuZr and UZr
    h(T) = splice_tanh(high(T), low(T), T - 1527, 33) * 1000 / 0.009012182
    return Solid(1850, T -> ForwardDiff.derivative(h, T), T -> 202.5 - 0.1723 * T + 5.467e-5 * T^2; T_min = 250, T_max = 1560)
end

"""
Nuclear graphite after a `fluence` of fast neutrons in 1/m²: 0, 0.2e25, 0.5e25, 1e25, or 3e25 for all from there to 8e25. Only the
conductivity depends on it. TRANSFORM: `Media.Solids.Graphite.Graphite_0` to `Graphite_4`, which give no source.
"""
function Graphite(; fluence = 0)
    c = Dict(
        0.0 => (169.245, -1.2489e-1, 3.28248e-5, 0.0),
        0.2e25 => (90.1445, -3.6493e-2, -3.42932e-6, 4.56817e-9),
        0.5e25 => (46.6649, -6.75616e-3, -7.83929e-6, 3.3354e-9),
        1.0e25 => (30.5337, -1.5501e-3, -5.513e-6, 2.03348e-9),
        3.0e25 => (29.8193, -7.56914e-3, 1.20901e-6, 0.0)
    )[fluence]
    cp(T) = -143.9883 + 3.6677 * T - 0.0022 * T^2 + 4.6251e-7 * T^3
    return Solid(1776.66, cp, T -> evalpoly(T, c); T_min = 273.15, T_max = 1773.15)
end

"Sintered alumina, Al₂O₃. TRANSFORM: `Media.Solids.Alumina`, which gives no source."
Alumina() = Solid(
    3950, T -> 1117 + 0.14 * (T - 273.15) - 411 * exp(-0.006 * (T - 273.15)),
    T -> 5.85 + 15360 * exp(-0.002 * (T - 273.15)) / ((T - 273.15) + 516); T_min = 273.15, T_max = 1773.15
)

"Boron carbide, a neutron absorber, dense and not irradiated. TRANSFORM: `Media.Solids.B4C`, from NIST-JANAF, 1998, and MATPRO, NUREG/CR-6150, 1995."
function B4C()
    shomate(t) = (95.99853 + 23.16513 * t - 0.409604 * t^2 + 0.081414 * t^3 - 4.395208 / t^2) / 0.055255
    return Solid(2520, T -> shomate(T / 1000), T -> 1 / (1.79e-2 + 4.98e-5 * min(T, 1700)); T_min = 273.15, T_max = 2700)
end

"Zirconia stabilized with yttria. TRANSFORM: `Media.Solids.YSZ`, which gives no source."
YSZ() = Solid(6000, 600, 2.5; T_min = 0.15, T_max = 3000)

"Dense concrete with siliceous aggregate, dry. TRANSFORM: `Media.Solids.Concrete`, from NUREG/CR-7031, 2010, and PNNL-15870, 2006."
function Concrete()
    cp(t) = 900 + max(t - 100, 0) - max(t - 200, 0) + 0.5 * (max(t - 200, 0) - max(t - 400, 0))
    return Solid(2300, T -> cp(T - 273.15), T -> 0.85 * (2 - 0.0011 * (T - 273.15)); T_min = 273.15, T_max = 1273.15)
end

"Insulation of cellular glass. TRANSFORM: `Media.Solids.FOAMGLAS`, from the data sheet of the supplier."
FOAMGLAS() = Solid(
    117, 770, T -> 2.59916e-7 * (T - 273.15)^2 + 1.40496e-4 * (T - 273.15) + 3.846e-2; T_min = 273.15, T_max = 1773.15
)

"Insulation of glass fiber. TRANSFORM: `Media.Solids.FiberGlassGeneric`, heat capacity from NCEL CR 83.005, 1983."
FiberGlass() = Solid(72.083, 960, T -> 1.03001e-4 * T + 2.86571e-3; T_min = 273.15, T_max = 1773.15)

"Liquid sodium that does not move, for the layer between fuel and cladding. TRANSFORM: `Media.Solids.Sodium`, values for about 940 K, no source given."
SodiumSolid() = Solid(791, 1251, 58.41; T_min = 273.15, T_max = 1773.15)

"Uranium carbide, a nuclear fuel. TRANSFORM: `Media.Solids.UC`, from IAEA-THPH, 2008. The density is that at `T_density` without pores: `porosity` only lowers the conductivity."
function UC(; porosity = 0, T_density = 298.15)
    lambda(t) = splice_tanh(20.2 + 1.48e-3 * t, 21.7 - 3.04e-3 * t + 3.61e-6 * t^2, t - 700, 10) * (1 - porosity) / (1 + porosity)
    return Solid(
        13500 * (1 - 2.13e-5 * T_density - 2.04e-8 * T_density^2),
        T -> (0.2397 - 5.068e-6 * T + 1.7604e-8 * T^2 - 3488.1 / T^2) * 1000, T -> lambda(T - 273.15); T_min = 273.15, T_max = 3273.15
    )
end

"Uranium mononitride, a nuclear fuel. TRANSFORM: `Media.Solids.UN`, from Hayes et al., 1990. The density is that at `T_density` without pores: `porosity` only lowers the conductivity."
function UN(; porosity = 0, T_density = 298.15)
    cp(T) = (51.14 * (365.7 / T)^2 * exp(365.7 / T) / (exp(365.7 / T) - 1)^2 + 9.491e-3 * T + 2.6415e11 / T^2 * exp(-18081 / T)) / 0.252
    return Solid(
        (14.42 - 2.779e-4 * T_density - 4.897e-8 * T_density^2) * 1000, cp,
        T -> min(1.864 * exp(-2.14 * porosity) * T^0.361, 29.5); T_min = 10, T_max = 3170
    )
end

"""
Uranium-plutonium-zirconium alloy, a metal fuel, with the mass fractions `X_Pu` (0.11 to 0.2) and `X_Zr` (0.06 to 0.15) and the heat of its changes of structure
between 873 and 923 K. TRANSFORM: `Media.Solids.UPuZr`, from INL/EXT-15-36520, 2018, and the SAS4A manual. The density is that at `T_density`.
"""
function UPuZr(; X_Pu = 0.15, X_Zr = 0.1, T_density = 298.15)
    X_U = 1 - X_Pu - X_Zr
    M = 1 / (X_Pu / 0.23905 + X_Zr / 0.091224 + X_U / 0.23803)
    splice(high, low, T) = splice_tanh(high, low, T - 898.15, 25)
    # In kcal/mol, with t in °C
    h(t) = splice(2.91 + 0.00379 * t + 3.12e-6 * t^2, 0.00636 * (t - 25) + 3.18e-6 * (t^2 - 625), t + 273.15)
    expansion(T) = splice(17.5e-6 * (873.15 - 293.15) + 0.005 + 20.1e-6 * (T - 923.15), 17.5e-6 * (T - 293.15), T)
    k = (
        17.5 * ((1 - 2.23 * X_Zr) / (1 + 1.61 * X_Zr) - 2.62 * X_Pu),
        0.0154 * ((1 + 0.061 * X_Zr) / (1 + 1.61 * X_Zr) + 0.9 * X_Pu), 9.38e-6 * (1 - 2.7 * X_Pu),
    )
    return Solid(
        1 / (X_Pu / 19840 + X_Zr / 6520 + X_U / 19050) / (1 + expansion(T_density))^3,
        T -> ForwardDiff.derivative(h, T - 273.15) * 4184 / M, T -> evalpoly(T, k); T_min = 273.15, T_max = 1373.15
    )
end

"""
Uranium-zirconium alloy, a metal fuel, with the mass fraction `X_Zr` (up to 0.2) and the heat of its changes of structure between 940 and 1000 K.
TRANSFORM: `Media.Solids.UZr`, from INL/EXT-15-36520, 2018, and Takahashi et al., 1989. The density is that at `T_density`.
"""
function UZr(; X_Zr = 0.1, T_density = 298.15)
    M = 1 / (X_Zr / 0.091224 + (1 - X_Zr) / 0.23803)
    x = X_Zr * M / 0.091224
    low(T) = (7.9274 * T + 0.041734 / 2 * T^2 - 5.6967e5 / T) / M
    h(T) = splice_tanh(low(970) + 20.0e3 + 35.2 / M * (T - 970), low(T), T - 970, 30)
    T_f = min(T_density, 900) # above, the expansion goes on in a straight line
    expansion = 0.01 * (-0.424 + 1.658e-3 * T_f - 1.052e-6 * T_f^2 + 1.115e-9 * T_f^3) + 2.474e-5 * (T_density - T_f)
    return Solid(
        1 / (X_Zr / 6520 + (1 - X_Zr) / 19050) / (1 + expansion)^3, T -> ForwardDiff.derivative(h, T),
        T -> 16.309 + 0.02713 * T - 46.27 * x + 22.985 * x^2; T_min = 273.15, T_max = 1500
    )
end

"Zirconium hydride, a solid moderator, with `X` hydrogen atoms per zirconium atom, more than 1.6. TRANSFORM: `Media.Solids.ZircHydride`, from LA-UR-24-23049, 2024, and INL/RPT-22-68555, 2024. Only the density depends on `X`; the rest is for 1.89."
ZircHydride(; X = 1.89) = Solid(
    1 / (0.1706 + 0.0042 * X) * 1000, T -> (-0.48 + 0.1166 * T - 4.54e-5 * T^2) / 0.093129,
    T -> 1000 / (31.147 - 7.678e-3 * T + 2.1452e-5 * T^2); T_min = 10, T_max = 1200
)

"A solid like plain carbon steel; material and source are not known. TRANSFORM: `Media.Solids.CustomSolids.Lambda_fT_d_7763_cp_fT`. For its other custom solids use [`ConstantSolid`](@ref)."
GenericSolid() = Solid(7763, T -> 0.3986 * T + 341.74, T -> -0.0469 * min(T, 1073.15) + 76.813; T_min = 0, T_max = 1.0e6)
