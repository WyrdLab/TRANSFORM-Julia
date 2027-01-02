export vapor_pressure_therminol66, Liquid, FLiBe, FLiNaK, KFZrF4, NaFZrF4, NaFNaBF4, KClMgCl2, NaClKClMgCl2, SolarSalt, Sodium, NaK, Lithium, PbLi, DowthermA, Therminol66, EthyleneGlycol50, EngineOil

"""
    Liquid(; rho, cp, mu, lambda, T_zero = 0, T_ref, kappa_T = 2.89e-10, p_ref = 1e5)

A liquid whose properties depend on the temperature.

- `rho` in kg/m³ and `cp` in J/(kg·K): the coefficients of a polynomial in `T - T_zero`, as in `rho = (2413.0, -0.4884)`, or a number. `rho` may also be a function of the temperature in K.
- `mu` in Pa·s and `lambda` in W/(m·K): functions of the temperature in K, or numbers.
- `kappa_T`: how much the density grows for each Pa, over its value at `T_ref`. Seldom known, and seldom important.
- `T_ref`: a usual temperature in K. There a change of pressure at constant enthalpy changes the temperature as it should; elsewhere by almost that much.

`h = 0` at 273.15 K and `p_ref`, if the liquid were liquid there. So an enthalpy from TRANSFORM does not fit for sodium, NaF-NaBF4 and lead-lithium, which count from elsewhere there: give the temperature. Nothing stops a run below the freezing point, or outside the range of the data given with each liquid here.
"""
struct Liquid{R, C, M, L} <: AbstractMedium
    rho::R
    cp::C
    mu::M
    lambda::L
    T_zero::Float64
    T_ref::Float64
    p_ref::Float64
    rho_ref::Float64
    kappa_T::Float64
    h_p::Float64 # dh/dp at constant temperature
end
function Liquid(; rho, cp, mu, lambda, T_zero = 0, T_ref, kappa_T = 2.89e-10, p_ref = 1.0e5)
    coefficients(x) = x isa Function ? x : Float64.(Tuple(x))
    rho, cp = coefficients(rho), coefficients(cp)
    rho_ref, slope = at(rho, T_ref, T_zero)
    h_p = (1 + T_ref * slope / rho_ref) / rho_ref
    kappa_T > T_ref * slope^2 / (rho_ref^3 * at(cp, T_ref, T_zero)[1]) || throw(ArgumentError("kappa_T is too small for a pressure to follow from the density"))
    return Liquid(rho, cp, mu, lambda, Float64(T_zero), Float64(T_ref), p_ref, rho_ref, kappa_T, h_p)
end
# A property and its slope
at(c::Tuple, T, T_zero) = (x = T - T_zero; (evalpoly(x, c), length(c) == 1 ? zero(x) : evalpoly(x, ntuple(i -> i * c[i + 1], length(c) - 1))))
at(f::Function, T, T_zero) = (f(T), ForwardDiff.derivative(f, T))
heat(m::Liquid, x) = x * evalpoly(x, ntuple(i -> m.cp[i] / i, length(m.cp))) # the integral of cp

enthalpy(m::Liquid, p::PlainReal, T::PlainReal) = heat(m, T - m.T_zero) - heat(m, 273.15 - m.T_zero) + m.h_p * (p - m.p_ref)
function fluid_state(m::Liquid, p::PlainReal, h::PlainReal)
    p, h = promote(float(p), float(h))
    target = h - m.h_p * (p - m.p_ref) + heat(m, 273.15 - m.T_zero)
    x = m.T_ref - m.T_zero # Newton steps for the temperature; the last ones carry the derivatives
    dx = Inf
    for _ in 1:30
        dx = (plain(target) - heat(m, x)) / evalpoly(x, m.cp)
        x += dx
        abs(dx) < 1.0e-9 && break
    end
    x = abs(dx) < 1.0e-6 ? x : NaN # no temperature with this enthalpy
    x += (target - heat(m, x)) / evalpoly(x, m.cp)
    x += (target - heat(m, x)) / evalpoly(x, m.cp) # for second derivatives
    T, cp = x + m.T_zero, evalpoly(x, m.cp)
    rho, rho_T = at(m.rho, T, m.T_zero)
    rho += m.rho_ref * m.kappa_T * (p - m.p_ref)
    return FluidState(promote(T, rho, m.rho_ref * m.kappa_T - rho_T * m.h_p / cp, rho_T / cp, cp, at_temperature(m.mu, T), at_temperature(m.lambda, T))...)
end

"""
    FLiBe(; fuel = :none)

Molten salt of lithium and beryllium fluoride, 67-33 mol %, above 733 K. From Williams et al., ORNL/TM-2006/12. TRANSFORM: `LinearFLiBe_pT`.

With `fuel = :MSRE` the fuel salt of the Molten Salt Reactor Experiment, above 707 K, from Compere et al., ORNL-4865 (`LinearFLiBe_64LiF_30BeF2_5ZrF4_1UF4_CrFeNi`).
With `fuel = :thorium` LiF-BeF2-ThF4-UF4 of 71.5-16-12-0.5 mol %, and with `fuel = :none_TM3832` the salt without fuel of the same report, ORNL-TM-3832
(`LinearFLiBe_12Th_05U_pT`, `LinearFLiBe_9999Li7_pT`).
"""
function FLiBe(; fuel = :none)
    lb_ft3, Btu_lbF, Btu_hftF, lb_hft = 0.45359237 / 0.3048^3, 4186.8, 1055.05585262 / (3600 * 0.3048 / 1.8), 0.45359237 / (3600 * 0.3048)
    fahrenheit(a, b) = (a - 459.67b, 1.8b) .* lb_ft3 # from lb/ft³ over °F
    fuel == :none && return Liquid(rho = (2413.0, -0.4884), cp = 2416.0, mu = T -> 1.16e-4 * exp(3755 / T), lambda = T -> 0.63 + 5.0e-4 * T, T_ref = 800)
    fuel == :MSRE && return Liquid(
        rho = (2575.0, -0.513), T_zero = 273.15, cp = 0.57 * 4186.8, mu = T -> 1.16e-4 * exp(3755 / T), lambda = 1.0, T_ref = 800, kappa_T = 5.5072154e-11
    )
    fuel == :thorium && return Liquid(
        rho = fahrenheit(236.3, -0.0233), cp = 0.32 * Btu_lbF, mu = T -> 0.2637 * lb_hft * exp(7362 / 1.8T), lambda = 0.75 * Btu_hftF, T_ref = 800
    )
    fuel == :none_TM3832 && return Liquid(
        rho = fahrenheit(138.68, -0.01456), cp = 0.57 * Btu_lbF, mu = T -> 0.2806 * lb_hft * exp(6759 / 1.8T), lambda = 0.58 * Btu_hftF, T_ref = 800
    )
    throw(ArgumentError("fuel is :none, :MSRE, :thorium or :none_TM3832"))
end

"Molten salt LiF-NaF-KF, 46.5-11.5-42 mol %, above 727 K. From ORNL/TM-2006/12. TRANSFORM: `LinearFLiNaK_pT`."
FLiNaK() = Liquid(rho = (2729.0, -0.73), cp = 2010.0, mu = T -> 4.0e-5 * exp(4170 / T), lambda = T -> 0.43 + 5.0e-4 * T, T_ref = 800)
"Molten salt KF-ZrF4, 58-42 mol %, above 663 K. From ORNL/TM-2006/12. TRANSFORM: `LinearKFZrF4_pT`."
KFZrF4() = Liquid(rho = (3658.0, -0.887), cp = 1051.0, mu = T -> 1.59e-4 * exp(3179 / T), lambda = T -> -0.032 + 5.0e-4 * T, T_ref = 800)
"Molten salt NaF-ZrF4, 59.5-40.5 mol %, above 773 K. From ORNL/TM-2006/12. TRANSFORM: `LinearNaFZrF4_pT`."
NaFZrF4() = Liquid(rho = (3827.0, -0.889), cp = 1172.0, mu = T -> 7.67e-5 * exp(3977 / T), lambda = T -> 0.0052 + 5.0e-4 * T, T_ref = 800)
"Molten salt NaF-NaBF4, 8-92 mol %, with constant properties for 813 K. From ORNL/TM-2006/69. TRANSFORM: `ConstantPropertyLiquidNaFNaBF4`."
NaFNaBF4() = Liquid(rho = 1871.0, cp = 1507.0, mu = 1.38e-3, lambda = 0.4, T_ref = 813, kappa_T = 1 / (1871 * 1372^2))
"Molten salt KCl-MgCl2, 67-33 mol %. Density for 1030 to 1140 K, viscosity for 900 to 1030 K. TRANSFORM: `LinearKClMgCl2_67_33_pT`."
KClMgCl2() = Liquid(rho = (2000.7, -0.45709), cp = 1150.0, mu = T -> 1.408e-4 * exp(2262.979 / T), lambda = 0.4, T_ref = 1150)
"""
    NaClKClMgCl2(; MgCl2 = 50)

Molten salt NaCl-KCl-MgCl2: with 50 mol % of MgCl2 30-20-50, density for 693 to 883 K and viscosity for 673 to 823 K, or with 37.5 mol % 21.6-40.9-37.5, 723 to 973 K.
TRANSFORM: `LinearNaClKClMgCl2_30_20_50_pT` and the same with `_option2`, there with the heat capacity at 800 K.
"""
function NaClKClMgCl2(; MgCl2 = 50)
    MgCl2 == 50 && return Liquid(rho = (2226.0, -0.778), T_zero = 273.15, cp = 0.24 * 4186.8, mu = T -> 1.0e-3 * exp(3040 / T - 2.96), lambda = 0.39, T_ref = 800)
    MgCl2 == 37.5 && return Liquid(
        rho = (1974.0, -0.5878), T_zero = 273.15, cp = (1661.0, -1.843, 1.284e-3), mu = T -> 6.89e-4 * exp(1224.73 / T),
        lambda = T -> evalpoly(T - 273.15, (0.811, -1.066e-3, 7.151e-7)), T_ref = 800
    )
    throw(ArgumentError("MgCl2 is 50 or 37.5"))
end
"Solar salt NaNO3-KNO3, 60-40 % by mass, 573 to 873 K. From Zavoico, SAND2001-2100. TRANSFORM: `LinearNaNO3KNO3_6040mass_pT`, there with the heat capacity at 723 K."
SolarSalt() = Liquid(
    rho = (2090.0, -0.636), T_zero = 273.15, cp = (1443.0, 0.172), mu = T -> 1.21e-4 * exp(1841 / T), lambda = T -> 0.443 + 1.9e-4 * (T - 273.15), T_ref = 723.15
)
"Liquid sodium, 500 to 1200 K. TRANSFORM: `LinearSodium_pT`, there with the heat capacity at 800 K."
Sodium() = Liquid(rho = (1019.6, -0.24093), cp = (1287.0, 7.4338e-3), mu = T -> 7.9419e-5 * exp(822.5 / T), lambda = T -> 99.3504 - 0.043096 * T, T_ref = 800)
"Sodium and potassium, 22-78 %, liquid from 283 K. The viscosity is 16 % high at 973 K and 30 % at 1200 K. From IAEA-THPH. TRANSFORM: `LinearNaK_22_78_pT`, there with the heat capacity at 550 K."
NaK() = Liquid(
    rho = (933.68, -0.2424), cp = (1109.9, -0.60967, 3.884e-4), mu = T -> 9.3083e-5 * exp(556 / T), lambda = T -> evalpoly(T, (15.0006, 30.2877e-3, -20.8095e-6)), T_ref = 550
)
"Liquid lithium, 455 to 1500 K. From Zinkle, 1998. TRANSFORM: `Lithium.Utilities`; `ConstantPropertyLiquidLithium` has constant values."
Lithium() = Liquid(
    rho = T -> T < 3500 ? 278.5 - 0.04657 * T + 274.6 * (1 - T / 3500)^0.467 : oftype(T, NaN), cp = (4754.0, -0.925, 2.91e-4), mu = T -> T > 0 ? exp(-4.164 - 0.6374 * log(T) + 292.1 / T) : oftype(T, NaN),
    lambda = T -> evalpoly(T, (22.28, 0.05, -1.243e-5)), T_ref = 800, kappa_T = 1 / (467.356 * 4554^2)
)
"Lead and lithium, 15.7 % lithium atoms, with constant properties for 743 K. TRANSFORM: `ConstantPropertyLiquidPbLi`."
PbLi() = Liquid(rho = 9637.0, cp = 188.0, mu = 1.231e-3, lambda = 16.4, T_ref = 743, kappa_T = 1 / (9637 * 1785^2))
"Heat transfer oil Dowtherm A, 288 to 573 K. From its product data. TRANSFORM: `LinearDOWTHERM_A_95C`, there with the heat capacity at 368 K."
DowthermA() = Liquid(
    rho = (1326.1, -0.891977), cp = (754.676, 2.79813), mu = T -> exp(-14.68391 + (6117.467 + (-1.954432e6 + 2.797788e8 / T) / T) / T),
    lambda = T -> 0.185606 - 1.60002e-4 * T, T_ref = 368.15
)
"Heat transfer oil Therminol 66, 273 to 653 K. From its product data. TRANSFORM: `TableBasedTherminol66` and `LinearTherminol66_A_250C`, the second with the heat capacity at 523 K."
function Therminol66()
    rho = (1020.62, -0.614254, -3.21e-4)
    return Liquid(;
        rho, T_zero = 273.15, cp = (1496.005, 3.313, 8.970785e-4), mu = T -> evalpoly(T - 273.15, rho) * exp(586.375 / (T - 210.65) - 2.2809) * 1.0e-6,
        lambda = T -> evalpoly(T - 273.15, (0.118294, -3.3e-5, -1.5e-7)), T_ref = 523.15
    )
end
"Water with 50 % of ethylene glycol by mass, 255 to 394 K. TRANSFORM: `LinearEthyleneGlycol_50_Water`, there with the heat capacity at 293 K."
EthyleneGlycol50() = Liquid(
    rho = (1074.6944, -0.46739166, -1.77469e-3), T_zero = 273.15, cp = (0.81485, 7.3219e-4) .* 4180, mu = T -> 1.0e-3 * exp(-3.47509 + 691.856 / (T - 148.398)),
    lambda = T -> 1.7295772056 * evalpoly(T - 273.15, (0.23951, 8.9758e-5, -1.3975e-6)), T_ref = 293.15
)
"Engine oil, not used, 260 to 400 K, by least squares through the table of Incropera. TRANSFORM: `EngineOilUnused`."
function EngineOil()
    T = 260.0:20.0:400.0
    fitted(x, y, n) = Tuple([x^i for x in x, i in 0:n] \ y)
    mu = fitted(1 ./ T, log.([12.23, 2.17, 0.486, 0.141, 0.053, 0.025, 0.014, 0.009]), 3)
    lambda = fitted(T, [0.149, 0.146, 0.144, 0.141, 0.139, 0.137, 0.136, 0.134], 2)
    return Liquid(
        rho = (1064.0, -0.6), cp = fitted(T, [1760.0, 1830, 1910, 1990, 2080, 2160, 2250, 2340], 2),
        mu = T -> exp(evalpoly(1 / T, mu)), lambda = T -> evalpoly(T, lambda), T_ref = 320
    )
end
"    vapor_pressure_therminol66(T)\n\nIn Pa, at the temperature in K, for 420 to 650 K; down to 340 K up to 10 % off. From the product data of Therminol 66."
vapor_pressure_therminol66(T) = 1.0e3 * exp(17.6371 - 9094.51 / (T - 273.15 + 340))
