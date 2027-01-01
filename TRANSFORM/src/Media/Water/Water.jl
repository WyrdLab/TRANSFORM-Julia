export Water, saturation_temperature, saturation_pressure

"""
    Water()

Water and steam, IAPWS-IF97 with the IAPWS viscosity and conductivity: liquid, boiling and steam from 273.15 K to 1073.15 K and
up to 100 MPa. The region around the critical point (region 3 of the formulation) is not there, so boiling ends at
16.5 MPa; the properties are `NaN` there, as everywhere outside.

Boiling water is a mixture in equilibrium whose two phases move together. Its viscosity is that of the homogeneous model
(McAdams), with which the friction formulas of one phase also hold for the mixture. It has no heat capacity and no
conductivity: both are `NaN`.
"""
struct Water <: AbstractMedium end

const P_TRIPLE = saturation_pressure(273.15)
const P_BOIL_MAX = saturation_pressure(623.15)

function enthalpy(::Water, p::PlainReal, T::PlainReal)
    outside = oftype(p * T / 1, NaN)
    (273.15 <= T <= 1073.15 && 0 < p <= 100.0e6) || return outside
    T <= 623.15 && return p >= saturation_pressure(T) ? region1_pT(p, T).h : region2_pT(p, T).h
    return T > 863.15 || p <= boundary23_pressure(T) ? region2_pT(p, T).h : outside
end

function fluid_state(::Water, p::PlainReal, h::PlainReal)
    outside = FluidState(ntuple(_ -> oftype(p * h / 1, NaN), 7)...)
    (0 < p <= 100.0e6) || return outside
    # The limits of temperature get a margin for rounding, so that a state at the edge goes both ways
    if h < 1.68e6 # as much as the liquid can have
        T = region1_T_ph(p, h)
        if 273.15 - 1.0e-4 <= T <= 623.15 + 1.0e-4 && p >= saturation_pressure(T)
            s = region1_pT(p, T)
            # Far from the liquid the backward equation gives a wrong temperature: it does not give the enthalpy back
            abs(s.h - h) < 1 && return one_phase(p, T, s)
        end
    end
    if P_TRIPLE <= p <= P_BOIL_MAX
        T = saturation_temperature(p)
        l, v = region1_pT(p, T), region2_pT(p, T)
        h <= v.h && return h < l.h - 1 ? outside : boiling(p, h, T, l, v)
    end
    h > 2.0e6 || return outside
    T = region2_T_ph(p, h)
    (273.15 - 1.0e-4 <= T <= 1073.15 + 1.0e-4) || return outside
    (T <= 623.15 ? p <= P_BOIL_MAX : T > 863.15 || p <= boundary23_pressure(T)) || return outside
    s = region2_pT(p, T)
    return abs(s.h - h) < 1 ? one_phase(p, T, s) : outside
end

function one_phase(p, T, s)
    rho = 1 / s.v
    h_p = s.v - T * s.v_T # dh/dp at constant T
    return FluidState(
        promote(
            T, rho, -(s.v_p - s.v_T * h_p / s.cp) * rho^2, -s.v_T / s.cp * rho^2, s.cp,
            water_viscosity(T, rho), water_conductivity(T, rho)
        )...
    )
end

# The mixture of the saturated liquid `l` and the saturated steam `v`
function boiling(p, h, T, l, v)
    dh, dv = v.h - l.h, v.v - l.v
    x = (h - l.h) / dh
    # Along the boiling line temperature, enthalpies and volumes change with the pressure
    T_p = ForwardDiff.derivative(saturation_temperature, p)
    h_p(s) = s.v - T * s.v_T + s.cp * T_p
    v_p(s) = s.v_p + s.v_T * T_p
    x_p = -((1 - x) * h_p(l) + x * h_p(v)) / dh
    rho = 1 / (l.v + x * dv)
    rho_p = -rho^2 * ((1 - x) * v_p(l) + x * v_p(v) + x_p * dv)
    mu = 1 / ((1 - x) / water_viscosity(T, 1 / l.v) + x / water_viscosity(T, 1 / v.v))
    return FluidState(promote(T, rho, rho_p, -rho^2 * dv / dh, oftype(rho, NaN), mu, oftype(rho, NaN))...)
end
