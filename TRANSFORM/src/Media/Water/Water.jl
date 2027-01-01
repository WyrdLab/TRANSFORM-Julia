export Water

"""
    Water()

Liquid water, IAPWS-IF97 with the IAPWS viscosity and conductivity; 273.15 to 623.15 K, up to 100 MPa.
Steam and boiling water are not there yet: below the saturation pressure the properties are `NaN`.
"""
struct Water <: AbstractMedium end

function enthalpy(::Water, p::PlainReal, T::PlainReal)
    s = region1_pT(p, T)
    return in_region1(p, T) ? s.h : oftype(s.h, NaN)
end

function fluid_state(::Water, p::PlainReal, h::PlainReal)
    T = region1_T_ph(p, h)
    near_region1(p, T) || return FluidState(ntuple(_ -> oftype(T, NaN), 7)...)
    s = region1_pT(p, T)
    # The enthalpy of steam also gives a temperature, a wrong one: it does not give the enthalpy back
    abs(s.h - h) < 1 || return FluidState(ntuple(_ -> oftype(T, NaN), 7)...)
    rho = 1 / s.v
    h_p = s.v - T * s.v_T # dh/dp at constant T
    return FluidState(
        T, rho, -(s.v_p - s.v_T * h_p / s.cp) * rho^2, -s.v_T / s.cp * rho^2, s.cp,
        water_viscosity(T, rho), water_conductivity(T, rho)
    )
end
