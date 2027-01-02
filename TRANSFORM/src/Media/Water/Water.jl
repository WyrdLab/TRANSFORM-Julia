export Water, saturation_temperature, saturation_pressure

"""
    Water()

Water and steam, IAPWS-IF97 with the IAPWS viscosity and conductivity: liquid, boiling and steam from 273.15 K to 1073.15 K and
up to 100 MPa. Regions 1, 2 and 4 of the formulation. The region around the critical point (region 3) is not there, so boiling ends at
16.5 MPa; the properties are `NaN` there, as everywhere outside.

Boiling water is a mixture in equilibrium whose two phases move together. Its viscosity is that of the homogeneous model
(McAdams), with which the friction formulas of one phase also hold for the mixture. It has no heat capacity and no
conductivity: both are `NaN`.
"""
struct Water <: AbstractMedium end

const P_TRIPLE = region4_p(273.15)
const P_BOIL_MAX = region4_p(623.15)
const P_CRITICAL = region4_p(647.096)
const T_ROUNDING = 1.0e-9 # K: what a state at an edge may be off after it went from T to h and back

"Saturation pressure of water in Pa, from 273.15 K to the critical point at 647.096 K; `NaN` elsewhere."
saturation_pressure(T) = 273.15 <= plain(T) <= 647.096 ? region4_p(float(T)) : oftype(float(T), NaN)
"Saturation temperature of water in K, the inverse of [`saturation_pressure`](@ref): from 611.2 Pa to 22.064 MPa; `NaN` elsewhere."
saturation_temperature(p) = P_TRIPLE <= plain(p) <= P_CRITICAL ? region4_T(float(p)) : oftype(float(p), NaN)

# On the boiling line, where pressure and temperature do not tell, this is the enthalpy of the liquid
function enthalpy(::Water, p::PlainReal, T::PlainReal)
    p, T = promote(float(p), float(T))
    P, t = plain(p), plain(T)
    outside = oftype(p, NaN)
    (273.15 <= t <= 1073.15 && 0 < P <= 100.0e6) || return outside
    if t <= 623.15 && P >= P_TRIPLE
        (P > P_BOIL_MAX || t <= region4_T(P) + T_ROUNDING) && return region1_pT(p, T).h
    end
    P > P_BOIL_MAX && t < boundary23_temperature(P) - T_ROUNDING && return outside
    return region2_pT(p, T).h
end

function fluid_state(::Water, p::PlainReal, h::PlainReal)
    p, h = promote(float(p), float(h))
    P, H = plain(p), plain(h)
    outside = FluidState(ntuple(_ -> oftype(p, NaN), 7)...)
    (0 < P <= 100.0e6) || return outside

    if P >= P_TRIPLE && H < 1.68e6 # as much as the liquid can have
        T = region1_T_ph(p, h)
        t = plain(T)
        s = region1_pT(p, T)
        # Far from the liquid the backward equation gives a wrong temperature: it does not give the enthalpy back
        if 273.15 - T_ROUNDING <= t <= 623.15 + T_ROUNDING && abs(plain(s.h) - H) < 1.0e-3
            # Close to boiling the enthalpy decides, because the temperature changes too little there
            P > P_BOIL_MAX && return one_phase(p, T, s)
            T_boil = region4_T(P)
            (t < T_boil - 0.01 || H < region1_pT(P, T_boil).h) && return one_phase(p, T, s)
        end
    end
    if P_TRIPLE <= P <= P_BOIL_MAX
        T = region4_T(p)
        l, v = region1_pT(p, T), region2_pT(p, T)
        H < plain(l.h) && return outside
        H <= plain(v.h) && return boiling(p, h, T, l, v)
    end
    H > 2.0e6 || return outside # less than any steam has
    T = region2_T_ph(p, h)
    t = plain(T)
    coldest = P > P_BOIL_MAX ? boundary23_temperature(P) : 273.15
    coldest - T_ROUNDING <= t <= 1073.15 + T_ROUNDING || return outside
    s = region2_pT(p, T)
    return abs(plain(s.h) - H) < 1.0e-3 ? one_phase(p, T, s) : outside
end

function one_phase(p, T, s)
    rho = 1 / s.v
    h_p = s.v - T * s.v_T # dh/dp at constant T
    return FluidState(
        promote(
            T, rho, -(s.v_p - s.v_T * h_p / s.cp) * rho^2, -s.v_T / s.cp * rho^2, s.cp,
            water_viscosity(T, rho), water_conductivity(T, s)
        )...
    )
end

# The mixture of the saturated liquid `l` and the saturated steam `v`
function boiling(p, h, T, l, v)
    dh, dv = v.h - l.h, v.v - l.v
    x = (h - l.h) / dh
    # Along the boiling line temperature, enthalpies and volumes change with the pressure
    T_p = ForwardDiff.derivative(region4_T, p)
    h_p(s) = s.v - T * s.v_T + s.cp * T_p
    v_p(s) = s.v_p + s.v_T * T_p
    x_p = -((1 - x) * h_p(l) + x * h_p(v)) / dh
    rho = 1 / (l.v + x * dv)
    rho_p = -rho^2 * ((1 - x) * v_p(l) + x * v_p(v) + x_p * dv)
    mu = 1 / ((1 - x) / water_viscosity(T, 1 / l.v) + x / water_viscosity(T, 1 / v.v))
    return FluidState(promote(T, rho, rho_p, -rho^2 * dv / dh, oftype(rho, NaN), mu, oftype(rho, NaN))...)
end

function saturation_state(::Water, p::PlainReal)
    p = float(p)
    P_TRIPLE <= plain(p) <= P_BOIL_MAX || return no_saturation(p)
    T = region4_T(p)
    l, v = region1_pT(p, T), region2_pT(p, T)
    rho_l, rho_v = 1 / l.v, 1 / v.v
    return NamedTuple{SATURATION}(
        promote(
            T, water_surface_tension(T), P_CRITICAL, l.h, v.h, rho_l, rho_v, l.cp, v.cp,
            water_viscosity(T, rho_l), water_viscosity(T, rho_v), water_conductivity(T, l), water_conductivity(T, v)
        )
    )
end
highest_boiling_pressure(::Water) = P_BOIL_MAX
saturation_pressure(::Water, T::PlainReal) = plain(T) > 647.096 ? oftype(float(T), P_CRITICAL) : saturation_pressure(T)

function entropy(m::Water, p::PlainReal, h::PlainReal)
    p, h = promote(float(p), float(h))
    T = fluid_state(m, p, h).T
    isfinite(plain(T)) || return oftype(h, NaN)
    line = P_TRIPLE <= plain(p) <= P_BOIL_MAX ? boiling_line(p) : nothing
    return if line !== nothing && plain(line.h_l) <= plain(h) <= plain(line.h_v)
        line.s_l + (h - line.h_l) / (line.h_v - line.h_l) * (line.s_v - line.s_l)
    elseif plain(T) <= 623.15 + T_ROUNDING && plain(h) < 1.68e6 && P_TRIPLE <= plain(p)
        region1_entropy(p, T)
    else
        region2_entropy(p, T)
    end
end

function isentropic_enthalpy(m::Water, p::PlainReal, h::PlainReal, p_out::PlainReal)
    p, h, p_out = promote(float(p), float(h), float(p_out))
    outside = oftype(h, NaN)
    T, P = fluid_state(m, p, h).T, plain(p_out)
    (isfinite(plain(T)) && 0 < P <= 100.0e6) || return outside
    s = entropy(m, p, h)
    steam(T) = region2_pT(p_out, isentropic_temperature(region2_entropy, region2_pT, p_out, s, plain(T))).h
    liquid(T) = region1_pT(p_out, isentropic_temperature(region1_entropy, region1_pT, p_out, s, plain(T))).h
    above(s_limit) = plain(s) >= plain(s_limit) * (1 - 1.0e-9) # both within the rounding of T
    below(s_limit) = plain(s) <= plain(s_limit) * (1 + 1.0e-9)
    P < P_TRIPLE && return above(region2_entropy(p_out, oftype(p_out, 273.15))) ? steam(273.15) : outside
    if P > P_BOIL_MAX
        T_steam = boundary23_temperature(p_out)
        above(region2_entropy(p_out, T_steam)) && return steam(T_steam)
        return below(region1_entropy(p_out, oftype(p_out, 623.15))) ? liquid(623.15) : outside
    end
    line = boiling_line(p_out)
    plain(s) >= plain(line.s_v) && return steam(line.T)
    plain(s) <= plain(line.s_l) && return liquid(line.T)
    return line.h_l + (s - line.s_l) / (line.s_v - line.s_l) * (line.h_v - line.h_l)
end
# Between its ends, where the equations for liquid and steam do not meet exactly, a mixture is taken as a straight line
function boiling_line(p)
    T = region4_T(p)
    return (; T, h_l = region1_pT(p, T).h, h_v = region2_pT(p, T).h, s_l = region1_entropy(p, T), s_v = region2_entropy(p, T))
end
# Newton steps in log(T), of which the entropy is almost a straight line. The last one carries the derivatives
function isentropic_temperature(entropy, state, p, s, T)
    step(p, s, T) = T * exp((s - entropy(p, T)) / state(p, T).cp)
    for _ in 1:50
        T_next = clamp(step(plain(p), plain(s), T), T / 1.5, 1.5T)
        done = abs(T_next - T) < 1.0e-9T
        T = T_next
        done && break
    end
    T = step(p, s, T)
    return 273.15 - 1.0e-5 <= plain(T) <= 1073.15 + 1.0e-6 ? T : oftype(T, NaN)
end
