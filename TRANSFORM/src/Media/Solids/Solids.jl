export AbstractSolid, SS316, ConstantSolid, UO2, ZrNb, HeliumGap, solid_density, solid_heat_capacity, solid_enthalpy, solid_conductivity

"""
    AbstractSolid

A solid whose properties depend on its temperature. A new one defines `solid_density(s)`, constant because the walls do
not expand, `solid_heat_capacity(s, T)` and `solid_conductivity(s, T)`.
"""
abstract type AbstractSolid end

function solid_density end
function solid_heat_capacity end
function solid_conductivity end
"    solid_enthalpy(s, T)\n\nHeat in J/kg that the solid takes up from 298.15 K to `T`: the integral of its heat capacity."
function solid_enthalpy(s::AbstractSolid, T)
    # Steps of 1 K that stay where they are: with steps that move with T the enthalpy fell where the heat capacity has a narrow peak
    step = T < 298.15 ? -1.0 : 1.0
    whole = floor(Int, (T - 298.15) / step)
    integral(T_0, dT) = dT * (5 * solid_heat_capacity(s, T_0 + dT * (0.5 - sqrt(0.15))) + 8 * solid_heat_capacity(s, T_0 + dT / 2) + 5 * solid_heat_capacity(s, T_0 + dT * (0.5 + sqrt(0.15)))) / 18
    last = 298.15 + step * whole
    return sum(integral(298.15 + step * k, step) for k in 0:(whole - 1); init = 0.0) + integral(last, T - last)
end
@register_symbolic solid_enthalpy(s::AbstractSolid, T)
@register_derivative solid_enthalpy(s, T) 2 solid_heat_capacity(s, T)

"Stainless steel 316. TRANSFORM: `Media.Solids.SS316`, fits from aksteel.com."
struct SS316 <: AbstractSolid end
solid_density(::SS316) = 7990.0
solid_heat_capacity(::SS316, T) = 500.0
# No less than the value at 0 K: below -873 K the line is negative, and a search for a steady state can end up there
solid_conductivity(::SS316, T) = 11.34905 + 0.013 * max(T, 0)

"A solid with constant properties."
Base.@kwdef struct ConstantSolid <: AbstractSolid
    rho::Float64
    cp::Float64
    lambda::Float64
end
solid_density(s::ConstantSolid) = s.rho
solid_heat_capacity(s::ConstantSolid, T) = s.cp
solid_conductivity(s::ConstantSolid, T) = s.lambda

# The dimensions of fuel are those at room temperature, so its density is too: the mass stays what it is
"""
Uranium dioxide with 5 % of pores, not irradiated, up to 3120 K. TRANSFORM: `Media.Solids.UO2`, from Popov et al., ORNL/TM-2000/351. The density is that at 298 K.
"""
struct UO2 <: AbstractSolid end
solid_density(::UO2) = 0.95 * 10970 / (9.9734e-1 + 9.802e-6 * 298 - 2.705e-10 * 298^2 + 4.391e-13 * 298^3)^3
# No lower than 100 K, where a search for a steady state can end up and the formulas have no value
function solid_heat_capacity(::UO2, T)
    T = max(T, 100)
    x = exp(548.68 / T)
    return 302.27 * (548.68 / T)^2 * x / (x - 1)^2 + 2 * 8.463e-3 * T + 8.741e7 * 18531.7 * exp(-18531.7 / T) / T^2
end
function solid_conductivity(::UO2, T)
    x = max(T, 100) / 1000
    return 0.95 / 1.1 * (115.8 / (7.5408 + 17.692 * x + 3.6142 * x^2) + 7410.5 * x^(-5 / 2) * exp(-16.35 / x))
end

"Zirconium with 2.5 % niobium, for cladding, 300 to 1100 K. TRANSFORM: `Media.Solids.ZrNb_E125`, from IAEA-THPH, 2008. The density is that at 298 K."
struct ZrNb <: AbstractSolid end
solid_density(::ZrNb) = 6657 - 0.2861 * 298
solid_heat_capacity(::ZrNb, T) = 221 + 0.172 * T - 5.87e-5 * T^2
solid_conductivity(::ZrNb, T) = 14 + 0.0115 * max(T, 0)

"Helium at 1 bar that does not move, for the gap around fuel, 273 to 1773 K. TRANSFORM: `Media.Solids.Helium`, from IAEA-THPH, 2008. The density is that at 1023 K."
struct HeliumGap <: AbstractSolid end
solid_density(::HeliumGap) = 48.13 / 1023.15
solid_heat_capacity(::HeliumGap, T) = 5193.0
solid_conductivity(::HeliumGap, T) = (x = max(T, 0); 0.0333 + 4.356e-4 * x - 1.286e-7 * x^2 + 1.924e-11 * x^3)
