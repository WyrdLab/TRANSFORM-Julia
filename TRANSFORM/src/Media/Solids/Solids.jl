export AbstractSolid, SS316, ConstantSolid, solid_density, solid_heat_capacity, solid_conductivity

"""
    AbstractSolid

A solid whose properties depend on its temperature. A new one defines `solid_density(s)`, constant because the walls do
not expand, `solid_heat_capacity(s, T)` and `solid_conductivity(s, T)`.
"""
abstract type AbstractSolid end

function solid_density end
function solid_heat_capacity end
function solid_conductivity end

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
