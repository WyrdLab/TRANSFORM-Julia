export CoolPropFluid

"""
    CoolPropFluid(name)

A fluid of the library [CoolProp](http://www.coolprop.org), by its name there: `"CarbonDioxide"`, `"Helium"`, `"Hydrogen"`, `"ParaHydrogen"`, `"Nitrogen"`, `"R134a"`, `"Air"` and some
hundred more. As gas, liquid, mixture of both and above the critical point. It needs `using CoolProp`.

It replaces `Helium_ph`, `CarbonDioxide_ph`, `Nitrogen_ph`, `Hydrogen_ph`, `ParaHydrogen_ph` and `R134a_ph` of TRANSFORM, whose tables are made from CoolProp, and its `ExternalMedia`.
The properties are calculated anew each time, which takes some 0.1 ms for a state of one phase: for many volumes of water take [`Water`](@ref).
"""
struct CoolPropFluid <: AbstractMedium
    name::String
end
