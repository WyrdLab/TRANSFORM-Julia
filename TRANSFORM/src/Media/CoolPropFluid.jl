export CoolPropFluid

"""
    CoolPropFluid(name)

A fluid of the library [CoolProp](http://www.coolprop.org), by its name there: `"CarbonDioxide"`, `"Helium"`, `"Hydrogen"`, `"ParaHydrogen"`, `"Nitrogen"`, `"R134a"`, `"Air"` and some
hundred more. As gas, liquid, mixture of both and above the critical point. It needs `using CoolProp`.

It replaces `Helium_ph`, `CarbonDioxide_ph`, `Nitrogen_ph`, `Hydrogen_ph` and `ParaHydrogen_ph` of TRANSFORM, whose tables are made from CoolProp, its `R134a_ph`, which is that of Modelica, and
its `ExternalMedia`. Helium has TRANSFORM's two corrections of viscosity and conductivity.

- A mixture of liquid and steam has no heat capacity and no conductivity (`NaN`), as for [`Water`](@ref); TRANSFORM has mean values, and rounds the corner where boiling starts.
- Air and other mixtures of substances work as a gas or liquid only, not while they boil.
- Below the pressure of the triple point there is only gas, also where it would freeze.
- Only first derivatives.
- The properties are calculated anew each time, which takes some 0.1 ms for a state of one phase: for many volumes of water take `Water`.
"""
struct CoolPropFluid <: AbstractMedium
    name::String
end
