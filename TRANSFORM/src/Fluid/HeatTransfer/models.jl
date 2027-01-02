export AbstractHeatTransfer, IdealHeatTransfer, ConstantCoefficient, TwoRegionNusselt, heat_transfer_coefficient

"""
    AbstractHeatTransfer

Heat transfer between the fluid and the wall of a pipe. A new one defines
`heat_transfer_coefficient(option, parameters, f)` in W/(m²·K), with `f` the fluid in one volume: `Re`, `Pr`, `lambda`, `p`, `h`,
the mass flux `G` in kg/(m²·s) without its sign, the `medium`, the `diameter`, the temperature `T_wall` of the wall, and `first`
and `last`, the pressure and enthalpy in the two volumes at the ends of the pipe. `parameters` holds the numbers of the option, as parameters of the model.
"""
abstract type AbstractHeatTransfer end

"    IdealHeatTransfer()\n\nThe wall is as warm as the fluid. Join the pipe to something that sets the heat flow, not the temperature. TRANSFORM: `Ideal`."
struct IdealHeatTransfer <: AbstractHeatTransfer end

"    ConstantCoefficient(alpha)\n\nThe same heat transfer coefficient `alpha`, in W/(m²·K), in every volume."
struct ConstantCoefficient <: AbstractHeatTransfer
    alpha::Float64
end
heat_transfer_coefficient(::ConstantCoefficient, parameters, f) = parameters.alpha

"""
    TwoRegionNusselt(; Nu_laminar = 4.36)

`Nu_laminar` in laminar flow, Dittus-Boelter in turbulent flow. With the exponent 0.4 for a fluid that is heated, in both
directions, as in TRANSFORM: for water that is cooled (Pr = 7) this is about 20 % too high. Not for a boiling fluid, which has
no Prandtl number: the run stops there. Use [`BoilingTube`](@ref) for that.
"""
Base.@kwdef struct TwoRegionNusselt <: AbstractHeatTransfer
    Nu_laminar::Float64 = 4.36
end
heat_transfer_coefficient(::TwoRegionNusselt, parameters, f) =
    nusselt_two_region(f.Re, f.Pr, parameters.Nu_laminar) * f.lambda / f.diameter
