export AbstractHeatTransfer, IdealHeatTransfer, ConstantCoefficient, TwoRegionNusselt, Nusselt, heat_transfer_coefficient, at_wall, convection

"""
    AbstractHeatTransfer

Heat transfer between the fluid and the wall of a pipe. A new one defines
`heat_transfer_coefficient(option, parameters, f)` in W/(m²·K), with `f` the fluid in one volume: `Re`, `Pr`, `mu`, `lambda`, `p`, `h`, `T`, the distance `x` of its middle from the end where the fluid comes in, the `roughness`,
the mass flow rate `m_flow` of one pipe and the mass flux `G` in kg/(m²·s), both without their sign, the `medium`, the `diameter`, the temperature `T_wall` of the wall, and `first`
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

"""
    Nusselt(correlation; length = nothing)

Any Nusselt number, a function of the fluid `f` in a volume, see [`AbstractHeatTransfer`](@ref):

    Nusselt(f -> nusselt_kazimi_carelli(f.Re, f.Pr, 1.2))                                    # sodium along rods
    Nusselt(f -> laminar_turbulent(f.Re, 4.36, nusselt_gnielinski(f.Re, f.Pr)))
    Nusselt(f -> nusselt_sieder_tate(f.Re, f.Pr, f.mu / at_wall(f).mu))
    Nusselt(f -> nusselt_grimison(f.Re * 0.02 / f.diameter, f.Pr; D = 0.02, across = 0.03, along = 0.03); length = 0.02)

The function works with numbers and may be any, also with branches, but must not contain parameters of a model.
`length` is the one in the Nusselt number, the hydraulic diameter if not given. `f.Re` does not fall below 1, because most correlations have an infinite slope at 0. Not for a boiling fluid. TRANSFORM:
`Nus`, `Nus_DittusBoelter_Simple`, `Nus_McCartyWolf_Simple`, `FlowAcrossTubeBundles_Grimison`, `Nus_SinglePhase_2Region_modelBased` with the correlations in `BaseClasses.SinglePhase` and others.
"""
struct Nusselt{F} <: AbstractHeatTransfer
    correlation::F
    length::Union{Float64, Nothing}
end
Nusselt(correlation; length = nothing) = Nusselt(correlation, length)
const FLUID = (:p, :h, :T, :mu, :m_flow, :x, :roughness, :G, :Re, :Pr, :lambda, :diameter, :T_wall)
heat_transfer_coefficient(option::Nusselt, parameters, f) =
    nusselt_number(option, f.medium, [[f[k] for k in FLUID]; f.first...; f.last...]) * f.lambda / (option.length === nothing ? f.diameter : parameters.length)
# With numbers, so that a correlation may have branches and tables
@noinline function nusselt_number(option::Nusselt, medium, values)
    f = NamedTuple{FLUID}(Tuple(values[1:length(FLUID)]))
    first, last = (values[end - 3], values[end - 2]), (values[end - 1], values[end])
    return option.correlation((; f..., medium, first, last, Re = (f.Re^4 + 1)^(1 // 4)))
end
@register_symbolic nusselt_number(option::Nusselt, medium::AbstractMedium, values::AbstractVector)
"    at_wall(f)\n\nThe fluid at the temperature of the wall: `T`, `rho`, `cp`, `mu`, `lambda` and `Pr`. For [`Nusselt`](@ref)."
function at_wall(f)
    w = fluid_state(f.medium, f.p, enthalpy(f.medium, f.p, f.T_wall))
    return (; w.T, w.rho, w.cp, w.mu, w.lambda, Pr = w.mu * w.cp / w.lambda)
end

"""
    convection(option, medium, p, T_wall, T_fluid; m_flow, diameter, area = π / 4 * diameter^2, x = 0, roughness = 0)

The heat transfer coefficient that an [`AbstractHeatTransfer`](@ref) gives for a fluid of given pressure, temperature and mass flow rate, for a surface without a model of its flow:

    HeatConductance(UA = (T_a, T_b) -> A * convection(TwoRegionNusselt(), Water(), 1.0e5, T_a, T_b; m_flow = 0.1, diameter = 0.02))

`area` of the cross-section. The properties are those at `T_fluid`; give the mean temperature there if they shall count for the film. TRANSFORM: `Resistances.Heat.ConvectionMedia`.
"""
function convection(option, medium, p, T_wall, T_fluid; m_flow, diameter, area = π / 4 * diameter^2, x = 0, roughness = 0)
    h = enthalpy(medium, p, T_fluid)
    s, G = fluid_state(medium, p, h), abs(m_flow) / area
    f = (; medium, m_flow = abs(m_flow), p, h, T = T_fluid, s.mu, x, roughness, G, Re = G * diameter / s.mu, Pr = s.mu * s.cp / s.lambda, s.lambda, diameter, T_wall, first = (p, h), last = (p, h))
    return heat_transfer_coefficient(option, option, f)
end
