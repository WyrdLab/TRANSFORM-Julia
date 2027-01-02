export MassTransfer

"""
    MassTransfer(; sherwood, diffusion, length = nothing, per_mole = 1)
    MassTransfer(; alpha, per_mole = 1)

How fast a trace substance passes between the fluid in a pipe and its wall:

    MassTransfer(sherwood = f -> laminar_turbulent(f.Re, 4.36, nusselt_dittus_boelter(f.Re, f.Sc)), diffusion = DIFFUSION[:T2_FLiBe])

- `sherwood`: a function of the fluid `f`, as for [`Nusselt`](@ref), with the Schmidt number `f.Sc`. Every correlation of a Nusselt number gives a Sherwood number if it gets `Sc` in place of `Pr`.
- `diffusion`: the diffusion coefficient in m²/s, a number or a function of the temperature, such as an [`Arrhenius`](@ref). `length`: the one in the Sherwood number, the hydraulic diameter if not given.
- `alpha`: in place of these three the coefficient itself in m/s, a number or a function of `f`.
- `per_mole`: how much one mole is in the unit that the medium counts the substance in: 1 for mol, the molar mass in kg/mol for kg, 6.022e23 for atoms.

TRANSFORM: `MassTransfer.Models.DistributedPipe_TraceMass_1D`.
"""
struct MassTransfer{F}
    coefficient::F
    per_mole::Float64
end
function MassTransfer(; alpha = nothing, sherwood = nothing, diffusion = nothing, length = nothing, per_mole = 1)
    (alpha === nothing) == (sherwood === nothing) && throw(ArgumentError("give either alpha or sherwood and diffusion"))
    alpha isa Real && return MassTransfer(Returns(Float64(alpha)), Float64(per_mole))
    alpha === nothing || return MassTransfer(alpha, Float64(per_mole))
    return MassTransfer(Float64(per_mole)) do f
        d = diffusion isa Real ? diffusion : diffusion(f.T)
        return sherwood((; f..., Sc = f.mu / (fluid_state(f.medium, f.p, f.h).rho * d))) * d / (length === nothing ? f.diameter : length)
    end
end
MassTransfer(f::Function, per_mole::Float64) = MassTransfer{typeof(f)}(f, per_mole)
mass_transfer_coefficient(law::MassTransfer, f) = nusselt_number(Nusselt(law.coefficient), f.medium, [[f[k] for k in FLUID]; f.first...; f.last...])
