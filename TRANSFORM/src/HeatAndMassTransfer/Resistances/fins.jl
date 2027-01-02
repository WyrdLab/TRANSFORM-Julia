export StraightFin, PinFin, AnnularFin, UniformFin, fin_efficiency, fin_area

"A fin for [`fin_efficiency`](@ref) and [`fin_area`](@ref)."
abstract type Fin end

"    StraightFin(; L, th, width = 1, profile = :rectangular)\n\nA fin along a flat wall: `L` from the wall to its tip, `th` thick at the wall, in m. Its profile is `:rectangular`, `:triangular` or `:parabolic`."
Base.@kwdef struct StraightFin <: Fin
    L::Float64
    th::Float64
    width::Float64 = 1
    profile::Symbol = :rectangular
end
"    PinFin(; L, D, profile = :rectangular)\n\nA round pin with the length `L` and, at the wall, the diameter `D`; `:triangular` is a cone."
Base.@kwdef struct PinFin <: Fin
    L::Float64
    D::Float64
    profile::Symbol = :rectangular
end
"    AnnularFin(; r_inner, r_outer, th)\n\nA flat ring around a tube. Its outer edge gives off heat too: it counts as `th / 2` more radius."
Base.@kwdef struct AnnularFin <: Fin
    r_inner::Float64
    r_outer::Float64
    th::Float64
end
"    UniformFin(; L, perimeter, cross_area, tip = false)\n\nA fin of any cross-section that does not change along its length `L`. With `tip` its end gives off heat too."
Base.@kwdef struct UniformFin <: Fin
    L::Float64
    perimeter::Float64
    cross_area::Float64
    tip::Bool = false
end

"    fin_area(fin)\n\nThe surface in m² to which [`fin_efficiency`](@ref) refers. The free wall between fins is not part of it."
fin_area(f::UniformFin) = f.perimeter * f.L + f.tip * f.cross_area
fin_area(f::PinFin) = f.profile == :triangular ? π / 2 * f.D * hypot(f.L, f.D / 2) : π * f.D * f.L
fin_area(f::AnnularFin) = 2π * ((f.r_outer + f.th / 2)^2 - f.r_inner^2)
function fin_area(f::StraightFin)
    f.profile == :rectangular && return 2 * f.width * f.L
    f.profile == :triangular && return 2 * f.width * hypot(f.L, f.th / 2)
    c = sqrt(1 + (f.th / f.L)^2)
    return f.width * (c * f.L + f.L^2 / f.th * log(f.th / f.L + c))
end

"""
    fin_efficiency(fin, alpha, lambda)

The heat that a [`StraightFin`](@ref), [`PinFin`](@ref), [`AnnularFin`](@ref) or [`UniformFin`](@ref) gives off over what it would if it were as warm as the wall everywhere, for the
heat transfer coefficient `alpha` in W/(m²·K) and the conductivity `lambda` in W/(m·K). Fins are then a [`HeatConductance`](@ref) with `UA = alpha * fin_efficiency(...) * fin_area(fin) * number`.
TRANSFORM: `FinEfficiency`.
"""
fin_efficiency(f::Fin, alpha, lambda) = efficiency(f, alpha, lambda)
efficiency(f::UniformFin, alpha::Real, lambda::Real) = uniform_efficiency(alpha * f.perimeter / (lambda * f.cross_area) * f.L^2, f.tip ? f.cross_area / (f.perimeter * f.L) : 0)
function efficiency(f::Union{StraightFin, PinFin}, alpha::Real, lambda::Real)
    pin = f isa PinFin
    m2 = (pin ? 4 / f.D : 2 / f.th) * alpha / lambda * f.L^2 # (mL)^2
    f.profile == :rectangular && return uniform_efficiency(m2, 0)
    f.profile == :parabolic && !pin && return 2 / (1 + sqrt(1 + 4m2))
    f.profile == :triangular || throw(ArgumentError("no fin with the profile $(f.profile)"))
    m2 < 1.0e-6 && return 1 - m2 / (pin ? 6 : 2)
    x = 2sqrt(m2)
    return pin ? 4 * besselix(2, x) / (x * besselix(1, x)) : 2 * besselix(1, x) / (x * besselix(0, x))
end
function uniform_efficiency(m2, tip)
    sides = m2 < 1.0e-6 ? 1 - m2 / 3 : tanh(sqrt(m2)) / sqrt(m2)
    return (sides + tip) / ((1 + m2 * tip * sides) * (1 + tip))
end
function efficiency(f::AnnularFin, alpha::Real, lambda::Real)
    m2, r2 = 2 * alpha / (lambda * f.th), f.r_outer + f.th / 2
    m2 * r2^2 < 1.0e-8 && return 1 - m2 * (r2 - f.r_inner)^2 / 3
    a, b = sqrt(m2) * f.r_inner, sqrt(m2) * r2
    # Bessel functions without their exponential parts, which would overflow for a large fin
    far = exp(-2 * (b - a))
    return 2a / (b^2 - a^2) * (besselkx(1, a) * besselix(1, b) - besselix(1, a) * besselkx(1, b) * far) / (besselix(0, a) * besselkx(1, b) * far + besselkx(0, a) * besselix(1, b))
end
@register_symbolic fin_efficiency(f::Fin, alpha, lambda)
