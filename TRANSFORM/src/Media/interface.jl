export AbstractMedium, PlainReal, FluidState, fluid_state, temperature, density, enthalpy, saturation_state, saturation_pressure, entropy, highest_boiling_pressure, isentropic_enthalpy

"""
    AbstractMedium

A fluid whose state is its pressure `p` in Pa and specific enthalpy `h` in J/kg. Pressure and enthalpy, not pressure
and temperature, because they also describe a boiling fluid.

A new medium defines two functions, with `p`, `h` and `T` declared as `::PlainReal`:

- `fluid_state(m, p, h)`, which returns a [`FluidState`](@ref);
- `enthalpy(m, p, T)` in J/kg, for start values and boundaries given by temperature.

A medium that boils also defines [`saturation_state`](@ref) and [`saturation_pressure`](@ref), for the heat transfer there,
and [`highest_boiling_pressure`](@ref) if they end below the critical point.

The fluid must be compressible, if only a little: `rho_p + rho_h / rho > 0`. The pressure of a volume follows from it.

Outside the range of its formulas a medium returns `NaN`. The solver then takes a smaller step, and stops when that
does not help: a stop is better than a plausible number.
"""
abstract type AbstractMedium end
Base.isless(a::AbstractMedium, b::AbstractMedium) = isless(repr(a), repr(b)) # ModelingToolkit sorts what stands in one equation

"""
Any real number that is not a symbol: also the dual numbers of automatic differentiation. The methods of a medium take
these. With `::Real` Julia could not choose between them and the symbolic methods below.
"""
const PlainReal = Union{AbstractFloat, Integer, Rational, ForwardDiff.Dual}

"""
Everything the components need to know about a fluid at one pressure and enthalpy. It is one call, because finding the
temperature is most of the work and all the others follow from it.

| field | meaning |
|:--|:--|
| `T` | temperature in K |
| `rho` | density in kg/m³ |
| `rho_p` | derivative of the density with pressure at constant enthalpy |
| `rho_h` | derivative of the density with enthalpy at constant pressure |
| `cp` | heat capacity at constant pressure in J/(kg·K) |
| `mu` | viscosity in Pa·s |
| `lambda` | thermal conductivity in W/(m·K) |
"""
struct FluidState{R} <: FieldVector{7, R}
    T::R
    rho::R
    rho_p::R
    rho_h::R
    cp::R
    mu::R
    lambda::R
end
StaticArrays.similar_type(::Type{<:FluidState}, ::Type{R}, ::Size{(7,)}) where {R} = FluidState{R}

function fluid_state end
function enthalpy end

temperature(m::AbstractMedium, p, h) = fluid_state(m, p, h).T
density(m::AbstractMedium, p, h) = fluid_state(m, p, h).rho

"""
    saturation_state(m, p)

The boiling liquid (`_l`) and the steam it turns into (`_v`) at the pressure `p`: a named tuple with the temperature `T`, the
surface tension `sigma` in N/m, the critical pressure `p_critical`, and `h`, `rho`, `cp`, `mu` and `lambda` of both, as in
`h_l` and `h_v`. All are `NaN` where the fluid has no boiling line, which is the rule for a medium that does not define this.
"""
saturation_state(::AbstractMedium, p::PlainReal) = no_saturation(p)
no_saturation(p) = NamedTuple{SATURATION}(ntuple(_ -> oftype(float(p), NaN), length(SATURATION)))
const SATURATION = (:T, :sigma, :p_critical, :h_l, :h_v, :rho_l, :rho_v, :cp_l, :cp_v, :mu_l, :mu_v, :lambda_l, :lambda_v)

"""
    saturation_pressure(m, T)

The pressure at which the fluid boils at the temperature `T`; above the critical temperature the critical pressure.
"""
function saturation_pressure end

"    highest_boiling_pressure(m)\n\nUp to this pressure [`saturation_state`](@ref) has values."
highest_boiling_pressure(::AbstractMedium) = Inf

"""
    entropy(m, p, h)

The specific entropy in J/(kg·K) of `Water`, `IdealGas` and `CoolPropFluid`. Only differences mean something: each medium has its own zero.
"""
function entropy end

"""
    isentropic_enthalpy(m, p, h, p_out)

The specific enthalpy after an ideal expansion or compression from `p` and `h` to the pressure `p_out`, for turbines and compressors.
This method adds up `dh = dp / rho` and so fits any medium; `Water` and `IdealGas` have exact ones.
"""
function isentropic_enthalpy(m::AbstractMedium, p::PlainReal, h::PlainReal, p_out::PlainReal)
    p, h, p_out = promote(float(p), float(h), float(p_out))
    n = 20
    dx = log(p_out / p) / n
    slope(x, h) = exp(x) / fluid_state(m, exp(x), h).rho # dh / dlog(p)
    for i in 1:n # Runge and Kutta
        x = log(p) + (i - 1) * dx
        a = slope(x, h)
        b = slope(x + dx / 2, h + a * dx / 2)
        c = slope(x + dx / 2, h + b * dx / 2)
        h += (a + 2b + 2c + slope(x + dx, h + c * dx)) * dx / 6
    end
    return h
end

# In the equations of a model the state is a symbolic array of seven elements
# (`@noinline`: a model calls it once per volume, and a copy of its code in each place would take minutes to compile.)
@noinline fluid_state_array(m::AbstractMedium, p, h) = fluid_state(m, p, h)
@register_array_symbolic fluid_state_array(m::AbstractMedium, p, h) begin
    size = (length(fieldnames(FluidState)),)
    eltype = Float64
end
function fluid_state(m::AbstractMedium, p, h)
    s = fluid_state_array(m, p, h)
    return NamedTuple{fieldnames(FluidState)}(Tuple(s[i] for i in 1:length(fieldnames(FluidState))))
end
@register_symbolic enthalpy(m::AbstractMedium, p, T)

# The same for the boiling line: an array of thirteen elements
@noinline saturation_state_array(m::AbstractMedium, p) = SVector(Tuple(saturation_state(m, p)))
@register_array_symbolic saturation_state_array(m::AbstractMedium, p) begin
    size = (length(SATURATION),)
    eltype = Float64
end
function saturation_state(m::AbstractMedium, p)
    s = saturation_state_array(m, p)
    return NamedTuple{SATURATION}(Tuple(s[i] for i in 1:length(SATURATION)))
end
@register_symbolic saturation_pressure(m::AbstractMedium, T)
@register_symbolic entropy(m::AbstractMedium, p, h)
