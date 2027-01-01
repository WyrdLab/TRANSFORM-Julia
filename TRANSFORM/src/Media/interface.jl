export AbstractMedium, PlainReal, FluidState, fluid_state, temperature, density, enthalpy

"""
    AbstractMedium

A fluid whose state is its pressure `p` in Pa and specific enthalpy `h` in J/kg. Pressure and enthalpy, not pressure
and temperature, because they also describe a boiling fluid.

A new medium defines two functions, with `p`, `h` and `T` declared as `::PlainReal`:

- `fluid_state(m, p, h)`, which returns a [`FluidState`](@ref);
- `enthalpy(m, p, T)` in J/kg, for start values and boundaries given by temperature.

The fluid must be compressible, if only a little: `rho_p + rho_h / rho > 0`. The pressure of a volume follows from it.

Outside the range of its formulas a medium returns `NaN`. The solver then takes a smaller step, and stops when that
does not help: a stop is better than a plausible number.
"""
abstract type AbstractMedium end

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
