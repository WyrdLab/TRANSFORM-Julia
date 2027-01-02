export WithTraces, trace_sizes, trace_names

"""
    WithTraces(medium; names...)

The fluid `medium` that carries traces of other substances along, such as `WithTraces(Water(); boron = 1e-3, tritium = 1e-12)`.
They move with the fluid and have no effect on its properties. Each number is the usual size of the concentration, for the
solver, whose absolute tolerance is a part of it. Give a smaller one to follow what is left of a substance that fades away.

Concentrations are an amount per kg of fluid, in the unit you like: kg, mol, atoms or Bq. Components take them as `C`, a
number for all substances or an array with one for each, in the order given here. In Modelica these are the `extraPropertiesNames`
and `C_nominal` of a medium.
"""
struct WithTraces{M <: AbstractMedium} <: AbstractMedium
    medium::M
    sizes::NamedTuple
    function WithTraces(medium::AbstractMedium; sizes...)
        isempty(sizes) && throw(ArgumentError("name at least one substance, with the usual size of its concentration"))
        all(>(0), values(sizes)) || throw(ArgumentError("the usual size of a concentration must be positive"))
        return new{typeof(medium)}(medium, map(float, values(sizes)))
    end
end

"The usual size of the concentration of each trace substance of a medium; empty for a medium without them."
trace_sizes(::AbstractMedium) = Float64[]
trace_sizes(m::WithTraces) = collect(Float64, m.sizes)
"Their names."
trace_names(::AbstractMedium) = ()
trace_names(m::WithTraces) = keys(m.sizes)

fluid_state(m::WithTraces, p::PlainReal, h::PlainReal) = fluid_state(m.medium, p, h)
enthalpy(m::WithTraces, p::PlainReal, T::PlainReal) = enthalpy(m.medium, p, T)
entropy(m::WithTraces, p::PlainReal, h::PlainReal) = entropy(m.medium, p, h)
isentropic_enthalpy(m::WithTraces, p::PlainReal, h::PlainReal, p_out::PlainReal) = isentropic_enthalpy(m.medium, p, h, p_out)
saturation_state(m::WithTraces, p::PlainReal) = saturation_state(m.medium, p)
saturation_pressure(m::WithTraces, T::PlainReal) = saturation_pressure(m.medium, T)
highest_boiling_pressure(m::WithTraces) = highest_boiling_pressure(m.medium)
