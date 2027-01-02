"""
What components share: options that are values, quantities that may vary, and `nothing` more.
"""
module Utilities

using ModelingToolkit
using ModelingToolkit: t_nounits as t
using Symbolics: Symbolics, Num, unwrap
using SciMLBase: OverrideInit
using NonlinearSolve: NonlinearSolvePolyAlgorithm, NewtonRaphson, TrustRegion, LevenbergMarquardt, Broyden, AutoForwardDiff
using ForwardDiff: Tag

export Input, semi_linear, at, filled, Quantities, quantity!, closure_system, FixedStart, SteadyStart, newton_start, starting, start_traces, with_traces

include("start.jl")

"`x * k_plus` for `x >= 0`, else `x * k_minus`: a flow times what the upstream side holds."
semi_linear(x, k_plus, k_minus) = x * ifelse(x >= 0, k_plus, k_minus)

"Element `i` of an array, or the one value that holds for every `i`."
at(x, i) = Symbolics.symbolic_type(x) isa Symbolics.ArraySymbolic || x isa AbstractArray ? x[i] : x

"""
    filled(x, n...)

`x` as an array of the size `n`: a number is repeated, an array must fit. A vector also fits a matrix with one row. Julia and
ModelingToolkit would otherwise repeat or drop elements without a word.
"""
function filled(x, n...)
    x isa AbstractArray || return fill(x, n...)
    size(x) == n && return x
    x isa AbstractVector && n == (1, length(x)) && return reshape(x, n)
    throw(DimensionMismatch("expected a number or an array of size $n, got size $(size(x))"))
end

"""
    Input()
    Input(n)

In place of a number, for a quantity that gets its value from another component: `Valve(opening = Input(), ...)`, and then the equation `valve.opening ~ controller.y`
in the system around both. `Input(n)` is an array.
"""
struct Input
    size::Dims
    Input(n...) = new(n)
end

"Collects the parameters, variables and equations of the [`quantity!`](@ref)s of a component."
struct Quantities
    parameters::Vector{Any}
    variables::Vector{Any}
    equations::Vector{Equation}
end
Quantities() = Quantities([], [], Equation[])

"""
    quantity!(q::Quantities, name::Symbol, value)

A quantity that the user may set to a number or let vary. A number makes a parameter, which can be changed without
compiling again; an expression in `t` or in other variables makes a variable with an equation. `nothing` makes a parameter without a value, for the component around
this one to bind to its own (see `PipeWithWall`), and [`Input`](@ref) a variable without an equation. Returns the symbol.
"""
function quantity!(q::Quantities, name::Symbol, value)
    if value === nothing
        s = only(@parameters $name)
        push!(q.parameters, s)
    elseif value isa Input
        s = isempty(value.size) ? only(@variables $name(t)) : only(@variables ($name(t))[map(n -> 1:n, value.size)...])
        push!(q.variables, s)
    elseif value isa Real && !(value isa Num)
        s = only(@parameters $name = value)
        push!(q.parameters, s)
    elseif value isa AbstractVector && all(x -> x isa Real && !(x isa Num), value)
        s = only(@parameters $name[1:length(value)] = collect(Float64, value))
        push!(q.parameters, s)
    elseif value isa AbstractVector
        s = only(@variables ($name(t))[1:length(value)])
        push!(q.variables, s)
        append!(q.equations, [s[i] ~ value[i] for i in eachindex(value)])
    else
        s = only(@variables $name(t))
        push!(q.variables, s)
        push!(q.equations, s ~ value)
    end
    return s
end

"""
    closure_system(option; name)

The numbers of an option (its `Real` fields) as a small system of parameters, so that a user finds them at a path such
as `model.pipe.heat_transfer.alpha` and can change them without compiling again.
"""
function closure_system(option; name)
    pars = [only(@parameters $f = getfield(option, f)) for f in fieldnames(typeof(option)) if getfield(option, f) isa Real]
    return System(Equation[], t, [], pars; name)
end

# The concentrations start at their values also in a steady start: ModelingToolkit 11.50 fails (NaN or BoundsError) when it
# has to find them together with the rest
function with_traces(conditions, values)
    return (; conditions..., initial_conditions = [get(conditions, :initial_conditions, Any[]); Any[values...]])
end

end
