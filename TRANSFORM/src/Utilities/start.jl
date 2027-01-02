"""
    FixedStart(; T)
    FixedStart(; p, T, C = 0)
    FixedStart(; p, h, C = 0)

The run starts at this temperature in K or specific enthalpy in J/kg and, for a fluid, this pressure in Pa. Each is a number
for all volumes or an array with one value for each. Boiling water needs the enthalpy: its pressure and temperature do not
tell how much of it is steam.

`C` are the concentrations of a medium with traces: a number for all, an array with one for each substance, or a matrix with a
row for each volume.
"""
struct FixedStart{P, Q, H, R}
    p::P
    T::Q
    h::H
    C::R
    FixedStart(; p = nothing, T = nothing, h = nothing, C = 0) = new{map(typeof, one_start(p, T, h, C))...}(p, T, h, C)
end
function one_start(p, T, h, C)
    (T === nothing) == (h === nothing) && throw(ArgumentError("give a start either T or h"))
    return p, T, h, C
end

"""
    SteadyStart(; T)
    SteadyStart(; p, T, C = 0)
    SteadyStart(; p, h, C = 0)

The run starts where nothing changes. The values are only where the search for that state begins, except the concentrations `C`
of a medium with traces: those are where the run starts.
"""
struct SteadyStart{P, Q, H, R}
    p::P
    T::Q
    h::H
    C::R
    SteadyStart(; p = nothing, T = nothing, h = nothing, C = 0) = new{map(typeof, one_start(p, T, h, C))...}(p, T, h, C)
end

# What `System` needs for a start. `values` are the start values of the states, `balances` what is zero in a steady state.
# The balances, not the derivatives of the states: a liquid is so stiff that the rounding error of a mass balance is
# already 1e-4 Pa/s, and the search for the steady state would never meet its tolerance.
starting(::FixedStart, values, balances) = (; initial_conditions = values)
starting(::SteadyStart, values, balances) = (; guesses = values, initialization_eqs = [b ~ 0 for b in balances])

# One row for each volume, one column for each substance
start_traces(C, n, traces) = C isa AbstractVector && length(C) == length(traces) ? [C[k] for i in 1:n, k in traces] : C

# Seen in a test on GitHub's machines, for an exchanger with one volume; here Broyden's method got there in 118 steps. It comes last, for a start where the others get stuck in a dip, see test/sensors.jl
"""
    newton_start()

For models with a [`SteadyStart`](@ref): `solve(problem, FBDF(); initializealg = newton_start())` searches for the start with Newton's method first. Without it two rougher methods have their turn before. Of those one may
stop the run with a `SingularException`, and whether it does depends on the last digits that the processor computes.
"""
function newton_start()
    autodiff = AutoForwardDiff(; tag = Tag(newton_start, Float64)) # a tag that ForwardDiff can order: `solve_rising` takes derivatives inside of these
    return OverrideInit(; nlsolve = NonlinearSolvePolyAlgorithm((NewtonRaphson(; autodiff), TrustRegion(; autodiff), LevenbergMarquardt(; autodiff), Broyden())))
end
