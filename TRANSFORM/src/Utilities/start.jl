"""
    FixedStart(; T)
    FixedStart(; p, T)

The run starts at this temperature in K and, for a fluid, this pressure in Pa. Each is a number for all volumes or an array
with one value for each.
"""
Base.@kwdef struct FixedStart{P, Q}
    p::P = nothing
    T::Q
end

"""
    SteadyStart(; T)
    SteadyStart(; p, T)

The run starts where nothing changes. `T` and `p` are only where the search for that state begins.
"""
Base.@kwdef struct SteadyStart{P, Q}
    p::P = nothing
    T::Q
end

# What `System` needs for a start. `values` are the start values of the states, `balances` what is zero in a steady state.
# The balances, not the derivatives of the states: a liquid is so stiff that the rounding error of a mass balance is
# already 1e-4 Pa/s, and the search for the steady state would never meet its tolerance.
starting(::FixedStart, values, balances) = (; initial_conditions = values)
starting(::SteadyStart, values, balances) = (; guesses = values, initialization_eqs = [b ~ 0 for b in balances])
