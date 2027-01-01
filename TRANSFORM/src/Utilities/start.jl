"""
    FixedStart(; T)
    FixedStart(; p, T)
    FixedStart(; p, h)

The run starts at this temperature in K or specific enthalpy in J/kg and, for a fluid, this pressure in Pa. Each is a number
for all volumes or an array with one value for each. Boiling water needs the enthalpy: its pressure and temperature do not
tell how much of it is steam.
"""
struct FixedStart{P, Q, H}
    p::P
    T::Q
    h::H
    FixedStart(; p = nothing, T = nothing, h = nothing) = new{map(typeof, one_start(p, T, h))...}(p, T, h)
end
function one_start(p, T, h)
    (T === nothing) == (h === nothing) && throw(ArgumentError("give a start either T or h"))
    return p, T, h
end

"""
    SteadyStart(; T)
    SteadyStart(; p, T)
    SteadyStart(; p, h)

The run starts where nothing changes. The values are only where the search for that state begins.
"""
struct SteadyStart{P, Q, H}
    p::P
    T::Q
    h::H
    SteadyStart(; p = nothing, T = nothing, h = nothing) = new{map(typeof, one_start(p, T, h))...}(p, T, h)
end

# What `System` needs for a start. `values` are the start values of the states, `balances` what is zero in a steady state.
# The balances, not the derivatives of the states: a liquid is so stiff that the rounding error of a mass balance is
# already 1e-4 Pa/s, and the search for the steady state would never meet its tolerance.
starting(::FixedStart, values, balances) = (; initial_conditions = values)
starting(::SteadyStart, values, balances) = (; guesses = values, initialization_eqs = [b ~ 0 for b in balances])
