export CounterFlow, ParallelFlow, ShellPasses, CrossFlow, effectiveness, transfer_units, log_mean

"""
    AbstractArrangement

How the two streams of an exchanger pass each other: [`CounterFlow`](@ref), [`ParallelFlow`](@ref), [`ShellPasses`](@ref) or [`CrossFlow`](@ref). Formulas: Incropera and DeWitt,
Fundamentals of Heat and Mass Transfer, 6th edition, tables 11.3 and 11.4.
"""
abstract type AbstractArrangement end

"Both streams along the same wall, against each other."
struct CounterFlow <: AbstractArrangement end

"Both streams along the same wall, in the same direction."
struct ParallelFlow <: AbstractArrangement end

"    ShellPasses(n = 1)\n\n`n` shells in a row, in counter flow with each other, each with an even number of tube passes."
struct ShellPasses <: AbstractArrangement
    n::Int
    ShellPasses(n = 1) = new(n)
end

"""
    CrossFlow(; mixed = :none)

The streams cross once. `mixed` is the stream that is mixed across its way, for example around bare tubes: `:none`, or `:max` or `:min` for that with the larger or the
smaller heat capacity rate. The formula for `:none` is an approximation, within about 1 %.
"""
struct CrossFlow <: AbstractArrangement
    mixed::Symbol
    function CrossFlow(; mixed = :none)
        mixed in (:none, :max, :min) || throw(ArgumentError("mixed is :none, :max or :min"))
        return new(mixed)
    end
end

"""
    effectiveness(arrangement, NTU, c)

The heat an exchanger transfers, over the most that any could between the same inlets, `C_min * (T_hot_in - T_cold_in)`. `NTU = UA / C_min`, and `c = C_min / C_max`, from 0 (one fluid boils
or condenses) to 1. `C` is the flow times the heat capacity of a stream. [`transfer_units`](@ref) is the inverse. TRANSFORM: `EffectivenessNTU_Relations`.
"""
function effectiveness(::CounterFlow, NTU::PlainReal, c::PlainReal)
    plain(c) > 1 - 1.0e-6 && return NTU / (1 + NTU)
    part = -expm1(-NTU * (1 - c))
    return part / (1 - c + c * part)
end
effectiveness(::ParallelFlow, NTU::PlainReal, c::PlainReal) = -expm1(-NTU * (1 + c)) / (1 + c)
function effectiveness(a::ShellPasses, NTU::PlainReal, c::PlainReal)
    S, part = sqrt(1 + c^2), -expm1(-NTU / a.n * sqrt(1 + c^2))
    one = 2part / ((1 + c) * part + S * (2 - part)) # of one shell
    plain(c) > 1 - 1.0e-6 && return a.n * one / (1 + (a.n - 1) * one)
    p, q = (1 - one * c)^a.n, (1 - one)^a.n
    return (p - q) / (p - c * q)
end
function effectiveness(a::CrossFlow, NTU::PlainReal, c::PlainReal)
    c, NTU = max(c, 1.0e-6), max(NTU, 1.0e-12) # the limit for c = 0; the slope of NTU^0.22 at 0 is infinite
    a.mixed === :max && return -expm1(c * expm1(-NTU)) / c
    a.mixed === :min && return -expm1(expm1(-c * NTU) / c)
    return -expm1(NTU^0.22 * expm1(-c * NTU^0.78) / c)
end

"""
    transfer_units(arrangement, effectiveness, c)

The `NTU = UA / C_min` an exchanger needs for this [`effectiveness`](@ref): how to size it. `Inf` if no size is enough.
"""
function transfer_units(arrangement::AbstractArrangement, wanted::Real, c::Real)
    low, high = 0.0, 1.0
    while effectiveness(arrangement, high, c) < wanted
        high *= 2
        high > 1.0e6 && return Inf
    end
    while high - low > 1.0e-14 * high
        middle = (low + high) / 2
        middle in (low, high) && break
        effectiveness(arrangement, middle, c) < wanted ? (low = middle) : (high = middle)
    end
    return (low + high) / 2
end

"""
    log_mean(dT_1, dT_2)

The log mean of the temperature differences at the two ends: `Q_flow = UA * log_mean(dT_1, dT_2)` in counter or parallel flow. 0 if the signs differ, because the temperatures would
cross, which no exchanger can do. For a calculation by hand; in a model use an [`EffectivenessHX`](@ref), which needs no outlet temperature. TRANSFORM: `LMTD`, `logMean`.
"""
function log_mean(dT_1::Real, dT_2::Real)
    dT_1 * dT_2 <= 0 && return zero(float(dT_1))
    x = (dT_1 - dT_2) / dT_2
    return abs(x) < 1.0e-5 ? (dT_1 + dT_2) / 2 : (dT_1 - dT_2) / log1p(x)
end
