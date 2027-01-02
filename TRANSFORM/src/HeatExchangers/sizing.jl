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
smaller heat capacity rate. The formula for `:none` is the approximation of the textbooks: about 1 % off where most exchangers work, but 4 % too low at
`NTU = 0.3` with equal rates, where even parallel flow transfers more.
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
    x = NTU * flattened(NTU * (1 - c))
    return x / (1 + c * x)
end
effectiveness(::ParallelFlow, NTU::PlainReal, c::PlainReal) = -expm1(-NTU * (1 + c)) / (1 + c)
function effectiveness(a::ShellPasses, NTU::PlainReal, c::PlainReal)
    one = one_shell(NTU / a.n, c)
    # The formula of the book, divided by 1 - c, which is 0 for equal rates
    x = one * sum((1 - one * c)^k * (1 - one)^(a.n - 1 - k) for k in 0:(a.n - 1))
    return x / (x + (1 - one)^a.n)
end
function one_shell(NTU, c)
    S = sqrt(1 + c^2)
    part = -expm1(-NTU * S)
    return 2part / ((1 + c) * part + S * (2 - part))
end
function effectiveness(a::CrossFlow, NTU::PlainReal, c::PlainReal)
    a.mixed === :max && return (part = -expm1(-NTU); part * flattened(c * part))
    a.mixed === :min && return -expm1(-NTU * flattened(c * NTU))
    return -expm1(-NTU * flattened(c * max(NTU, 1.0e-30)^0.78)) # the slope of NTU^0.78 at 0 is infinite
end
# (1 - exp(-x)) / x, with its value and slope at x = 0, where a formula divides by 1 - c or by c
flattened(x) = abs(plain(x)) < 1.0e-4 ? 1 - x / 2 + x^2 / 6 - x^3 / 24 : -expm1(-x) / x

# Several shells when one stream has turned around: both now pass the shells in the same order. Each shell takes its part of what is left of the difference between the streams.
struct ShellsInStep <: AbstractArrangement
    n::Int
end
effectiveness(a::ShellsInStep, NTU::PlainReal, c::PlainReal) = (1 - (1 - (1 + c) * one_shell(NTU / a.n, c))^a.n) / (1 + c)

"""
    transfer_units(arrangement, effectiveness, c)

The `NTU = UA / C_min` an exchanger needs for this [`effectiveness`](@ref): how to size it. `Inf` if no size is enough.
"""
transfer_units(::ParallelFlow, wanted::Real, c::Real) = until(wanted * (1 + c)) / (1 + c)
function transfer_units(::CounterFlow, wanted::Real, c::Real)
    wanted >= 1 && return Inf
    return c == 1 ? wanted / (1 - wanted) : log1p(wanted * (1 - c) / (1 - wanted)) / (1 - c)
end
function transfer_units(a::ShellPasses, wanted::Real, c::Real)
    wanted <= 0 && return 0.0
    # Shells in a row are like counter flow: each has an equal part of its transfer units
    one = effectiveness(CounterFlow(), transfer_units(CounterFlow(), wanted, c) / a.n, c)
    S = sqrt(1 + c^2)
    E = (2 / one - (1 + c)) / S
    return E > 1 ? a.n * log((E + 1) / (E - 1)) / S : Inf
end
function transfer_units(a::CrossFlow, wanted::Real, c::Real)
    (c == 0 || wanted >= 1) && return until(wanted)
    a.mixed === :max && return until(until(wanted * c) / c)
    a.mixed === :min && return until(c * until(wanted)) / c
    # No formula: halve the range in which the answer lies
    low, high = 0.0, 1.0
    while effectiveness(a, high, c) < wanted
        high *= 2
    end
    for _ in 1:60
        middle = (low + high) / 2
        effectiveness(a, middle, c) < wanted ? (low = middle) : (high = middle)
    end
    return high
end
until(part) = part >= 1 ? Inf : -log1p(-part) # the transfer units in which a temperature difference loses this part

"""
    log_mean(dT_1, dT_2)

The log mean of the temperature differences at the two ends: `Q_flow = UA * log_mean(dT_1, dT_2)` in counter or parallel flow. 0 if the signs differ, because the temperatures would
cross, which no exchanger can do. For a calculation by hand; an [`EffectivenessHX`](@ref) needs no outlet temperature. TRANSFORM: `LMTD`, `logMean`.
"""
function log_mean(dT_1::Real, dT_2::Real)
    dT_1 * dT_2 <= 0 && return zero(float(dT_1))
    small, large = minmax(abs(dT_1), abs(dT_2))
    x = (large - small) / small
    return sign(dT_1) * (x < 1.0e-5 ? (small + large) / 2 : (large - small) / log1p(x))
end
