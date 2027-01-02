module CoolPropExt

using TRANSFORM.Media, CoolProp
using TRANSFORM.Media: plain, no_saturation, SATURATION, ForwardDiff

# CoolProp keeps the last state of a fluid under a number. One for each fluid and use; the lock is for solvers in parallel threads
const STATES = Dict{Tuple{String, Symbol}, Clong}()
const LOCK = ReentrantLock()
state(m, use) = get!(() -> AbstractState_factory("HEOS", m.name), STATES, (m.name, use))
const INDEX = Dict{String, Clong}()
index(key) = get!(() -> get_param_index(key), INDEX, key)
out(s, key) = AbstractState_keyed_output(s, index(key))
# CoolProp refuses what it cannot calculate; a medium returns NaN
function tried(f, otherwise)
    lock(LOCK)
    try
        return f()
    catch e
        e isa InterruptException && rethrow()
        return otherwise
    finally
        unlock(LOCK)
    end
end
maybe(s, key) = tried(() -> out(s, key), NaN) # some fluids have no formula for viscosity or conductivity

const NOTHING = FluidState(ntuple(_ -> NaN, 7)...)
Media.fluid_state(m::CoolPropFluid, p::AbstractFloat, h::AbstractFloat) = tried(NOTHING) do
    (isfinite(p) && isfinite(h) && p > 0) || return NOTHING
    s = state(m, :one)
    AbstractState_update(s, "HmassP_INPUTS", h, p)
    T, rho, x = out(s, "T"), out(s, "D"), p < out(s, "P_CRITICAL") ? out(s, "Q") : -1.0
    if !(0 < x < 1)
        # From expansion and compressibility: `AbstractState_first_partial_deriv` of CoolProp.jl 0.2.2 stops, it uses a variable that it does not have
        cp, beta = out(s, "C"), out(s, "isobaric_expansion_coefficient")
        rho_p = rho * out(s, "isothermal_compressibility") + beta * (1 - beta * T) / cp
        return FluidState(T, rho, rho_p, -rho * beta / cp, cp, maybe(s, "V"), maybe(s, "L"))
    end
    # The mixture, as for `Water`
    (; h, v, h_p, v_p, mu) = edges(m, p)
    dh, dv = h[2] - h[1], v[2] - v[1]
    part(a) = (1 - x) * a[1] + x * a[2]
    x_p = -part(h_p) / dh
    return FluidState(T, rho, -rho^2 * (part(v_p) + x_p * dv), -rho^2 * dv / dh, NaN, 1 / ((1 - x) / mu[1] + x / mu[2]), NaN)
end
function edges(m, p)
    sides = map((:liquid => 0.0, :steam => 1.0)) do (use, Q)
        s = state(m, use)
        AbstractState_update(s, "PQ_INPUTS", p, Q)
        along(of) = AbstractState_first_saturation_deriv(s, index(of), index("P"))
        rho = out(s, "D")
        (out(s, "H"), 1 / rho, along("H"), -along("D") / rho^2, maybe(s, "V"))
    end
    (h, v, h_p, v_p, mu) = zip(sides...)
    return (; h, v, h_p, v_p, mu)
end

# For the slopes of the solver's Newton steps small differences are enough
function with_slopes(f, x::Real...)
    y = f(plain.(float.(x))...)
    dual = first(a for a in x if a isa ForwardDiff.Dual)
    steps = map(x -> max(abs(plain(x)), 1.0e3) * 1.0e-6, x)
    changes = map(eachindex(x)) do i
        moved = f(ntuple(k -> float(plain(x[k])) + (k == i) * steps[i], length(x))...)
        map((a, b) -> isfinite(a - b) ? (a - b) / steps[i] : 0.0, Tuple(moved), Tuple(y))
    end
    x = map(a -> convert(typeof(dual), a), x)
    return map((v, k) -> v + sum(changes[i][k] * (x[i] - plain(x[i])) for i in eachindex(x)), Tuple(y), ntuple(identity, length(Tuple(y))))
end
Media.fluid_state(m::CoolPropFluid, p::PlainReal, h::PlainReal) = some_dual(p, h) ? FluidState(with_slopes((p, h) -> fluid_state(m, p, h), p, h)...) : fluid_state(m, float(p), float(h))
some_dual(x...) = any(a -> a isa ForwardDiff.Dual, x)

function single(f, x...)
    some_dual(x...) && return only(with_slopes((x...) -> (f(x...),), x...))
    return tried(() -> f(float.(x)...), NaN)
end
Media.enthalpy(m::CoolPropFluid, p::PlainReal, T::PlainReal) = single(p, T) do p, T
    s = state(m, :one)
    AbstractState_update(s, "PT_INPUTS", p, T)
    out(s, "H")
end
Media.isentropic_enthalpy(m::CoolPropFluid, p::PlainReal, h::PlainReal, p_out::PlainReal) = single(p, h, p_out) do p, h, p_out
    s = state(m, :one)
    AbstractState_update(s, "HmassP_INPUTS", h, p)
    AbstractState_update(s, "PSmass_INPUTS", p_out, out(s, "S"))
    out(s, "H")
end
Media.saturation_pressure(m::CoolPropFluid, T::PlainReal) = single(T) do T
    s = state(m, :liquid)
    T >= out(s, "T_CRITICAL") && return out(s, "P_CRITICAL")
    AbstractState_update(s, "QT_INPUTS", 0.0, T)
    out(s, "P")
end
Media.highest_boiling_pressure(m::CoolPropFluid) = 0.999 * out(state(m, :one), "P_CRITICAL")
function Media.saturation_state(m::CoolPropFluid, p::PlainReal)
    p isa ForwardDiff.Dual && return NamedTuple{SATURATION}(with_slopes(p -> values(saturation_state(m, p)), p))
    return tried(no_saturation(p)) do
        0 < p <= highest_boiling_pressure(m) || return no_saturation(p)
        l, v = state(m, :liquid), state(m, :steam)
        AbstractState_update(l, "PQ_INPUTS", p, 0.0)
        AbstractState_update(v, "PQ_INPUTS", p, 1.0)
        pair(key) = (maybe(l, key), maybe(v, key))
        return NamedTuple{SATURATION}((out(l, "T"), maybe(l, "I"), out(l, "P_CRITICAL"), pair("H")..., pair("D")..., pair("C")..., pair("V")..., pair("L")...))
    end
end

end
