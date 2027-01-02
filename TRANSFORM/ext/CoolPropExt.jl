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
locked(f) = lock(f, LOCK)
# CoolProp refuses what it cannot calculate; a medium returns NaN
tried(f, otherwise) = locked() do
    try
        f()
    catch e
        e isa InterruptException && rethrow()
        otherwise
    end
end
maybe(s, key) = tried(() -> out(s, key), NaN) # some fluids have no formula for viscosity or conductivity

# Below the pressure of the triple point there is only gas. CoolProp has to be told, also below the temperature of the triple point
function update(f, m, use, p)
    s = state(m, use)
    gas = p < out(s, "P_TRIPLE")
    gas && AbstractState_specify_phase(s, "phase_gas")
    try
        f(s)
    finally
        gas && AbstractState_unspecify_phase(s)
    end
    return s
end

at_enthalpy(m, p, h) = update(m, :one, p) do s
    p < out(s, "P_TRIPLE") || return AbstractState_update(s, "HmassP_INPUTS", h, p)
    # Newton steps for the temperature: with an enthalpy CoolProp does not go below the temperature of the triple point
    T = out(s, "T_TRIPLE")
    for _ in 1:50
        AbstractState_update(s, "PT_INPUTS", p, T)
        dT = (h - out(s, "H")) / out(s, "C")
        abs(dT) < 1.0e-9 * T && return
        T = clamp(T + dT, 0.8T, 1.5 * out(s, "T_MAX"))
    end
    throw(ArgumentError("no temperature with this enthalpy"))
end

const NOTHING = FluidState(ntuple(_ -> NaN, 7)...)
Media.fluid_state(m::CoolPropFluid, p::AbstractFloat, h::AbstractFloat) = tried(NOTHING) do
    (isfinite(p) && isfinite(h) && p > 0) || return NOTHING
    s = at_enthalpy(m, p, h)
    critical = out(s, "P_CRITICAL")
    x = out(s, "P_TRIPLE") <= p < critical ? out(s, "Q") : -1.0
    if !(0 < x < 1)
        abs(p / critical - 1) < 0.01 && near_critical(s, p, h)
        T, rho = out(s, "T"), out(s, "D")
        # From expansion and compressibility: `AbstractState_first_partial_deriv` of CoolProp.jl 0.2.2 stops, it uses a variable that it does not have
        cp, beta = out(s, "C"), out(s, "isobaric_expansion_coefficient")
        rho_p = rho * out(s, "isothermal_compressibility") + beta * (1 - beta * T) / cp
        return FluidState(T, rho, rho_p, -rho * beta / cp, cp, viscosity(m, s), conductivity(m, s))
    end
    # The mixture, as for `Water`
    T, rho = out(s, "T"), out(s, "D")
    (; h, v, h_p, v_p, mu, T_sat) = edges(m, p)
    T_sat[2] - T_sat[1] < 1.0e-6 * T || return NOTHING # air and other mixtures do not boil at one temperature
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
        (out(s, "H"), 1 / rho, along("H"), -along("D") / rho^2, viscosity(m, s), out(s, "T"))
    end
    (h, v, h_p, v_p, mu, T_sat) = zip(sides...)
    return (; h, v, h_p, v_p, mu, T_sat)
end
# Next to the critical point CoolProp returns a density and temperature that are up to 0.5 % off the pressure and enthalpy asked for. Newton steps with its equation of state
function near_critical(s, p, h)
    rho, T = first_guess = out(s, "D"), out(s, "T")
    for _ in 1:50
        AbstractState_update(s, "DmassT_INPUTS", rho, T)
        dp, dh = p - out(s, "P"), h - out(s, "H")
        abs(dp) < 1.0e-9 * p && abs(dh) < 1.0e-9 * abs(h) + 1.0e-6 && return
        p_rho = 1 / (rho * out(s, "isothermal_compressibility"))
        p_T = out(s, "isobaric_expansion_coefficient") * rho * p_rho
        h_rho, h_T = p_rho / rho - T * p_T / rho^2, out(s, "O") + p_T / rho
        det = p_rho * h_T - p_T * h_rho
        d_rho, d_T = (dp * h_T - p_T * dh) / det, (p_rho * dh - h_rho * dp) / det
        part = min(1, 0.1rho / abs(d_rho), 0.01T / abs(d_T))
        rho, T = rho + part * d_rho, T + part * d_T
    end
    return AbstractState_update(s, "DmassT_INPUTS", first_guess...)
end

# Two corrections for helium, as in TRANSFORM's `make_fluid_tables.py`; with them the values are those of the NIST Chemistry WebBook
function viscosity(m, s)
    mu, T = maybe(s, "V"), out(s, "T")
    (m.name == "Helium" && 100 < T < 110) || return mu
    # The formula of Arp, McCarty and Friend (NIST Technical Note 1334) passes from low to high temperatures here, where CoolProp jumps by 2 % at 100 K
    x = log(T)
    low = exp(-0.135311743 / x + 1.00347841 + 1.20654649 * x - 0.149564551 * x^2 + 0.012520841 * x^3)
    high = 196 * T^0.71938 * exp(12.451 / T - 295.67 / T^2 - 4.1249)
    return mu + (low - high) * 1.0e-7 * (110 - T) / 10
end
function conductivity(m, s)
    m.name == "Helium" || return maybe(s, "L")
    # Hands and Arp, Cryogenics 21, 1981, 697. Near the critical point CoolProp has other exponents and up to 100 times the value, or none
    T, d, x0, E1, E2, b, g = out(s, "T"), out(s, "D"), 0.392, 2.8461, 0.27156, 0.3554, 1.1743
    dT, dd = abs(1 - T / 5.18992), max(abs(1 - d / 69.158), 1.0e-6)
    w = (dT / 0.2)^2 + (dd / 0.25)^2
    w >= 1 && return maybe(s, "L")
    x = dT / dd^(1 / b)
    z = 1 + x / x0
    q = 1 + E2 * z^(2b)
    h = E1 * z * q^((g - 1) / 2b)
    dh = E1 / x0 * q^((g - 1) / 2b) * (1 + (g - 1) * E2 * z^(2b) / q)
    kappa = out(s, "isothermal_compressibility")
    k = w * kappa + (1 - w) / (dd^(4.304 - 1) * (4.304 * h - x / b * dh) * (d / 69.158)^2 * 2.2746e5)
    c = cbrt(T)
    dilute = 2.7870034e-3 * T^0.7034007057 * exp(evalpoly(1 / T, (0.0, 3.739232544, -26.20316969, 59.82252246, -49.26397634)))
    dense = (1.86297053e-4 - 7.275964435e-7 * T - 1.427549651e-4 * c + 3.290833592e-5 * c^2) * d +
        (-5.213335363e-8 + 4.492659933e-8 * c - 5.924416513e-9 * c^2) * d^3 +
        (7.087321137e-6 - 6.013335678e-6 * c + 8.067145814e-7 * c^2 + 3.995125013e-7 / T) * d^2 * log(d / 68)
    p_T = out(s, "isobaric_expansion_coefficient") / kappa
    critical = 3.4685233e-17 * 3.726229668 * sqrt(k) * T^2 / (d * viscosity(m, s)) * p_T^2
    return dilute + dense + critical * exp(-18.66 * dT^2 - 4.25 * dd^4)
end

# Derivatives for the solver's Newton steps: the value `y` and its slope by each of `x`, for a dual number of the first order
chain(y, slopes, x) = y + sum(slopes .* (x .- plain.(x)))
dual(x...) = any(a -> a isa ForwardDiff.Dual, x)
# By small differences, to the side where there is the same phase
function with_slopes(f, x::Real...)
    at = float.(plain.(x))
    y = Tuple(f(at...))
    same(other) = all(isnan.(other) .== isnan.(y))
    slopes = map(eachindex(x)) do i
        step = max(abs(at[i]), 1.0e3) * 1.0e-6
        moved(d) = Tuple(f(ntuple(k -> at[k] + (k == i) * d, length(at))...))
        up = moved(step)
        same(up) && return (up .- y) ./ step
        down = moved(-step)
        return same(down) ? (y .- down) ./ step : map(zero, y)
    end
    return ntuple(k -> chain(y[k], getindex.(slopes, k), x), length(y))
end
Media.fluid_state(m::CoolPropFluid, p::PlainReal, h::PlainReal) = dual(p, h) ? FluidState(with_slopes((p, h) -> fluid_state(m, p, h), p, h)...) : fluid_state(m, float(p), float(h))

# The value and its slopes, or the value alone
function single(f, x...)
    y, slopes... = tried(() -> f(float.(plain.(x))...), ntuple(_ -> NaN, length(x) + 1))
    return dual(x...) ? chain(y, slopes, x) : y
end
Media.enthalpy(m::CoolPropFluid, p::PlainReal, T::PlainReal) = single(p, T) do p, T
    T <= 1.5 * out(state(m, :one), "T_MAX") || return (NaN, NaN, NaN)
    values(s) = (out(s, "H"), (1 - T * out(s, "isobaric_expansion_coefficient")) / out(s, "D"), out(s, "C"))
    s = try
        update(s -> AbstractState_update(s, "PT_INPUTS", p, T), m, :one, p)
    catch # so near to the boiling temperature that CoolProp cannot tell the phase. Liquid at this temperature, as `Water`
        s = state(m, :one)
        AbstractState_update(s, "PQ_INPUTS", p, 0.0)
        T_sat = out(s, "T")
        abs(T - T_sat) < 1.0e-4 * T || rethrow()
        T > T_sat && AbstractState_update(s, "PQ_INPUTS", p, 1.0)
        s
    end
    return values(s)
end
Media.isentropic_enthalpy(m::CoolPropFluid, p::PlainReal, h::PlainReal, p_out::PlainReal) = single(p, h, p_out) do p, h, p_out
    s = at_enthalpy(m, p, h)
    T, v, entropy = out(s, "T"), 1 / out(s, "D"), out(s, "S")
    update(s -> AbstractState_update(s, "PSmass_INPUTS", p_out, entropy), m, :one, p_out)
    T_out = out(s, "T")
    return (out(s, "H"), -v * T_out / T, T_out / T, 1 / out(s, "D")) # from dh = T ds + v dp
end
Media.saturation_pressure(m::CoolPropFluid, T::PlainReal) = single(T) do T
    s = state(m, :liquid)
    T >= out(s, "T_CRITICAL") && return (out(s, "P_CRITICAL"), 0.0)
    AbstractState_update(s, "QT_INPUTS", 0.0, T)
    return (out(s, "P"), AbstractState_first_saturation_deriv(s, index("P"), index("T")))
end
Media.highest_boiling_pressure(m::CoolPropFluid) = locked(() -> (1 - 1.0e-6) * out(state(m, :one), "P_CRITICAL"))
function Media.saturation_state(m::CoolPropFluid, p::PlainReal)
    dual(p) && return NamedTuple{SATURATION}(with_slopes(p -> values(saturation_state(m, p)), p))
    return tried(no_saturation(p)) do
        l, v = state(m, :liquid), state(m, :steam)
        out(l, "P_TRIPLE") <= p <= highest_boiling_pressure(m) || return no_saturation(p)
        AbstractState_update(l, "PQ_INPUTS", p, 0.0)
        AbstractState_update(v, "PQ_INPUTS", p, 1.0)
        pair(key) = (maybe(l, key), maybe(v, key))
        return NamedTuple{SATURATION}(
            (
                out(l, "T"), maybe(l, "I"), out(l, "P_CRITICAL"), pair("H")..., pair("D")..., pair("C")...,
                viscosity(m, l), viscosity(m, v), conductivity(m, l), conductivity(m, v),
            )
        )
    end
end

end
