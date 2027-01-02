export IdealGas

"""
    IdealGas(; M, cp, mu, lambda, T_ref = 298.15)

An ideal gas with the molar mass `M` in kg/mol and constant heat capacity, viscosity and conductivity. `h = 0` at `T_ref`.
The default is helium at 900 K.
"""
Base.@kwdef struct IdealGas <: AbstractMedium
    M::Float64 = 4.002602e-3
    cp::Float64 = 5193.0
    mu::Float64 = 4.3e-5
    lambda::Float64 = 0.34
    T_ref::Float64 = 298.15
end
const R_GAS = 8.31446261815324
gas_constant(m::IdealGas) = R_GAS / m.M # J/(kg K)

enthalpy(m::IdealGas, p::PlainReal, T::PlainReal) = m.cp * (T - m.T_ref)
function fluid_state(m::IdealGas, p::PlainReal, h::PlainReal)
    T = m.T_ref + h / m.cp
    (plain(T) > 0 && plain(p) > 0) || return FluidState(ntuple(_ -> oftype(float(p * h), NaN), 7)...)
    rho = p / (gas_constant(m) * T)
    return FluidState(promote(T, rho, rho / p, -rho / (m.cp * T), m.cp, m.mu, m.lambda)...)
end
function isentropic_enthalpy(m::IdealGas, p::PlainReal, h::PlainReal, p_out::PlainReal)
    T = m.T_ref + h / m.cp
    (plain(T) > 0 && plain(p) > 0 && plain(p_out) > 0) || return oftype(float(p * h * p_out), NaN)
    return h + m.cp * T * ((p_out / p)^(gas_constant(m) / m.cp) - 1)
end
