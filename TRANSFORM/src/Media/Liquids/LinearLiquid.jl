export LinearLiquid

"""
    LinearLiquid(; rho_ref, cp, mu, lambda, beta_T = 0, kappa_T, p_ref = 1e5, T_ref = 293.15)

A liquid with constant heat capacity, viscosity and conductivity, and a density linear in pressure and temperature.
`h = 0` at `T_ref`, at every pressure. The default is water near room temperature. Use it for a hand calculation or a
first try.
"""
Base.@kwdef struct LinearLiquid <: AbstractMedium
    rho_ref::Float64 = 998.2
    cp::Float64 = 4184.0
    mu::Float64 = 1.0e-3
    lambda::Float64 = 0.6
    beta_T::Float64 = 0.0
    kappa_T::Float64 = 4.6e-10
    p_ref::Float64 = 1.0e5
    T_ref::Float64 = 293.15
    function LinearLiquid(rho_ref, cp, mu, lambda, beta_T, kappa_T, p_ref, T_ref)
        # Else the density of a volume does not tell its pressure, and the equation for it divides by zero or has the wrong sign
        kappa_T > beta_T / (rho_ref * cp) || throw(ArgumentError("kappa_T must be larger than beta_T / (rho_ref * cp)"))
        return new(rho_ref, cp, mu, lambda, beta_T, kappa_T, p_ref, T_ref)
    end
end

enthalpy(m::LinearLiquid, p::PlainReal, T::PlainReal) = m.cp * (T - m.T_ref)

function fluid_state(m::LinearLiquid, p::PlainReal, h::PlainReal)
    rho = m.rho_ref * (1 + m.kappa_T * (p - m.p_ref) - m.beta_T * h / m.cp)
    return FluidState(promote(m.T_ref + h / m.cp, rho, m.rho_ref * m.kappa_T, -m.rho_ref * m.beta_T / m.cp, m.cp, m.mu, m.lambda)...)
end
