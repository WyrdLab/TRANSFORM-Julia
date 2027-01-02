export IdealGas, HeliumXenon

"""
    IdealGas(; M, cp, mu, lambda, T_ref = 298.15)

An ideal gas with the molar mass `M` in kg/mol and a constant heat capacity. Viscosity and conductivity are numbers or functions of the temperature in K.
`h = 0` at `T_ref`. The default is helium at 900 K. For a real gas see [`CoolPropFluid`](@ref).
"""
struct IdealGas{F, G} <: AbstractMedium
    M::Float64
    cp::Float64
    mu::F
    lambda::G
    T_ref::Float64
end
IdealGas(; M = 4.002602e-3, cp = 5193.0, mu = 4.3e-5, lambda = 0.34, T_ref = 298.15) = IdealGas(Float64(M), Float64(cp), mu, lambda, Float64(T_ref))
const R_GAS = 8.31446261815324
gas_constant(m::IdealGas) = R_GAS / m.M # J/(kg K)

enthalpy(m::IdealGas, p::PlainReal, T::PlainReal) = m.cp * (T - m.T_ref)
function fluid_state(m::IdealGas, p::PlainReal, h::PlainReal)
    T = m.T_ref + h / m.cp
    (plain(T) > 0 && plain(p) > 0) || return FluidState(ntuple(_ -> oftype(float(p * h), NaN), 7)...)
    rho = p / (gas_constant(m) * T)
    return FluidState(promote(T, rho, rho / p, -rho / (m.cp * T), m.cp, at_temperature(m.mu, T), at_temperature(m.lambda, T))...)
end
at_temperature(f, T) = f isa Real ? oftype(T, f) : f(T)
entropy(m::IdealGas, p::PlainReal, h::PlainReal) = m.cp * log(1 + h / (m.cp * m.T_ref)) - gas_constant(m) * log(p / 101325) # 0 at T_ref and 1 atm
function isentropic_enthalpy(m::IdealGas, p::PlainReal, h::PlainReal, p_out::PlainReal)
    T = m.T_ref + h / m.cp
    (plain(T) > 0 && plain(p) > 0 && plain(p_out) > 0) || return oftype(float(p * h * p_out), NaN)
    return h + m.cp * T * ((p_out / p)^(gas_constant(m) / m.cp) - 1)
end

"""
    HeliumXenon(x_He)

Helium and xenon as an [`IdealGas`](@ref), with the mole fraction `x_He` of helium; 300 to 1300 K and low pressure. Conductivity and viscosity from kinetic theory.
TRANSFORM: `Media.IdealGases.MixtureGases.HeXe`, and there `thermalConductivity_HeXe`; it takes mass fractions, and its viscosity is that of Modelica.Media.
"""
function HeliumXenon(x_He)
    M, sigma, depth = (4.0026, 131.293), (2.576, 4.055), (10.22, 229.0)
    x = (x_He, 1 - x_He)
    M_x = sum(x .* M)
    # Helium, a pair of both, xenon
    Ms, sigmas, depths = (M[1], 2 * M[1] * M[2] / sum(M), M[2]), (sigma[1], sum(sigma) / 2, sigma[2]), (depth[1], sqrt(prod(depth)), depth[2])
    ys = (x[1]^2, 2 * x[1] * x[2], x[2]^2)
    B, c1, c2 = 1.095, sum(M)^2 / (4 * prod(M)), (M[1] - M[2])^2 / prod(M)
    c3 = (12 / 5 * B + 1) / 12
    collisions(T) = (1.16145 * T^-0.14874 + 0.52487 * exp(-0.7732 * T) + 2.16178 * exp(-2.43787 * T))
    A(T) = 1.0805 + 0.0126 * log(T / depths[2])
    function lambda(T)
        l = map((M, s, d) -> 0.083224 * sqrt(T / M) / (s^2 * collisions(T / d)), Ms, sigmas, depths)
        a = 4 / 15 * A(T)
        U = (a - c3 * M[1] / M[2] + c2 / 2, a * c1 * l[2]^2 / (l[1] * l[3]) - c3 - 5 / (32 * A(T)) * (12 / 5 * B - 5) * c2, a - c3 * M[2] / M[1] + c2 / 2)
        Z = ys[1] * U[1] + ys[2] * (a * (c1 * (l[2] / l[1] + l[2] / l[3]) - 1) - c3) + ys[3] * U[3]
        third_order = 1.00735 - 0.0823 * x_He + 0.1128 * x_He / (x_He + 0.2876)
        return third_order * (1 + Z) / sum(ys .* (1 .+ U) ./ l)
    end
    function mu(T)
        m = map((M, s, d) -> 2.6693e-6 * sqrt(M * T) / (s^2 * collisions(T / d)), Ms, sigmas, depths)
        a = 3 / 5 * A(T)
        Y = a * (ys[1] / m[1] * M[1] / M[2] + ys[2] * c1 * m[2] / (m[1] * m[3]) + ys[3] / m[3] * M[2] / M[1])
        Z = a * (ys[1] * M[1] / M[2] + ys[2] * (c1 * (m[2] / m[1] + m[2] / m[3]) - 1) + ys[3] * M[2] / M[1])
        return (1 + Z) / (sum(ys ./ m) + Y)
    end
    return IdealGas(; M = M_x / 1000, cp = 2.5 * R_GAS / M_x * 1000, mu, lambda)
end
