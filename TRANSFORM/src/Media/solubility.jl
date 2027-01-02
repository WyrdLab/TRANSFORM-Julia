export Arrhenius, DIFFUSION, SIEVERTS, HENRY

"""
    Arrhenius(A, E; beta = 1)

The function `T -> A * exp(-(E / (R * T))^beta)` with the temperature in K and the energy `E` in J/mol. TRANSFORM: `ArrheniusEquation`.
For other laws write a function of your own, such as `T -> 6.5e-26 * T^5.7`.
"""
struct Arrhenius <: Function
    A::Float64
    E::Float64
    beta::Float64
    Arrhenius(A, E; beta = 1) = new(A, E, beta)
end
(a::Arrhenius)(T) = a.beta == 1 ? a.A * exp(-a.E / (R_GAS * T)) : a.A * exp(-(a.E / (R_GAS * T))^a.beta)

"""
    DIFFUSION[name](T)

Diffusion coefficient in m²/s at the temperature in K, for hydrogen in metals and for tritium (`T2`) and tritium fluoride (`TF`) in molten salt. TRANSFORM:
`Media.ClosureModels.MassDiffusionCoefficient`. `keys(DIFFUSION)` lists the names. Where a metal has two entries, they are from different sources.
Sources: Stempien, thesis, MIT, 2015; Tanabe et al., J. Nucl. Mater. 122-123 (1984) 1568; Causey et al., Comprehensive Nuclear Materials 4.16 (2012).
"""
const DIFFUSION = Dict{Symbol, Function}(
    :T2_FLiBe => Arrhenius(9.3e-7, 42000), # Stempien
    :H2_SS304 => Arrhenius(8.25e-7, 49700), # Tanabe
    :H2_SS316 => Arrhenius(6.32e-7, 47800), # Tanabe
    :H2_YUS170 => Arrhenius(1.7e-7, 37600), # Tanabe
    :H2_Inconel600 => Arrhenius(1.36e-7, 37700), # Tanabe
    :H2_InconelX => Arrhenius(4.62e-8, 36800), # Tanabe
    :H2_Nichrome => Arrhenius(1.11e-7, 37200), # Tanabe
    :H2_Monel => Arrhenius(1.43e-7, 34400), # Tanabe
    :H2_Cu => Arrhenius(2.26e-7, 29300), # Tanabe
    :H2_Ni => Arrhenius(7.43e-7, 44100), # Tanabe
    :H2_gammaFe => Arrhenius(6.63e-7, 44900), # Tanabe
    :H2_Graphite => Arrhenius(9.0e-5, 270000), # Causey
    :H2_Aluminum => Arrhenius(2.0e-8, 16000), # Causey
    :H2_Vanadium => Arrhenius(3.0e-8, 4300), # Causey
    :H2_RAFM => Arrhenius(1.0e-7, 13200), # Causey
    :H2_AusteniticSteel => Arrhenius(2.0e-7, 49300), # Causey
    :H2_Nickel => Arrhenius(7.0e-7, 39500), # Causey
    :H2_Copper => Arrhenius(1.0e-6, 38500), # Causey
    :H2_Zirconium => Arrhenius(8.0e-7, 45300), # Causey
    :H2_Molybdenum => Arrhenius(4.0e-8, 22300), # Causey
    :H2_Silver => Arrhenius(9.0e-7, 30100), # Causey
    :H2_Tungsten => Arrhenius(0.0006, 103000), # Causey
    :H2_Platinum => Arrhenius(6.0e-7, 24700), # Causey
    :H2_Gold => Arrhenius(5.6e-8, 23600), # Causey
    :H2_Beryllium => Arrhenius(3.0e-11, 18300), # Causey
    :TF_FLiBe => T -> 6.4854e-26 * T^5.7227, # Stempien
)

"""
    SIEVERTS[name](T)

Solubility of hydrogen in metals by Sieverts' law in mol/(m³ Pa^0.5), at the temperature in K: the metal holds this times the root of the pressure, in moles of H2.
TRANSFORM: `Media.ClosureModels.SievertsLawCoefficient`, whose page discusses the data. `keys(SIEVERTS)` lists the names.
Sources: as [`DIFFUSION`](@ref), and for nickel Yamanishi et al. (1983), vanadium Veleckis and Edwards (1969), zirconium Kearns (1967).
"""
const SIEVERTS = Dict{Symbol, Function}(
    :H2_SS304 => Arrhenius(0.758, 15700), # Tanabe
    :H2_SS316 => Arrhenius(0.427, 13900), # Tanabe
    :H2_YUS170 => Arrhenius(7.59, 26700), # Tanabe
    :H2_Inconel600 => Arrhenius(1.98, 28500), # Tanabe
    :H2_InconelX => Arrhenius(0.517, 17500), # Tanabe
    :H2_Nichrome => Arrhenius(1.98, 23100), # Tanabe
    :H2_Monel => Arrhenius(1.84, 17200), # Tanabe
    :H2_Cu => Arrhenius(0.137, 31200), # Tanabe
    :H2_Ni => Arrhenius(0.4765, 10700), # Yamanishi
    :H2_gammaFe => Arrhenius(0.955, 26700), # Tanabe
    :H2_Graphite => Arrhenius(0.019, -19200), # Causey
    :H2_Aluminum => Arrhenius(0.0232, 39700), # Causey
    :H2_Vanadium => Arrhenius(0.138, -29000), # Veleckis
    :H2_RAFM => Arrhenius(0.436, 28600), # Causey
    :H2_AusteniticSteel => Arrhenius(0.266, 6900), # Causey
    :H2_Nickel => Arrhenius(0.564, 15800), # Causey
    :H2_Copper => Arrhenius(0.792, 38900), # Causey
    :H2_Zirconium => Arrhenius(0.43, -49500), # Kearns
    :H2_Molybdenum => Arrhenius(3.3, 37400), # Causey
    :H2_Silver => Arrhenius(0.258, 56700), # Causey
    :H2_Tungsten => Arrhenius(1.49, 101000), # Causey
    :H2_Platinum => Arrhenius(0.207, 46000), # Causey
    :H2_Gold => Arrhenius(77.9, 99400), # Causey
    :H2_Beryllium_a => Arrhenius(0.0189, 16800), # Causey
    :H2_Beryllium_b => Arrhenius(5900, 96600), # Causey
)

"""
    HENRY[name](T)

Solubility of a gas in molten salt by Henry's law in mol/(m³ Pa), at the temperature in K: the salt holds this times the pressure.
TRANSFORM: `Media.ClosureModels.HenrysLawCoefficient`. From Stempien, thesis, MIT, 2015.
"""
const HENRY = Dict{Symbol, Function}(
    :H2_FLiNaK => Arrhenius(3.98e-7, -34400),
    :H2_FLiBe => T -> 8.27273e-9 * exp(0.0042667 * T),
    :HF_FLiBe => T -> 0.00565 * exp(-0.0042991 * T),
)
