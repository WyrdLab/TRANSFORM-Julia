export PrecursorGroups, TRACE_PRECURSORS, FLIBE_PRECURSORS, DecayHeat, TRACE_DECAY_HEAT, ans_decay_heat, FissionProducts, iodine_and_xenon, after_history

"""
    PrecursorGroups(; lambdas, betas)

The delayed neutrons: the decay constant in 1/s and the fraction of all fission neutrons of each group of precursors. There are [`TRACE_PRECURSORS`](@ref) and [`FLIBE_PRECURSORS`](@ref).
"""
Base.@kwdef struct PrecursorGroups
    lambdas::Vector{Float64}
    betas::Vector{Float64}
end

"Six groups of U-235, table 9-1 of the TRACE manual. TRANSFORM: `precursorGroups_6_TRACEdefault`."
const TRACE_PRECURSORS = PrecursorGroups(
    lambdas = [3.87, 1.4, 0.311, 0.115, 0.0317, 0.0127],
    betas = 0.006488 * [0.026048, 0.128237, 0.406905, 0.188039, 0.2127, 0.03807]
)

"Six groups of U-235 from ENDF/B-VII.0, for fuel salt. TRANSFORM: `precursorGroups_6_FLiBeFueledSalt`."
const FLIBE_PRECURSORS = PrecursorGroups(
    lambdas = [0.0125, 0.0318, 0.109, 0.317, 1.35, 8.64],
    betas = 0.0065 * [0.032, 0.1664, 0.1613, 0.4596, 0.1335, 0.0472]
)

"""
    DecayHeat(; lambdas, fractions)

The heat from the decay of fission products: the decay constant in 1/s of each group, and its heat over the fission power after long operation. There are [`TRACE_DECAY_HEAT`](@ref) and
[`ans_decay_heat`](@ref).
"""
Base.@kwdef struct DecayHeat
    lambdas::Vector{Float64}
    fractions::Vector{Float64}
end

"Eleven groups, the default of TRACE: 7.0 % of the fission power after long operation. TRANSFORM: `decayHeat_11_TRACEdefault`."
const TRACE_DECAY_HEAT = DecayHeat(
    lambdas = [1.772, 0.5774, 0.06743, 6.214e-3, 4.739e-4, 4.81e-5, 5.344e-6, 5.726e-7, 1.036e-7, 2.959e-8, 7.585e-10],
    fractions = [2.99e-3, 8.25e-3, 0.0155, 0.01935, 0.01165, 6.45e-3, 2.31e-3, 1.64e-3, 8.5e-4, 4.3e-4, 5.7e-4]
)

# Heat t seconds after a fission: sum(a .* exp.(-l .* t)) in MeV/s. One row each for U-235, U-238, Pu-239 and Pu-241
const ANS_HEAT = [
    [0.65057, 0.51264, 0.24384, 0.1385, 0.05544, 0.022225, 0.0033088, 0.00093015, 0.00080943, 0.00019567, 3.2535e-5, 7.5595e-6, 2.5232e-6, 4.9948e-7, 1.8531e-7, 2.6608e-8, 2.2398e-9, 8.1641e-12, 8.7797e-11, 2.5131e-14, 3.2176e-16, 4.5038e-17, 7.4791e-17],
    [1.2311, 1.1486, 0.70701, 0.25209, 0.07187, 0.028291, 0.0068382, 0.0012322, 0.00068409, 0.00016975, 2.4182e-5, 6.6356e-6, 1.0075e-6, 4.9894e-7, 1.6352e-7, 2.3355e-8, 2.8094e-9, 3.6236e-11, 6.4577e-11, 4.4963e-14, 3.6654e-16, 5.6293e-17, 7.1602e-17],
    [0.2083, 0.3853, 0.2213, 0.0946, 0.03531, 0.02292, 0.003946, 0.001317, 0.0007052, 0.0001432, 1.765e-5, 7.347e-6, 1.747e-6, 5.481e-7, 1.671e-7, 2.112e-8, 2.996e-9, 5.107e-11, 5.73e-11, 4.138e-14, 1.088e-15, 2.454e-17, 7.557e-17],
    [0.69719, 0.49499, 0.14422, 0.062519, 0.029637, 0.0049236, 0.00070004, 0.0012989, -0.0002354, 0.00058466, 6.5066e-5, -5.184e-5, 5.6861e-5, 1.8962e-6, 4.4108e-7, 1.646e-7, 4.2263e-10, 1.6772e-8, -4.632e-10, 3.8784e-9, 1.0481e-10, -1.791e-12, 5.2476e-11],
]
const ANS_LAMBDA = [
    [22.138, 0.51587, 0.19594, 0.10314, 0.033656, 0.011681, 0.003587, 0.001393, 0.0006263, 0.00018906, 5.4988e-5, 2.0958e-5, 1.001e-5, 2.5438e-6, 6.6361e-7, 1.229e-7, 2.7213e-8, 4.3714e-9, 7.578e-10, 2.4786e-10, 2.2384e-13, 2.46e-14, 1.5699e-14],
    [3.2881, 0.93805, 0.37073, 0.11118, 0.036143, 0.013272, 0.0050133, 0.0013655, 0.00055158, 0.00017873, 4.9032e-5, 1.7058e-5, 7.0465e-6, 2.319e-6, 6.448e-7, 1.2649e-7, 2.5548e-8, 8.4782e-9, 7.513e-10, 2.4188e-10, 2.2739e-13, 9.0536e-14, 5.6098e-15],
    [10.02, 0.6433, 0.2186, 0.1004, 0.03728, 0.01435, 0.004549, 0.001328, 0.0005356, 0.000173, 4.881e-5, 2.006e-5, 8.319e-6, 2.358e-6, 6.45e-7, 1.278e-7, 2.466e-8, 9.378e-9, 7.45e-10, 2.426e-10, 2.21e-13, 2.64e-14, 1.38e-14],
    [1.0223, 0.28135, 0.1092, 0.042857, 0.014286, 0.0051913, 0.0015686, 0.0010694, 0.00053883, 0.00036154, 9.2159e-5, 3.4793e-5, 3.1132e-5, 7.9226e-6, 2.2522e-6, 6.2943e-7, 2.0419e-7, 1.2453e-7, 4.1941e-8, 2.4791e-8, 1.1547e-8, 3.8759e-9, 7.444e-10],
]
const ANS_ENERGY = [202.2, 205.5, 211.2, 213.7] # MeV per fission, with the decay heat

"""
    ans_decay_heat(; fissions = [1, 0, 0, 0], captures = 0)

The [`DecayHeat`](@ref) of the standard ANSI/ANS-5.1 in 94 groups. `fissions` are the shares of U-235, U-238 (fast), Pu-239 and Pu-241, `captures` the neutrons caught in U-238 per
fission, which make U-239 and Np-239. A fission of U-235 gives 189.0 MeV without this heat. TRANSFORM: `decayHeat_94_ANS`.
"""
function ans_decay_heat(; fissions = [1, 0, 0, 0], captures = 0)
    shares = fissions / sum(fissions)
    w_f = sum(s * (w - sum(a ./ l)) for (s, w, a, l) in zip(shares, ANS_ENERGY, ANS_HEAT, ANS_LAMBDA))
    l_U, l_Np = 4.91e-4, 3.41e-6
    w_U, w_Np = 0.474, 0.419 # MeV per decay
    of_captures = captures * [w_U - w_Np * l_Np / (l_U - l_Np), w_Np * l_U / (l_U - l_Np)]
    return DecayHeat(
        lambdas = [reduce(vcat, ANS_LAMBDA); l_U; l_Np],
        fractions = [reduce(vcat, [s * a ./ l for (s, a, l) in zip(shares, ANS_HEAT, ANS_LAMBDA)]); of_captures] / w_f
    )
end

"""
    FissionProducts(; names, lambdas, sigmas, yields, parents, V, Sigma_f, nu = 2.4, w_f = 200e6 * 1.6022e-19)

Fission products that absorb neutrons, spread evenly in the fuel. For each: the decay constant in 1/s, the absorption cross-section in m², the atoms made by a fission, and the place in the list of what it
comes from by decay (0 for nothing; a parent comes before its product). `V` is the volume of all the fuel in m³ and `Sigma_f` its macroscopic fission cross-section in 1/m: with the power they
set the neutron flux. `nu` is the number of neutrons and `w_f` the energy of a fission in J. See [`iodine_and_xenon`](@ref).
"""
Base.@kwdef struct FissionProducts
    names::Vector{Symbol}
    lambdas::Vector{Float64}
    sigmas::Vector{Float64}
    yields::Vector{Float64}
    parents::Vector{Int}
    V::Float64
    Sigma_f::Float64
    nu::Float64 = 2.4
    w_f::Float64 = 200.0e6 * 1.6022e-19
end

"""
    iodine_and_xenon(; V, Sigma_f, options...)

Te-135, I-135 and Xe-135 from the thermal fission of U-235, as [`FissionProducts`](@ref). Data: Stacey, Nuclear Reactor Physics, chapter 6. TRANSFORM: `fissionProducts_TeIXe_U235`.
"""
iodine_and_xenon(; options...) = FissionProducts(;
    names = [:Te135, :I135, :Xe135], lambdas = log(2) ./ [19, 23760, 32760], sigmas = [0, 0, 2.6e-22], yields = [0.061, 0, 0.003], parents = [0, 1, 2], options...
)
