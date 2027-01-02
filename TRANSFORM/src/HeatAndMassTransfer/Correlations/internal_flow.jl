export nusselt_dittus_boelter, nusselt_two_region, laminar_turbulent, nusselt_sieder_tate, nusselt_mccarthy_wolf, nusselt_laminar_pipe, nusselt_rough_pipe, nusselt_gnielinski,
    nusselt_rectangle, nusselt_liquid_metal_pipe, nusselt_borishanskii, nusselt_kazimi_carelli, nusselt_graber_rieger, nusselt_schad

"Dittus-Boelter, turbulent flow in a pipe: `0.023 Re^0.8 Pr^0.4`."
nusselt_dittus_boelter(Re, Pr) = 0.023 * Re^0.8 * Pr^0.4

"""
    laminar_turbulent(Re, laminar, turbulent; Re_laminar = 2300, Re_turbulent = 4000)

`laminar` below `Re_laminar`, `turbulent` above `Re_turbulent`, and a smooth change between them, for Nusselt and Sherwood numbers. The sign of `Re` does not count.
"""
laminar_turbulent(Re, laminar, turbulent; Re_laminar = 2300, Re_turbulent = 4000) =
    splice_tanh(turbulent, laminar, abs(Re) - (Re_laminar + Re_turbulent) / 2, (Re_turbulent - Re_laminar) / 2)

"""
    nusselt_two_region(Re, Pr, Nu_laminar)

`Nu_laminar` below Re = 2300, Dittus-Boelter above 4000, and a smooth change between them. TRANSFORM: `Nus_SinglePhase_2Region`.
"""
@noinline function nusselt_two_region(Re, Pr, Nu_laminar)
    Re <= 2300 && return Nu_laminar * one(Re * Pr)
    return laminar_turbulent(Re, Nu_laminar, nusselt_dittus_boelter(Re, Pr))
end
@register_symbolic nusselt_two_region(Re, Pr, Nu_laminar)

"    nusselt_sieder_tate(Re, Pr, mu_ratio)\n\nSieder and Tate, turbulent flow in a pipe of a fluid whose viscosity changes much with temperature. `mu_ratio` is that of the fluid over that at the wall."
nusselt_sieder_tate(Re, Pr, mu_ratio) = 0.027 * Re^0.8 * Pr^(1 / 3) * mu_ratio^0.14

"    nusselt_mccarthy_wolf(Re, Pr, T_ratio)\n\nMcCarthy and Wolf, turbulent flow of a gas in a pipe with a much hotter wall. `T_ratio` is the temperature of the gas over that of the wall. With the factor 1.06 for the entrance, which TRANSFORM's models of a pipe leave out."
nusselt_mccarthy_wolf(Re, Pr, T_ratio) = 0.025 * 1.06 * Re^0.8 * Pr^0.4 * T_ratio^0.55

"    nusselt_gnielinski(Re, Pr)\n\nGnielinski, turbulent flow far from the inlet of a smooth pipe. 0 below Re = 1000."
function nusselt_gnielinski(Re, Pr)
    f = (0.79 * log(max(Re, 1000)) - 1.64)^-2 / 8
    return f * (max(Re, 1000) - 1000) * Pr / (1 + 12.7 * sqrt(f) * (Pr^(2 / 3) - 1))
end

"""
    nusselt_laminar_pipe(Re, Pr, x_D; given_heat = false)

Laminar flow in a round pipe at the place `x_D` diameters behind the start of the heating, where the coefficient is higher than the 3.66 (given wall temperature) or 4.354 (given heat flux)
far away. From the VDI Heat Atlas, G1.
"""
function nusselt_laminar_pipe(Re, Pr, x_D; given_heat = false)
    Gz = (abs(Re) * Pr / x_D)^(1 / 3)
    return given_heat ? cbrt(4.354^3 + 1 + (1.302 * Gz - 1)^3) : cbrt(3.66^3 + 0.7^3 + (1.077 * Gz - 0.7)^3)
end

"""
    nusselt_rough_pipe(Re, Pr, x_D, roughness)

Turbulent flow in a pipe at the place `x_D` diameters behind the start of the heating. `roughness` over the diameter; 0 for a smooth pipe. Gnielinski in the VDI Heat Atlas, G1, and for a rough
wall with the friction by Zigrang and Sylvester. At Re = 2300 below that. TRANSFORM has both as `Nu_Turbulent_Local_Developed` and takes the smooth one below a roughness of 0.1 mm.
"""
function nusselt_rough_pipe(Re, Pr, x_D, roughness)
    Re = max(2300, abs(Re))
    inlet = 1 + x_D^(-2 / 3) / 3
    smooth = roughness == 0
    f = smooth ? (1.8 * log10(Re) - 1.5)^-2 / 8 : (2 * log10(2 * roughness / 7.54 - 5.02 / Re * log10(2 * roughness / 7.54 + 13 / Re)))^-2 / 8
    # At a low Prandtl number on a very rough wall the sum would reach 0
    resistance = 1 + 12.7 * sqrt(f) * (Pr^(2 / 3) - 1)
    return f * (smooth ? Re : Re - 1000) * Pr / (smooth ? resistance : max(0.45, resistance)) * inlet
end

"    nusselt_rectangle(ratio; given_heat = false)\n\nLaminar flow far from the inlet of a rectangular duct. `ratio` of its sides, in either order; 0 is a gap. For a given wall temperature or a given heat flux."
function nusselt_rectangle(ratio; given_heat = false)
    r = min(ratio, 1 / ratio)
    return given_heat ? 8.235 * evalpoly(r, (1, -2.042, 3.085, -2.477, 1.058, -0.186)) : 7.541 * evalpoly(r, (1, -2.61, 4.97, -5.119, 2.702, -0.548))
end

# Liquid metals, with the Péclet number Re Pr. For flow along rods the length is the hydraulic diameter, and `ratio` the pitch of the rods over their diameter
"    nusselt_liquid_metal_pipe(Re, Pr; given_heat = false)\n\nA liquid metal in a pipe, for a given wall temperature (Seban and Shimazaki) or heat flux (Lyon)."
nusselt_liquid_metal_pipe(Re, Pr; given_heat = false) = (given_heat ? 7 : 5) + 0.025 * (Re * Pr)^0.8

"    nusselt_borishanskii(Re, Pr, ratio)\n\nA liquid metal along rods, by Borishanskii: `ratio` 1.1 to 1.5, Re Pr up to 2200."
nusselt_borishanskii(Re, Pr, ratio) = 24.15 * log10(-8.12 + 12.76 * ratio - 3.65 * ratio^2) + 0.0174 * (1 - exp(-6 * (ratio - 1))) * max(0, Re * Pr - 200)^0.9

"    nusselt_kazimi_carelli(Re, Pr, ratio)\n\nA liquid metal along rods, by Kazimi and Carelli: `ratio` 1.1 to 1.4, Re Pr 10 to 5000. TRANSFORM: `Nu_FFTF`."
nusselt_kazimi_carelli(Re, Pr, ratio) = 4 + 0.16 * ratio^5 + 0.33 * ratio^3.8 * (Re * Pr / 100)^0.86

"    nusselt_graber_rieger(Re, Pr, ratio)\n\nA liquid metal along rods, by Gräber and Rieger: `ratio` 1.25 to 1.95, Re Pr 150 to 3000."
nusselt_graber_rieger(Re, Pr, ratio) = 0.25 + 6.2 * ratio + (0.032 * ratio - 0.007) * (Re * Pr)^(0.8 - 0.024 * ratio)

"    nusselt_schad(Re, Pr, ratio)\n\nA liquid metal along rods, by Schad, modified: `ratio` up to 1.5, Re Pr up to 1000. TRANSFORM: `Nu_modifiedSchad`."
nusselt_schad(Re, Pr, ratio) = 4.496 * (-16.15 + 24.96 * ratio - 8.55 * ratio^2) * (max(150, Re * Pr) / 150)^0.3
