# A fluid that its own weight moves. The Nusselt numbers are means of the whole surface
export nusselt_vertical_plate, nusselt_horizontal_cylinder, nusselt_sphere, nusselt_plate_up, nusselt_plate_down, nusselt_vertical_layer, nusselt_horizontal_layer,
    free_convection, gas_layer

"    nusselt_vertical_plate(Ra, Pr)\n\nChurchill and Chu. The length is the height."
nusselt_vertical_plate(Ra, Pr) = (0.825 + 0.387 * Ra^(1 / 6) / (1 + (0.492 / Pr)^(9 / 16))^(8 / 27))^2
"    nusselt_horizontal_cylinder(Ra, Pr)\n\nChurchill and Chu. The length is the diameter."
nusselt_horizontal_cylinder(Ra, Pr) = (0.6 + 0.387 * Ra^(1 / 6) / (1 + (0.559 / Pr)^(9 / 16))^(8 / 27))^2
"    nusselt_sphere(Ra, Pr)\n\nChurchill. The length is the diameter."
nusselt_sphere(Ra, Pr) = 2 + 0.589 * Ra^0.25 / (1 + (0.469 / Pr)^(9 / 16))^(4 / 9)
"    nusselt_plate_up(Ra, Pr)\n\nRaithby and Hollands, a hot plate that faces up or a cold one that faces down. The length is the area over the perimeter."
function nusselt_plate_up(Ra, Pr)
    thin = 0.56 * max(Ra, 1.0e-8)^0.25 / (1 + (0.492 / Pr)^(9 / 16))^(4 / 9)
    return ((1.4 / log(1 + 1.4 / thin))^10 + (0.14 * max(Ra, 1.0e-8)^(1 / 3) * (1 + 0.0107 * Pr) / (1 + 0.01 * Pr))^10)^0.1
end
"    nusselt_plate_down(Ra, Pr)\n\nRaithby and Hollands, a hot plate that faces down or a cold one that faces up. The length is the area over the perimeter."
nusselt_plate_down(Ra, Pr) = 2.5 / log(1 + 2.5 / (0.527 * max(Ra, 1.0e-8)^0.2 / (1 + (1.9 / Pr)^0.9)^(2 / 9)))
"""
    nusselt_vertical_layer(Ra, ratio)

Wright, gas between two upright walls of different temperature. The length is the distance between them, `ratio` the height over that; 1 is heat conduction alone. Two of the published factors
leave steps of 0.6 %; they are changed, as in TRANSFORM, so that the three laws meet.
"""
nusselt_vertical_layer(Ra, ratio) =
    max(Ra <= 1.0e4 ? 1 + 1.7596678e-10 * Ra^2.2984755 : Ra <= 5.0e4 ? 0.02830806 * Ra^0.4134 : 0.06731953 * cbrt(Ra), 0.242 * max(Ra / ratio, 1.0e-8)^0.272)
"    nusselt_horizontal_layer(Ra, Pr)\n\nHollands, a flat layer that is heated from below. The length is its thickness. 1, heat conduction alone, up to Ra = 1708."
function nusselt_horizontal_layer(Ra, Pr)
    Ra = max(Ra, 1708)
    r = cbrt(Ra) / (75 * exp(1.5 / sqrt(Pr)))
    return 1 + (1 - 1708 / Ra) * (1.44 / (1 + 0.018 / Pr + 0.00136 / Pr^2) + 2 * r^(1 - log(r))) + max(0, cbrt(Ra / 5830) - 1)
end

"""
    free_convection(medium, p, T_surface, T_fluid, L; surface = :vertical, g_n = 9.80665)

Heat transfer coefficient in W/(m²·K) of a surface in a resting fluid at the pressure `p`. `surface` and the length `L` in m: `:vertical` with its height, `:horizontal_cylinder` and `:sphere` with
their diameter, `:facing_up` and `:facing_down` with the area over the perimeter. The properties are those at the mean temperature. Within about 0.01 K it goes to a fixed value. For one phase.

    HeatConductance(UA = (T_a, T_b) -> A * free_convection(CoolPropFluid("Air"), 1.0e5, T_a, T_b, 0.5))

TRANSFORM: `HeatTransfer.Models.FreeConvection`.
"""
free_convection(medium, p, T_surface, T_fluid, L; surface = :vertical, g_n = 9.80665) =
    free_coefficient(medium, [p, T_surface, T_fluid, L, g_n, findfirst(==(surface), (:vertical, :horizontal_cylinder, :sphere, :facing_up, :facing_down))])
@noinline function free_coefficient(medium, numbers)
    p, T_surface, T_fluid, L, g_n, surface = numbers
    f = at_temperature(medium, p, (T_surface + T_fluid) / 2)
    beta = sqrt(f.beta^2 + 1.0e-12) # not 0, which water is at 4 °C
    dT = T_surface - T_fluid
    Ra = rayleigh(f, beta * sqrt(dT^2 + 1.0e-4), L, g_n)
    plain(surface) < 4 && return f.lambda / L * (nusselt_vertical_plate, nusselt_horizontal_cylinder, nusselt_sphere)[Int(plain(surface))](Ra, f.Pr)
    # The lighter fluid rises, and water below 4 °C is lighter when it is colder
    upward = (plain(surface) == 4 ? 1 : -1) * dT * f.beta / beta
    return f.lambda / L * splice_tanh(nusselt_plate_up(Ra, f.Pr), nusselt_plate_down(Ra, f.Pr), upward, 0.01)
end

"""
    gas_layer(medium, p, T_a, T_b, L; height = nothing, g_n = 9.80665)

Heat transfer coefficient in W/(m²·K) from one surface to the other through a layer of fluid that is `L` thick, by conduction and free convection. With a `height` in m the layer is upright, else it
is flat and `T_a` is below. For the `UA` of a [`HeatConductance`](@ref) as in [`free_convection`](@ref). TRANSFORM: `Resistances.Heat.GasLayer`.
"""
gas_layer(medium, p, T_a, T_b, L; height = nothing, g_n = 9.80665) = layer_coefficient(medium, [p, T_a, T_b, L, g_n, height === nothing ? 0 : height])
@noinline function layer_coefficient(medium, numbers)
    p, T_a, T_b, L, g_n, height = numbers
    f = at_temperature(medium, p, (T_a + T_b) / 2)
    Ra = rayleigh(f, f.beta * (T_a - T_b), L, g_n)
    return f.lambda / L * (plain(height) == 0 ? nusselt_horizontal_layer(Ra, f.Pr) : nusselt_vertical_layer(abs(Ra), height / L))
end
function at_temperature(medium, p, T)
    f = fluid_state(medium, p, enthalpy(medium, p, T))
    return (; f.rho, f.mu, f.lambda, Pr = f.mu * f.cp / f.lambda, beta = -f.rho_h * f.cp / f.rho)
end
rayleigh(f, beta_dT, L, g_n) = g_n * beta_dT * L^3 * (f.rho / f.mu)^2 * f.Pr
@register_symbolic free_coefficient(m::AbstractMedium, numbers::AbstractVector)
@register_symbolic layer_coefficient(m::AbstractMedium, numbers::AbstractVector)
