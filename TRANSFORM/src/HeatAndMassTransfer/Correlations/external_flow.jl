# Flow across bundles of tubes
export nusselt_grimison, nusselt_briggs_young

"""
    nusselt_grimison(Re, Pr; D, across, along, rows = 10, aligned = false)

Flow across a bundle of tubes with the diameter `D`, by Grimison. `across` is the distance of the tubes in a row, `along` that of the rows, all in m. `Re` has the velocity in front of the bundle and
`D`, as has the Nusselt number. Below Re = 100 in the narrowest gap it goes to a fixed value. TRANSFORM: `Nu_Grimison_FlowAcrossTubeBanks`.
"""
function nusselt_grimison(Re, Pr; D, across, along, rows = 10, aligned = false)
    diagonal = hypot(along, across / 2)
    across > D && (aligned || diagonal > D) || throw(ArgumentError("the tubes touch"))
    table = aligned ? GRIMISON_ALIGNED : GRIMISON_STAGGERED
    C, m = table.C(along / D, across / D), table.m(along / D, across / D)
    gap = aligned || 2 * diagonal >= across + D ? across / (across - D) : across / 2 / (diagonal - D)
    return 1.13 * C * table.rows(rows) * smooth_max(gap * abs(Re), 50, 50)^m * Pr^(1 / 3)
end
const GRIMISON_ALIGNED = (
    C = Table([1.25, 1.5, 2, 3], [1.25, 1.5, 2, 3], [0.348 0.275 0.1 0.0633; 0.367 0.25 0.101 0.0678; 0.418 0.299 0.229 0.198; 0.29 0.357 0.374 0.286]; hold = true),
    m = Table([1.25, 1.5, 2, 3], [1.25, 1.5, 2, 3], [0.592 0.608 0.704 0.752; 0.586 0.62 0.702 0.744; 0.57 0.602 0.632 0.648; 0.601 0.584 0.581 0.608]; hold = true),
    rows = Table(1:10, [0.64, 0.8, 0.87, 0.9, 0.92, 0.94, 0.96, 0.98, 0.99, 1]; hold = true),
)
const GRIMISON_STAGGERED = (
    C = Table(
        [0.6, 0.9, 1, 1.125, 1.25, 1.5, 2, 3], [1.25, 1.5, 2, 3],
        [0.518 0.497 0.446 0.213; 0.518 0.497 0.446 0.401; 0.518 0.497 0.462 0.46; 0.518 0.501 0.478 0.518; 0.518 0.505 0.519 0.522; 0.451 0.46 0.452 0.488; 0.404 0.416 0.482 0.449; 0.31 0.356 0.44 0.428]; hold = true
    ),
    m = Table(
        [0.6, 0.9, 1, 1.125, 1.25, 1.5, 2, 3], [1.25, 1.5, 2, 3],
        [0.556 0.558 0.571 0.636; 0.556 0.558 0.571 0.581; 0.556 0.558 0.568 0.571; 0.556 0.556 0.565 0.56; 0.556 0.554 0.556 0.562; 0.568 0.562 0.568 0.568; 0.572 0.568 0.556 0.57; 0.592 0.58 0.562 0.574]; hold = true
    ),
    rows = Table(1:10, [0.68, 0.75, 0.83, 0.89, 0.92, 0.95, 0.97, 0.98, 0.99, 1]; hold = true),
)

"""
    nusselt_briggs_young(Re, Pr; D, D_fin, th, pitch, across, along)

A gas across a staggered bundle of tubes with round fins, by Briggs and Young. `D_fin`: outer diameter of the fins, `th` their thickness, `pitch` from fin to fin, else as
[`nusselt_grimison`](@ref). The coefficient is for the surface of the fins and the free tube, without the [`fin_efficiency`](@ref).
"""
function nusselt_briggs_young(Re, Pr; D, D_fin, th, pitch, across, along)
    diagonal, gap, height = hypot(along, across / 2), pitch - th, (D_fin - D) / 2
    height > 0 && gap > 0 && min(across, diagonal, 2 * along) >= 0.999999 * D_fin || throw(ArgumentError("the fins overlap"))
    width = D + (D_fin - D) * th / pitch # of a tube with its fins, as the flow sees it
    fastest = across / min(across - width, 2 * (diagonal - width))
    return 0.134 * smooth_max(fastest * abs(Re), 50, 50)^0.681 * Pr^(1 / 3) * (gap / height)^0.2 * (gap / th)^0.1134
end
