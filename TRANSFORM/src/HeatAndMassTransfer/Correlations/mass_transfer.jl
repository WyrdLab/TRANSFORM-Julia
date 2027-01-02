export sherwood_laminar_pipe, sherwood_whitaker, sherwood_packed_spheres, stokes_velocity

# A Sherwood number is `alpha L / D`, with the mass transfer coefficient in m/s and the diffusion coefficient, and the Schmidt number Sc is `mu / (rho D)`. What holds for the Nusselt number and Pr
# often holds for these: `nusselt_dittus_boelter(Re, Sc)` is TRANSFORM's `Sh_Turbulent_Local_Developed_Circular_DittusBoelter`

"    sherwood_laminar_pipe(Re, Sc, L_D)\n\nSieder and Tate, the mean of a pipe that is `L_D` diameters long, in laminar flow, and not less than the 3.66 of a long one."
sherwood_laminar_pipe(Re, Sc, L_D) = smooth_max(1.86 * cbrt(max(abs(Re) * Sc / L_D, 1)), 3.66, 0.02) # rounded by 0.005 at most, TRANSFORM by 0.0033
"    sherwood_whitaker(Re, Sc)\n\nWhitaker, flow in a pipe between laminar and turbulent."
sherwood_whitaker(Re, Sc) = 0.015 * Re^0.83 * Sc^0.42
"    sherwood_packed_spheres(Re, Sc)\n\nFlow through packed spheres; `Sh = alpha d / D * e / (1 - e)` with their diameter and the free part `e` of the volume. TRANSFORM: `Sh_Overall_Local_Developed_Sphere_Stempien`."
sherwood_packed_spheres(Re, Sc) = (0.5 * sqrt(Re) + 0.2 * Re^(2 / 3)) * Sc^(1 / 3)
"    stokes_velocity(d, rho, rho_body, mu; g_n = 9.80665)\n\nSpeed at which a small bubble or drop with the diameter `d` rises in a fluid with the density `rho` and the viscosity `mu`; below 0 it sinks."
stokes_velocity(d, rho, rho_body, mu; g_n = 9.80665) = g_n * d^2 * (rho - rho_body) / (18 * mu)
