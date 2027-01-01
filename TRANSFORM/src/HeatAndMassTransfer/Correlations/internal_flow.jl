export nusselt_dittus_boelter, nusselt_two_region

"Dittus-Boelter, turbulent flow in a pipe: `0.023 Re^0.8 Pr^0.4`."
nusselt_dittus_boelter(Re, Pr) = 0.023 * Re^0.8 * Pr^0.4

"""
    nusselt_two_region(Re, Pr, Nu_laminar; Re_laminar = 2300, Re_turbulent = 4000)

`Nu_laminar` below `Re_laminar`, Dittus-Boelter above `Re_turbulent`, and a smooth change between them.
TRANSFORM: `Nus_SinglePhase_2Region`.
"""
@noinline function nusselt_two_region(Re, Pr, Nu_laminar; Re_laminar = 2300, Re_turbulent = 4000)
    Re <= Re_laminar && return Nu_laminar * one(Re * Pr)
    center = (Re_laminar + Re_turbulent) / 2
    return splice_tanh(nusselt_dittus_boelter(Re, Pr), Nu_laminar, Re - center, Re_turbulent - center)
end
@register_symbolic nusselt_two_region(Re, Pr, Nu_laminar)
