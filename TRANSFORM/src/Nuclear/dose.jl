export tissue_dose_rate, beam_dose_rate, gamma_dose_rate

"""
    tissue_dose_rate(activity, energy)

Dose rate in Gy/s of a source of electrons or alpha particles spread in tissue, which takes all their energy: `activity` in Bq per kg of tissue, mean `energy` in J per decay. For the dose, integrate: `D(dose) ~ tissue_dose_rate(...)`.
TRANSFORM: `Dose_AlphaBetaTissue`.
"""
tissue_dose_rate(activity, energy) = activity * energy

"""
    beam_dose_rate(flux, dE_dx, rho)

Dose rate in Gy/s in a layer of density `rho` that is thin for a beam of charged particles: their `flux` in 1/(m²·s) and the energy `dE_dx` in J/m that each loses, above 0. TRANSFORM: `Dose_ChargedParticleBeam`, where the loss is below 0.
"""
beam_dose_rate(flux, dE_dx, rho) = flux * dE_dx / rho

"""
    gamma_dose_rate(activity, energy, distance; mu_rho = 0.0027)

Dose rate in Gy/s at a `distance` in m from a point source of gamma rays, with nothing in between: `activity` in Bq, `energy` in J of gamma rays per decay, and the mass energy-absorption coefficient `mu_rho` of what gets
the dose in m²/kg, from tables such as those of NIST. TRANSFORM: `Dose_GammaPointSource`.
"""
gamma_dose_rate(activity, energy, distance; mu_rho = 0.0027) = activity * energy * mu_rho / (4π * distance^2)
