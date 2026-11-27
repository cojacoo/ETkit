"""Budyko-type curves: long-term actual ET from precipitation and PET.

Inputs are long-term (at least annual) totals or means in the same unit; the
aridity index is φ = PET/P. All curves tend to E = PET for φ → 0 and to E = P
for φ → ∞.
"""

import numpy as np


def _phi(precip, pet):
    return np.asarray(pet, float) / np.asarray(precip, float)


def budyko(precip, pet):
    """Non-parametric curve of :cite:t:`budyko_climate_1974`:
    E/P = [φ tanh(1/φ) (1 − e^−φ)]^½."""
    f = _phi(precip, pet)
    return precip * np.sqrt(f * np.tanh(1 / f) * (1 - np.exp(-f)))


def fu(precip, pet, omega=2.6):
    """Fu (1981) curve as given by :cite:t:`zhang_rational_2004`:
    E/P = 1 + φ − (1 + φ^ω)^(1/ω). ω = 2.6 is their mean over 470 catchments."""
    f = _phi(precip, pet)
    return precip * (1 + f - (1 + f**omega) ** (1 / omega))


def choudhury_yang(precip, pet, n=1.8):
    """:cite:t:`choudhury_evaluation_1999`, derived analytically by
    :cite:t:`yang_new_2008`: E = P·PET / (P^n + PET^n)^(1/n).
    n ≈ ω − 0.72 relative to :func:`fu` (Yang et al. 2008)."""
    p, e = np.asarray(precip, float), np.asarray(pet, float)
    return p * e / (p**n + e**n) ** (1 / n)


def turc_pike(precip, pet, nu=2.0):
    """Turc (1954) / Pike (1964): E/P = 1 / (1 + φ^−ν)^(1/ν), ν = 2 (Pike).
    The same equation as :func:`choudhury_yang` with n = ν."""
    return choudhury_yang(precip, pet, n=nu)


def zhang(precip, pet, w=1.0):
    """:cite:t:`zhang_response_2001`: E/P = (1 + wφ) / (1 + wφ + 1/φ).
    w = 2 for forest, 0.5 for grass/crops."""
    f = _phi(precip, pet)
    return precip * (1 + w * f) / (1 + w * f + 1 / f)
