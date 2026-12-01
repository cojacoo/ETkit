"""ET from eco-evolutionary optimality: the P model and Tan et al. (2023).

Canopy conductance follows from the coupling of CO2 uptake and water loss
through the stomata (:cite:t:`tan_towards_2023`):

1. the P model (:cite:t:`wang_towards_2017`) predicts the ratio χ of
   leaf-internal to ambient CO2 from temperature, VPD, pressure and CO2,
   and GPP from absorbed light (light-use-efficiency form);
2. G_s = 1.6 GPP / (c_a (1 - χ));
3. transpiration T from Penman-Monteith with G_s and the canopy share of
   the available energy (fAPAR (R_n - G));
4. ET = T / (T:ET), with the empirical T:ET function of Tan et al. (2023, eq. 8).

No plant-type parameters. Constants are those of the Tan et al. (2023)
appendix; they differ from Stocker et al. (2020) (e.g. Γ*25 = 4.22 Pa with
ΔH = 27,056 J mol-1 instead of 4.332 Pa with 37,830 J mol-1). The model is
meant for weekly means (Tan et al. 2023, sect. 2.1): resample daily data
before calling it.
"""

import numpy as np
import pandas as pd

from ..meteo_utils import calc_e0, calc_lambda, calc_press, calc_psy, calc_rho, calc_vpc

R = 8.314          # J mol-1 K-1
BETA = 146.0       # ratio of carboxylation to transpiration cost (Wang et al. 2017)
C_STAR = 0.41      # Jmax cost constant (Wang et al. 2017)
CP = 1013.0        # J kg-1 K-1


def _arrhenius(v25, dh, tk):
    return v25 * np.exp(dh / R * (1 / 298.15 - 1 / tk))


def pmodel_chi(tmean, vpd, co2, pressure):
    """χ = c_i/c_a after Wang et al. (2017), constants of Tan et al. (2023, A1–A3).

    tmean [°C], vpd [kPa], co2 [µmol mol-1], pressure [kPa].
    Returns (chi, gammastar [Pa], ca [Pa]).
    """
    tk = tmean + 273.15
    p = pressure * 1000.0
    gstar = _arrhenius(4.22, 27056.0, tk)                                   # (A1)
    eta = np.exp(580.0 * (1 / (tk - 138.0) - 1 / 160.0))                    # (A2) viscosity rel. to 25 °C
    kmm = _arrhenius(40.41, 64805.5, tk) * (1 + 0.20946 * p / _arrhenius(27480.0, 36164.0, tk))  # (A3)
    ca = co2 * 1e-6 * p
    xi = np.sqrt(BETA * (kmm + gstar) / (1.6 * eta))                        # (5b)
    chi = gstar / ca + (1 - gstar / ca) * xi / (xi + np.sqrt(np.maximum(vpd * 1000.0, 0)))  # (5a)
    return chi, gstar, ca


def soil_beta(theta, et_pet=1.0, theta_star=0.6):
    """Soil-water stress on GPP (Stocker et al. 2020; Tan et al. 2023, A4).

    theta: plant-available soil water as a fraction of the available capacity [0–1].
    β = q (θ - θ*)² + 1 below θ* = 0.6, with q = (β0 - 1)/θ*² and
    β0 = 0.733 · (mean ET/PET of the site).
    """
    beta0 = 0.733 * et_pet
    q = (beta0 - 1) / theta_star**2
    theta = np.clip(theta, 0, 1)
    return np.where(theta <= theta_star, q * (theta - theta_star) ** 2 + 1, 1.0)


def pmodel_gpp(tmean, fapar, ppfd, co2, rh=None, ea=None, swc=None, field_capacity=None,
               wilting_point=None, et_pet=1.0, pressure=None, elevation=0.0):
    """GPP [g C m-2 d-1] of the P model, light-use-efficiency form (Tan et al. 2023, eq. 6).

    GPP = φ0 I_abs m √(1 - (c*/m)^(2/3)) β(θ), m = (c_i - Γ*)/(c_i + 2Γ*),
    φ0 = (0.352 + 0.021 T - 0.00034 T²)/8 (C3), I_abs = fAPAR · PPFD.

    ppfd [mol m-2 d-1], co2 [µmol mol-1], rh [%] or ea [kPa]; swc [vol-%]
    enables the soil-water stress with field_capacity/wilting_point [vol-%]
    (default 95th/5th percentile of swc).
    """
    pressure = calc_press(elevation, pressure)
    es = calc_e0(tmean)
    vpd = es - (ea if ea is not None else es * rh / 100)
    chi, gstar, ca = pmodel_chi(tmean, vpd, co2, pressure)
    ci = chi * ca
    m = (ci - gstar) / (ci + 2 * gstar)
    phi0 = np.maximum((0.352 + 0.021 * tmean - 0.00034 * tmean**2) / 8, 0)
    lue = phi0 * m * np.sqrt(np.clip(1 - (C_STAR / m) ** (2 / 3), 0, None))
    beta = 1.0 if swc is None else soil_beta(_theta_rel(swc, field_capacity, wilting_point), et_pet)
    return lue * fapar * ppfd * beta * 12.011


def _theta_rel(swc, fc, wp):
    fc = np.nanpercentile(swc, 95) if fc is None else fc
    wp = np.nanpercentile(swc, 5) if wp is None else wp
    return np.clip((swc - wp) / (fc - wp), 0, 1)


def tan2023(tmean, rh, rn, wind, fapar, ppfd, co2, swc, g=0.0, gpp=None, field_capacity=None,
            wilting_point=None, et_pet=1.0, ga=None, pressure=None, elevation=0.0, full=False):
    """Actual ET [mm d-1] of :cite:t:`tan_towards_2023`; use weekly means.

    Parameters
    ----------
    tmean [°C], rh [%], rn and g [MJ m-2 d-1], wind at 2 m [m s-1], fapar [-],
    ppfd [mol m-2 d-1], co2 [µmol mol-1], swc [vol-%].
    gpp: GPP [g C m-2 d-1]; default :func:`pmodel_gpp` (with soil-water stress).
    et_pet: mean ET/PET of the site for the soil-water stress β0 (Stocker et al. 2020).
    full: if True, return a DataFrame with ET, T, GPP, chi, gs [mm s-1] and T:ET.

    Notes
    -----
    - G_s uses the 24-h mean GPP flux, as the weekly means of the paper imply.
    - g_a = u/208 (FAO-56), the paper's choice without friction velocity. This is a grass value:
      over tall forest the aerodynamic conductance is roughly ten times larger. Pass ``ga`` [m s-1]
      (e.g. u*²/u from a flux tower) to override it.
    - T:ET (eq. 8) = 0.0018 R_n + 1.14 fAPAR - 0.0069 T_a - 0.0029 SWC + 0.11, R_n in
      W m-2. The paper states SWC in m3 m-3, for which its coefficient is negligible
      (< 0.002); kept as published. The ratio is clipped to [0.1, 1] (not in the paper).
    """
    pressure = calc_press(elevation, pressure)
    es = calc_e0(tmean)
    ea = es * rh / 100
    vpd = np.maximum(es - ea, 0)
    if gpp is None:
        gpp = pmodel_gpp(tmean, fapar, ppfd, co2, ea=ea, swc=swc, field_capacity=field_capacity,
                         wilting_point=wilting_point, et_pet=et_pet, pressure=pressure)
    chi, _, _ = pmodel_chi(tmean, vpd, co2, pressure)
    gs_mol = 1.6 * (gpp / 12.011 / 86400) / (co2 * 1e-6 * (1 - chi))      # mol m-2 s-1 (eq. 1)
    gs = gs_mol * R * (tmean + 273.15) / (pressure * 1000)                  # m s-1
    ga = wind / 208.0 if ga is None else ga                                 # (eq. 4)
    rn_w = rn / 0.0864
    rnc = fapar * (rn_w - g / 0.0864)
    dlt, gam = calc_vpc(tmean), calc_psy(pressure, tmean)
    rho = calc_rho(pressure, tmean, ea)
    with np.errstate(divide="ignore", invalid="ignore"):
        le_t = (dlt * rnc + rho * CP * vpd * ga) / (dlt + gam * (1 + ga / gs))  # W m-2 (eq. 2)
    t = (le_t * 0.0864 / calc_lambda(tmean)).clip(lower=0)                 # mm d-1
    ratio = np.clip(0.0018 * rn_w + 1.14 * fapar - 0.0069 * tmean - 0.0029 * swc / 100 + 0.11, 0.1, 1)
    et = pd.Series(np.asarray(t / ratio, float), index=getattr(tmean, "index", None), name="Tan2023")
    if not full:
        return et
    return pd.DataFrame({"ET": et, "T": t, "GPP": gpp, "chi": chi, "gs": gs * 1000, "T:ET": ratio})
