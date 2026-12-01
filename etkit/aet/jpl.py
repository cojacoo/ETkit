"""PT-JPL family: Priestley-Taylor ET split into canopy, soil and interception.

- ``pt_jpl``: :cite:t:`fisher_global_2008`. Potential Priestley-Taylor ET is
  reduced by ecophysiological constraints computed from air humidity,
  temperature and the fraction of absorbed PAR (fAPAR).
- ``pt_jpl_sm``: :cite:t:`purdy_smap_2018`. The humidity proxies for soil
  moisture are replaced by measured soil water content.

Both follow the JPL reference code (github.com/JPL-Evapotranspiration-Algorithms,
PT-JPL and PT-JPL-SM, Apache-2.0, checked 2026-11-27): the equations and constants
(e.g. PT-JPL-SM's fc_scale = 0.7, RH_SM, p) were re-implemented, no code was copied. Differences to that code are noted
where they occur. The JPL code is instantaneous and driven by NDVI; here the
model runs on daily means and takes fAPAR directly (e.g. from PPFD sensors),
so NDVI conversions are optional.
"""

import numpy as np
import pandas as pd

from ..meteo_utils import calc_e0, calc_lambda, calc_press, calc_psy, calc_vpc

PT_ALPHA = 1.26
K_RN = 0.6     # extinction coefficient for net radiation (Fisher et al. 2008)
K_PAR = 0.5    # extinction coefficient for PAR, LAI from fIPAR (Fisher et al. 2008)
BETA = 1.0     # [kPa] sensitivity of the soil-moisture proxy to VPD (Fisher et al. 2008)


def fapar_from_ndvi(ndvi):
    """fAPAR and fIPAR from NDVI as in the JPL code: SAVI = 0.45 NDVI + 0.132,
    fAPAR = 1.3632 SAVI - 0.048, fIPAR = NDVI - 0.05 (Fisher et al. 2008)."""
    savi = 0.45 * ndvi + 0.132
    return np.clip(1.3632 * savi - 0.048, 0, 1), np.clip(np.clip(ndvi, 0, 1) - 0.05, 0, 1)


def optimum_temperature(tmax, rn, fapar, vpd):
    """Topt of Fisher et al. (2008): Tmax of the month in which
    Rn * Tmax * fAPAR / VPD peaks (monthly means of the record)."""
    m = pd.DataFrame(dict(tmax=tmax, rn=rn, fapar=fapar, vpd=vpd)).resample("MS").mean()
    x = m.rn * m.tmax * m.fapar / m.vpd           # ratio of monthly means: daily VPD can be ~0
    return float(m.tmax.loc[x.idxmax()])


def _common(tmean, rh, rn, g, fapar, fipar, lai, tmax, pressure, elevation):
    pressure = calc_press(elevation, pressure)
    rhf = np.clip(rh / 100, 0, 1)
    es = calc_e0(tmean)
    vpd = np.maximum(es * (1 - rhf), 1e-6)                          # kPa
    dlt = calc_vpc(tmean)
    eps = dlt / (dlt + calc_psy(pressure, tmean))
    lam = calc_lambda(tmean)
    fipar = fapar if fipar is None else fipar
    lai = -np.log(1 - np.clip(fipar, 0, 0.99)) / K_PAR if lai is None else lai
    rns = rn * np.exp(-K_RN * lai)                                   # soil net radiation
    rnc = rn - rns                                                   # canopy net radiation
    fwet = rhf ** 4                                                  # relative surface wetness
    with np.errstate(divide="ignore", invalid="ignore"):
        fg = np.clip(fapar / fipar, 0, 1)                            # green canopy fraction
    return dict(rhf=rhf, vpd=vpd, eps=eps, lam=lam, rns=rns, rnc=rnc, fwet=fwet, fg=fg,
                tt=tmean if tmax is None else tmax, pet=PT_ALPHA * eps * (rn - g) / lam)


def _ft(c, topt, rn, fapar):
    if topt is None:
        topt = optimum_temperature(c["tt"], rn, fapar, c["vpd"])
    topt = max(topt, 0.1)
    return np.exp(-(((c["tt"] - topt) / topt) ** 2))               # plant temperature constraint


def _out(c, et, t, es, ei, name, full):
    et = pd.Series(np.asarray(et, float), index=c["pet"].index, name=name)
    if not full:
        return et
    return pd.DataFrame({"ET": et, "T": t, "Es": es, "Ei": ei, "PET": c["pet"]})


def pt_jpl(tmean, rh, rn, fapar, g=0.0, tmax=None, fipar=None, lai=None, fapar_max=None,
           topt=None, alpha=PT_ALPHA, pressure=None, elevation=0.0, full=False):
    """PT-JPL actual ET [mm d-1] after :cite:t:`fisher_global_2008`.

    .. math::
        T   = α (1 - f_{wet}) f_g f_T f_M \\, ε R_{n,c} \\
        E_s = α (f_{wet} + f_{SM}(1 - f_{wet})) \\, ε (R_{n,s} - G) \\
        E_i = α f_{wet} \\, ε R_{n,c}

    with ε = Δ/(Δ+γ), α = 1.26, R_{n,s} = R_n exp(-0.6 LAI), R_{n,c} = R_n - R_{n,s},
    f_wet = RH⁴, f_SM = RH^(VPD/β) (β = 1 kPa), f_g = fAPAR/fIPAR,
    f_M = fAPAR/fAPAR_max, f_T = exp(-((T - T_opt)/T_opt)²).

    Parameters
    ----------
    tmean [°C], rh [%], rn and g [MJ m-2 d-1], fapar [-] (series).
    tmax: used for f_T as in Fisher et al. (2008); tmean if not given.
    fipar: fraction of intercepted PAR; default fAPAR (green canopy, f_g = 1).
    lai: leaf area index; default from fIPAR, LAI = -ln(1 - fIPAR)/0.5.
    fapar_max: default the maximum of the ``fapar`` series.
    topt: optimum temperature [°C]; default Fisher's phenology rule
        (:func:`optimum_temperature`).
    alpha: Priestley-Taylor coefficient of the constrained terms (1.26; free for ``fit``).
    full: if True, return a DataFrame with ET, T, Es, Ei and PET.

    Notes
    -----
    The JPL code sets f_wet to ~0 below RH = 0.7 (ECOSTRESS collection 3);
    here f_wet = RH⁴ as published. Daily means replace the instantaneous inputs.
    """
    c = _common(tmean, rh, rn, g, fapar, fipar, lai, tmax, pressure, elevation)
    fapar_max = np.nanmax(fapar) if fapar_max is None else fapar_max
    fm = np.clip(fapar / fapar_max, 0, 1)                          # plant moisture constraint
    fsm = np.clip(c["rhf"] ** (c["vpd"] / BETA), 0, 1)              # soil moisture constraint
    ft = _ft(c, topt, rn, fapar)
    f = alpha * c["eps"] / c["lam"]                                 # mm per MJ m-2 of radiation
    t = (f * (1 - c["fwet"]) * c["fg"] * ft * fm * c["rnc"]).clip(lower=0)
    es = (f * (c["fwet"] + fsm * (1 - c["fwet"])) * (c["rns"] - g)).clip(lower=0)
    ei = (f * c["fwet"] * c["rnc"]).clip(lower=0)
    return _out(c, t + es + ei, t, es, ei, "PT-JPL", full)


def pt_jpl_sm(tmean, rh, rn, fapar, swc, field_capacity=None, wilting_point=None,
              canopy_height=10.0, g=0.0, tmax=None, fipar=None, lai=None, fapar_max=None,
              topt=None, fc_scale=0.7, alpha=PT_ALPHA, pressure=None, elevation=0.0, full=False):
    """PT-JPL-SM actual ET [mm d-1] after :cite:t:`purdy_smap_2018`.

    As :func:`pt_jpl`, with measured soil water content ``swc`` [vol-%]:

    - soil: f_SM is replaced by f_REW = (θ - θ_wp)/(c θ_fc - θ_wp), c = ``fc_scale``
      (0.7 in the JPL code);
    - canopy: f_M is replaced by f_TRM = (1 - RH_SM) f_M + RH_SM f_TREW, with
      RH_SM = RH^(4 (1 - θ)(1 - RH)) and the canopy-height-scaled stress
      f_TREW = 1 - ((θ_CR - θ)/(θ_CR - θ_WPCH))^√h, θ_WPCH = θ_wp/√h,
      θ_CR = (1 - p)(θ_fc - θ_WPCH) + θ_WPCH, p = 1/(1 + PET) - 0.1/(1 + h);
    - f_wet = RH⁴ without threshold; ET is capped at PT PET.

    field_capacity, wilting_point [vol-%]: default the 95th and 5th percentile
    of ``swc``. canopy_height h [m].

    Notes
    -----
    PET in p: the JPL code passes PET in W m-2, which makes p ≈ -0.1/(1+h) for
    any daytime value. Here PET is in mm d-1, which gives p in 0.1–0.5, the
    range of the FAO-56 depletion fraction p that the formula resembles.
    """
    c = _common(tmean, rh, rn, g, fapar, fipar, lai, tmax, pressure, elevation)
    theta = swc / 100
    fc = (np.nanpercentile(swc, 95) if field_capacity is None else field_capacity) / 100
    wp = (np.nanpercentile(swc, 5) if wilting_point is None else wilting_point) / 100
    frew = np.clip((theta - wp) / (fc * fc_scale - wp), 0, 1) if fc * fc_scale > wp else 0 * theta
    fapar_max = np.nanmax(fapar) if fapar_max is None else fapar_max
    fm = np.clip(fapar / fapar_max, 0, 1)
    h = np.sqrt(canopy_height)
    p = 1 / (1 + c["pet"]) - 0.1 / (1 + canopy_height)
    wpch = np.clip(wp / h, 0, 1)
    cr = (1 - p) * (fc - wpch) + wpch
    ftrew = np.clip(1 - ((cr - theta) / (cr - wpch)).clip(lower=0) ** h, 0, 1)
    rhsm = c["rhf"] ** (4 * (1 - theta) * (1 - c["rhf"]))
    ftrm = (1 - rhsm) * fm + rhsm * ftrew.fillna(0)
    ft = _ft(c, topt, rn, fapar)
    f = alpha * c["eps"] / c["lam"]
    t = (f * (1 - c["fwet"]) * c["fg"] * ft * ftrm * c["rnc"]).clip(lower=0)
    es = (f * (c["fwet"] + frew * (1 - c["fwet"])) * (c["rns"] - g)).clip(lower=0)
    ei = (f * c["fwet"] * c["rnc"]).clip(lower=0)
    et = np.minimum(t + es + ei, c["pet"].clip(lower=0))
    return _out(c, et, t, es, ei, "PT-JPL-SM", full)
