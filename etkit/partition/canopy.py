"""Partitioning of ET into soil evaporation E and transpiration T."""

import numpy as np
import pandas as pd

from ..meteo_utils import calc_lambda, calc_press, calc_psy, calc_res_aero, calc_rho, calc_vpc, calc_e0

CP = 1.013e-3  # specific heat of air [MJ kg-1 K-1]


def fao56_dual_kc(eto, precip, kcb, wind=2.0, rhmin=45.0, h=0.3, fc=0.5, fw=1.0,
                  theta_fc=0.30, theta_wp=0.15, ze=0.10, zr=0.5, rew=9.0, p=0.5):
    """FAO-56 dual crop coefficient, ETc = (Ks Kcb + Ke) ETo (:cite:t:`allen_crop_1998`, ch. 7–8).

    Parameters
    ----------
    eto, precip: pandas.Series [mm d-1]
        reference ET and precipitation (+ irrigation).
    kcb: float or pandas.Series
        basal crop coefficient.
    wind, rhmin: float or Series
        wind at 2 m [m s-1] and minimum RH [%] for the Kc,max climate correction.
    h: float
        crop height [m].
    fc, fw: float
        canopy cover and wetted fraction of the surface [-].
    theta_fc, theta_wp: float
        soil water content at field capacity / wilting point [m3 m-3].
    ze, zr: float
        depth of the evaporating layer / root zone [m].
    rew: float
        readily evaporable water [mm] (FAO-56 Table 19: 2–12 mm).
    p: float
        depletion fraction without transpiration stress (Table 22).

    Returns
    -------
    pandas.DataFrame with E, T, ETc [mm d-1], Ke, Kr, Ks [-] and the depletions
    De (surface layer) and Dr (root zone) [mm]. Both start at 0 (wet).

    Notes
    -----
    eqs. 69–77 (surface layer) and 84–86 (root zone), without runoff,
    irrigation, capillary rise or transpiration from the surface layer.
    Kr and Ks use the depletions at the end of the previous day.
    """
    idx = eto.index
    n = len(idx)
    b = lambda x: np.broadcast_to(np.asarray(x, float), n)
    eto, P, kcb, u, rhm = b(eto), b(precip), b(kcb), b(wind), b(rhmin)
    tew = 1000 * (theta_fc - 0.5 * theta_wp) * ze  # eq. 73
    taw = 1000 * (theta_fc - theta_wp) * zr       # eq. 82
    kcmax = np.maximum(1.2 + (0.04 * (u - 2) - 0.004 * (rhm - 45)) * (h / 3) ** 0.3,
                       kcb + 0.05)                # eq. 72
    few = min(1 - fc, fw)                         # eq. 75
    out = np.full((n, 8), np.nan)
    de = dr = 0.0
    for i in range(n):
        if not (np.isfinite(eto[i]) and np.isfinite(P[i])):
            continue
        de = max(de - P[i], 0.0)                  # rain wets the surface first (eq. 77, DPe)
        kr = 1.0 if de <= rew else max((tew - de) / (tew - rew), 0.0)   # eq. 74
        ke = min(kr * (kcmax[i] - kcb[i]), few * kcmax[i])              # eq. 71
        ks = 1.0 if dr <= p * taw else max((taw - dr) / ((1 - p) * taw), 0.0)  # eq. 84
        e, t = ke * eto[i], ks * kcb[i] * eto[i]
        de = min(de + e / few, tew) if few > 0 else de
        dr = min(max(dr - P[i] + e + t, 0.0), taw)  # eq. 85, DP when Dr < 0
        out[i] = e, t, e + t, ke, kr, ks, de, dr
    return pd.DataFrame(out, index=idx, columns=["E", "T", "ETc", "Ke", "Kr", "Ks", "De", "Dr"])


def shuttleworth_wallace(tmean, rn, ea, wind, lai, g=0.0, croph=0.5, pressure=None,
                         elevation=None, r_l=100.0, rb=25.0, rss=500.0, ras=None,
                         extinction=0.7):
    """Two-source (sparse canopy) ET of :cite:t:`shuttleworth_evaporation_1985`.

    Parameters
    ----------
    tmean: pandas.Series [°C]; rn: net radiation [MJ m-2 d-1];
    ea: actual vapour pressure [kPa]; wind: wind at 2 m [m s-1];
    lai: leaf area index [-] (float or Series); g: soil heat flux [MJ m-2 d-1].
    croph: canopy height [m], for the aerodynamic resistance r_a^a.
    r_l: stomatal resistance of a single leaf [s m-1]; r_s^c = r_l / (0.5 LAI)
        as in FAO-56 eq. 5.
    rb: mean leaf boundary-layer resistance [s m-1]; r_a^c = rb / (2 LAI).
    rss: soil surface resistance [s m-1].
    ras: aerodynamic resistance soil → canopy source height [s m-1]; default
        equals r_a^a (see Notes).
    extinction: extinction coefficient for net radiation, A_s = Rn e^(−C LAI) − G.

    Returns
    -------
    pandas.DataFrame with ET, E (soil), T (canopy) [mm d-1]. Use ``r["T"]``:
    ``r.T`` is the pandas transpose.

    Notes
    -----
    ET = C_c PM_c + C_s PM_s (SW85 eqs. 11–16). E and T follow from the vapour
    pressure deficit D0 at the canopy source height, and E + T = ET exactly.
    """
    # ponytail: r_a^a from the FAO log profile and r_a^s = r_a^a by default;
    # Shuttleworth & Gurney (1990) eddy-diffusivity resistances if they matter.
    pressure = calc_press(elevation, pressure)
    gamma, dlt, lambd = calc_psy(pressure), calc_vpc(tmean), calc_lambda(tmean)
    rcp = calc_rho(pressure, tmean, ea) * CP * 86400  # MJ m-3 K-1, per day
    vpd = calc_e0(tmean) - ea
    raa = calc_res_aero(wind, croph=croph)
    ras = raa if ras is None else ras
    rac, rsc = rb / (2 * lai), r_l / (0.5 * lai)
    A = rn - g
    As = rn * np.exp(-extinction * lai) - g

    pmc = (dlt * A + (rcp * vpd - dlt * rac * As) / (raa + rac)) / (
        dlt + gamma * (1 + rsc / (raa + rac)))
    pms = (dlt * A + (rcp * vpd - dlt * ras * (A - As)) / (raa + ras)) / (
        dlt + gamma * (1 + rss / (raa + ras)))
    Ra, Rs, Rc = (dlt + gamma) * raa, (dlt + gamma) * ras + gamma * rss, (dlt + gamma) * rac + gamma * rsc
    cc = 1 / (1 + Rc * Ra / (Rs * (Rc + Ra)))
    cs = 1 / (1 + Rs * Ra / (Rc * (Rs + Ra)))
    le = cc * pmc + cs * pms
    d0 = vpd + (dlt * A - (dlt + gamma) * le) * raa / rcp
    lt = (dlt * (A - As) + rcp * d0 / rac) / (dlt + gamma * (1 + rsc / rac))
    lse = (dlt * As + rcp * d0 / ras) / (dlt + gamma * (1 + rss / ras))
    return pd.DataFrame({"ET": le / lambd, "E": lse / lambd, "T": lt / lambd})
