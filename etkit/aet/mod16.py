"""MOD16 / PM-JPL: Penman-Monteith ET with biome-dependent conductances.

:cite:t:`mu_improvements_2011`, as implemented in the JPL PM-JPL code
(github.com/JPL-Evapotranspiration-Algorithms/PM-JPL, Apache-2.0; equations
re-implemented here, biome table ``mod16.csv`` checked 2026-11-27).

ET is the sum of wet-canopy evaporation (interception), transpiration and
soil evaporation, each from a Penman-Monteith equation. Stomatal conductance
is a biome maximum reduced by ramps of minimum temperature and VPD.
MOD16 runs day and night separately on satellite inputs; here one pass on
the given time step (daily means or half-hourly values, as rates).
"""

import numpy as np
import pandas as pd

from ..meteo_utils import calc_e0, calc_lambda, calc_press, calc_rho, calc_vpc

SIGMA = 5.67e-8
CP = 1013.0
CUTICULAR = 1e-5          # cuticular conductance [m s-1]
R_MAX = 2000.0            # maximum resistance [s m-1]
BETA_SM = 200.0           # [Pa] soil moisture constraint RH^(VPD/beta), as in the JPL code

# Mu et al. (2011) BPLUT (JPL mod16.csv): gl_sh, gl_e_wv [m s-1], RBL_min, RBL_max [s m-1],
# CL [m s-1], Tmin_open, Tmin_close [°C], VPD_close, VPD_open [Pa]
BIOMES = {
    "ENF": (0.04, 0.04, 65, 95, 0.0032, 8.31, -8.0, 3000, 650),
    "EBF": (0.01, 0.01, 70, 100, 0.0025, 9.09, -8.0, 4000, 1000),
    "DNF": (0.04, 0.04, 65, 95, 0.0032, 10.44, -8.0, 3500, 650),
    "DBF": (0.01, 0.01, 65, 100, 0.0028, 9.94, -6.0, 2900, 650),
    "MF": (0.04, 0.04, 65, 95, 0.0025, 9.50, -7.0, 2900, 650),
    "CSH": (0.04, 0.04, 20, 55, 0.0065, 8.61, -8.0, 4300, 650),
    "OSH": (0.04, 0.04, 20, 55, 0.0065, 8.80, -8.0, 4400, 650),
    "WSA": (0.08, 0.08, 25, 45, 0.0065, 11.39, -8.0, 3500, 650),
    "SAV": (0.08, 0.08, 25, 45, 0.0065, 11.39, -8.0, 3600, 650),
    "GRA": (0.02, 0.02, 20, 50, 0.0070, 12.02, -8.0, 4200, 650),
    "WET": (0.01, 0.01, 20, 45, 0.0065, 12.02, -8.0, 4200, 650),
    "CRO": (0.02, 0.02, 20, 50, 0.0070, 12.02, -8.0, 4500, 650),
}
KEYS = ("gl_sh", "gl_e_wv", "rbl_min", "rbl_max", "cl", "tmin_open", "tmin_close", "vpd_close", "vpd_open")


def _ramp(x, lo, hi):
    """0 at lo, 1 at hi, linear between (works for lo > hi too)."""
    return np.clip((x - lo) / (hi - lo), 0, 1)


def pm_jpl(tmean, tmin, rh, rn, fapar, g=0.0, lai=None, biome="ENF", cl=None,
           pressure=None, elevation=0.0, full=False):
    """MOD16 actual ET [mm d-1] after :cite:t:`mu_improvements_2011`.

    Parameters
    ----------
    tmean, tmin [°C]; rh [%]; rn, g [MJ m-2 d-1] (a rate: W m-2 × 0.0864);
    fapar: used as fractional cover F_c (as in MOD16, F_c = FPAR);
    lai: default from fAPAR, LAI = -ln(1 - fAPAR)/0.5;
    biome: IGBP class of the BPLUT (``BIOMES``), e.g. "ENF", "DBF", "GRA", "CRO";
    cl: override the biome's mean potential stomatal conductance [m s-1] (free for ``fit``).
    full: if True, return a DataFrame with ET, T, Ei, Es.

    Notes
    -----
    - Stomatal conductance g_s = CL · m(T_min) · m(VPD) · r_corr, r_corr the
      pressure/temperature correction; canopy conductance with cuticular and
      boundary-layer terms; f_wet = RH⁴ for RH ≥ 70 %, else 0.
    - Soil: wet and potential soil evaporation, the latter × RH^(VPD/200 Pa).
    - Units of β in the soil constraint follow the JPL code (Pa).
    """
    p = dict(zip(KEYS, BIOMES[biome]))
    if cl is not None:
        p["cl"] = cl
    pressure = calc_press(elevation, pressure)
    P = pressure * 1000.0
    tk = tmean + 273.15
    es = calc_e0(tmean) * 1000.0
    ea = es * np.clip(rh, 0, 100) / 100
    vpd = np.maximum(es - ea, 0)
    dlt = calc_vpc(tmean) * 1000.0                                 # Pa K-1
    lam = calc_lambda(tmean) * 1e6                                 # J kg-1
    rho = calc_rho(pressure, tmean, ea / 1000.0)
    gam = CP * P / (0.622 * lam)                                   # Pa K-1
    rhf = np.clip(rh / 100, 0, 1)
    fwet = np.where(rhf >= 0.7, rhf**4, 0.0)
    fc = np.clip(fapar, 0, 1)
    lai = -np.log(1 - np.clip(fapar, 0, 0.99)) / 0.5 if lai is None else lai
    rn_w, g_w = rn / 0.0864, g / 0.0864
    ac = fc * rn_w
    asoil = np.maximum((1 - fc) * rn_w - g_w, 0)
    rr = rho * CP / (4 * SIGMA * tk**3)                            # radiative resistance

    def wet_res(cond):
        return np.clip(1 / np.maximum(cond * lai * fwet, 1 / R_MAX), 0, R_MAX)

    # wet canopy (interception)
    rhc, rvc = wet_res(p["gl_sh"]), wet_res(p["gl_e_wv"])
    rhrc = rhc * rr / (rhc + rr)
    ei = (dlt * ac + rho * CP * vpd * fc / rhrc) * fwet / (dlt + gam * rvc / rhrc)
    # transpiration
    rcorr = 1 / ((101300 / P) * (tk / 293.15) ** 1.75)
    gs1 = p["cl"] * _ramp(tmin, p["tmin_close"], p["tmin_open"]) * \
        _ramp(vpd, p["vpd_close"], p["vpd_open"]) * rcorr
    gcu = CUTICULAR * rcorr
    cc = p["gl_sh"] * (gs1 + gcu) / (gs1 + p["gl_sh"] + gcu) * lai * (1 - fwet)
    rs = np.clip(1 / np.maximum(cc, 1 / R_MAX), 0, R_MAX)
    ra = (1 / p["gl_sh"]) * rr / (1 / p["gl_sh"] + rr)
    t = (dlt * ac + rho * CP * fc * vpd / ra) * (1 - fwet) / (dlt + gam * (1 + rs / ra))
    # soil
    rtotc = p["rbl_min"] + (p["rbl_max"] - p["rbl_min"]) * _ramp(vpd, p["vpd_close"], p["vpd_open"])
    rtot = rcorr * rtotc
    ras = rtot * rr / (rtot + rr)
    e_pot = (dlt * asoil + rho * CP * (1 - fc) * vpd / ras) / (dlt + gam * rtot / ras)
    es_ = np.maximum(e_pot * fwet + np.maximum(e_pot * (1 - fwet), 0) * rhf ** (vpd / BETA_SM), 0)
    le = np.clip(ei + t + es_, 0, np.maximum(rn_w, 0))
    to_mm = 86400 / lam
    idx = getattr(tmean, "index", None)
    et = pd.Series(np.asarray(le * to_mm, float), index=idx, name="PM-JPL")
    if not full:
        return et
    return pd.DataFrame({"ET": et, "T": np.asarray(t * to_mm), "Ei": np.asarray(ei * to_mm),
                         "Es": np.asarray(es_ * to_mm)}, index=idx)
