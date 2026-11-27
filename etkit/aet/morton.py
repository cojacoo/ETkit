"""Morton's complementary-relationship models CRAE and CRWE (program WREVAP).

Implemented from Morton (1983a, Appendix C) as documented step by step in
:cite:t:`mcmahon_estimating_2013` (Supplement S7, S20 Fortran listing and the
S21 worked example, which the tests reproduce). Equation numbers C-1 … C-39
refer to Morton (1983a). Morton's units are used inside: W m-2, mbar, °C.

Two printed typos in S7/S21 are resolved by the Fortran listing and by the
worked numbers: the iteration (C-32) uses v_D (not v*_a), and C-15 uses
exp(0.012 Z[°]) (not 0.021).

Morton advises time steps of a week or longer (monthly means are standard):
do not run these functions on daily values.
"""

import numpy as np
import pandas as pd

SIGMA = 5.67e-8
# (b0, b1 [W m-2], b2, fz [W m-2 mbar-1], emissivity*sigma)
CONSTANTS = {
    "morton1983": (1.0, 14.0, 1.20, 28.0, 0.92 * SIGMA),  # CRAE, Morton (1983a)
    "wang2001": (1.0, 13.4, 1.13, 29.2, 0.92 * SIGMA),    # recalibrated to alpha_PT = 1.26
    "crwe": (1.12, 13.0, 1.12, 25.0, 5.5e-8),             # water surface, Morton (1983b)
}


def _wrevap(tmean, rh, n, lat, elevation, precip_annual, month, rs, consts, water):
    b0, b1, b2, fz0, es = consts
    T, RH, n = (np.asarray(x, float) for x in (tmean, rh, n))
    cold = T < 0
    al, be = np.where(cold, 21.88, 17.27), np.where(cold, 265.5, 237.3)
    pps = ((288 - 0.0065 * elevation) / 288) ** 5.256              # C-1
    gamma = np.where(cold, 0.66 * pps / 1.15, 0.66 * pps)
    fz = np.where(cold, fz0 * 1.15, fz0)
    phid = np.degrees(lat)

    v = 6.11 * np.exp(al * T / (T + be))                           # C-4
    gd = 17.625 * T / (243.04 + T) + np.log(RH / 100)              # dew point, Lawrence (2005)
    td = 243.04 * gd / (17.625 - gd)
    vd = 6.11 * np.exp(17.27 * td / (td + 237.3))                  # C-3
    delta = al * be * v / (T + be) ** 2                            # C-5

    theta = np.radians(23.2 * np.sin(np.radians(29.5 * month - 94)))   # C-6
    cosz = np.clip(np.cos(lat - theta), 0.001, 1.0)                    # C-7, C-7a
    Z = np.arccos(cosz)
    omega = np.arccos(np.maximum(1 - cosz / np.cos(lat) / np.cos(theta), -1))  # C-8
    cz = cosz + (np.sin(omega) / omega - 1) * np.cos(lat) * np.cos(theta)    # C-9
    eta = 1 + np.sin(np.radians(29.5 * month - 106)) / 60                    # C-10
    ge = 1354 * omega * cz / np.pi / eta**2                                  # C-11

    if water:
        azz = 0.05
    else:
        azd = np.clip(0.26 - 0.00012 * precip_annual * pps**0.5
                      * (1 + abs(phid / 42) + (phid / 42) ** 2), 0.11, 0.17)  # C-2
        azz = np.minimum(azd, 0.5 * (0.91 - vd / v))                          # C-12
    c0 = np.clip(v - vd, 0, 1)                                                # C-13
    az = azz + (1 - c0**2) * (0.34 - azz)                                     # C-14
    a0 = az * (np.exp(1.08) - (2.16 * cosz / np.pi + np.sin(Z))
               * np.exp(0.012 * np.degrees(Z))) / 1.473 / (1 - np.sin(Z))     # C-15
    w = vd / (0.49 + T / 129)                                                 # C-16
    c1 = np.clip(21 - T, 0, 5)                                                # C-17
    j = (0.5 + 2.5 * cz**2) * np.exp(c1 * (pps - 1))                          # C-18
    tau = np.exp(-0.089 * (pps / cz) ** 0.75 - 0.083 * (j / cz) ** 0.90
                 - 0.029 * (w / cz) ** 0.60)                                  # C-19
    taua = np.maximum(np.exp(-0.0415 * (j / cz) ** 0.90 - 0.0029**0.5 * (w / cz) ** 0.3),
                      np.exp(-0.0415 * (j / cz) ** 0.90 - 0.029 * (w / cz) ** 0.6))  # C-20
    g0 = ge * tau * (1 + (1 - tau / taua) * (1 + a0 * tau))                   # C-21
    s = np.minimum(n * np.pi / 24 / omega, 0.999)                            # sunshine ratio
    G = s * g0 + (0.08 + 0.30 * s) * (1 - s) * ge if rs is None else rs      # C-22
    a = a0 * (s + (1 - s) * (1 - np.degrees(Z) / 330))                        # C-23
    c2 = np.clip(10 * (vd / v - s - 0.42), 0, 1)                              # C-24
    rho = 0.18 * ((1 - c2) * (1 - s) ** 2 + c2 * (1 - s) ** 0.5) / pps        # C-25
    lw = es * (T + 273) ** 4
    B = np.maximum(lw * (1 - (0.71 + 0.007 * vd * pps) * (1 + rho)), 0.05 * lw)  # C-26
    RT = (1 - a) * G - B                                                      # C-27
    rtc = np.maximum(RT, 0)                                                   # C-28
    with np.errstate(divide="ignore", invalid="ignore"):  # v = vd (saturated air): zeta -> 1, as intended
        zeta = np.maximum(1 / (0.28 * (1 + vd / v) + delta * rtc * pps**0.5
                               / (gamma * b0 * fz * (v - vd))), 1)            # C-29
    ft = fz / zeta / pps**0.5                                                 # C-30
    lam = gamma + 4 * es * (T + 273) ** 3 / ft                                # C-31

    tp, vp, delp = T.copy(), v.copy(), delta.copy()
    for _ in range(100):                                                      # C-32 … C-35
        dt = (RT / ft + vd - vp + lam * (T - tp)) / (delp + lam)
        tp = tp + dt
        vp = 6.11 * np.exp(al * tp / (tp + be))
        delp = al * be * vp / (tp + be) ** 2
        if np.nanmax(np.abs(dt)) < 0.01:
            break
    etp = RT - lam * ft * (tp - T)                                            # C-36
    rtp = etp + gamma * ft * (tp - T)                                         # C-37
    etw = np.clip(b1 + b2 * rtp / (1 + gamma / delp), etp / 2, etp)          # C-38, C-38a
    lt = np.where(cold, 28.5 * 1.15, 28.5)                                    # W d kg-1
    return dict(G=G, RT=RT, TP=tp, ETP=etp / lt, ETW=etw / lt, ET=(2 * etw - etp) / lt)


def _inputs(tmean, precip, precip_annual, rs):
    month = tmean.index.month.to_numpy() if isinstance(tmean, pd.Series) else None
    if precip_annual is None:
        if precip is None:
            raise ValueError("Morton needs the mean annual precipitation: precip or precip_annual.")
        precip_annual = float(np.nanmean(precip)) * 365.25  # precip in mm d-1
    rs = None if rs is None else np.asarray(rs, float) * 1e6 / 86400  # MJ m-2 d-1 -> W m-2
    return month, precip_annual, rs


def _out(tmean, d, keys, full):
    idx = tmean.index if isinstance(tmean, pd.Series) else None
    if full:
        return pd.DataFrame({k: d[k] for k in keys}, index=idx)
    return pd.Series(d[keys[-1]], index=idx)


def morton_crae(tmean, rh, n, lat, elevation, precip=None, precip_annual=None, rs_measured=None,
                month=None, calibration="morton1983", full=False):
    """Actual areal ET after Morton's CRAE model (Morton 1983a, via
    :cite:t:`mcmahon_estimating_2013`).

    Parameters
    ----------
    tmean: pandas.Series
        mean air temperature [°C], usually monthly means; the month is taken
        from the index (or pass ``month``).
    rh: mean relative humidity [%]. n: mean daily sunshine duration [h].
    lat: latitude [rad]. elevation: [m].
    precip, precip_annual: mean daily precipitation [mm d-1] (its mean is
        used) or mean annual precipitation [mm a-1]; needed for the albedo.
    rs_measured: optional measured solar radiation [MJ m-2 d-1] replacing
        Morton's estimate from sunshine (as in Szilagyi & Jozsa 2008). Off by
        default and deliberately *not* named ``rs``: Morton calibrated b1, b2
        and fz together with his own radiation and albedo scheme, and mixing in
        measured radiation changes the result (+11 % at Chemnitz, 2015–2025).
    calibration: "morton1983" (b1 = 14, b2 = 1.2, fz = 28) or "wang2001"
        (13.4, 1.13, 29.2; alpha_PT = 1.26, Australia).
    full: if True return a DataFrame with ETP (point potential ET), ETW
        (wet-environment areal ET), ET (actual areal ET) [mm d-1] and the
        intermediate G, RT [W m-2], TP [°C].

    Returns
    -------
    Actual areal ET [mm d-1] (``full=False``).
    """
    m, pa, rs = _inputs(tmean, precip, precip_annual, rs_measured)
    d = _wrevap(tmean, rh, n, lat, elevation, pa, m if month is None else month, rs,
                CONSTANTS[calibration], water=False)
    return _out(tmean, d, ["G", "RT", "TP", "ETP", "ETW", "ET"], full)


def morton_crwe(tmean, rh, n, lat, elevation, rs_measured=None, month=None, full=False):
    """Shallow-lake (wet-surface) evaporation after Morton's CRWE model
    (Morton 1983b, via :cite:t:`mcmahon_estimating_2013`).

    Same inputs as :func:`morton_crae`; water albedo (zenith 0.05),
    emissivity 0.97, fz = 25, b0 = 1.12, b1 = 13, b2 = 1.12. Returns EW
    [mm d-1], or with ``full`` a DataFrame with EP (potential evaporation),
    EW and the intermediates.
    """
    m, _, rs = _inputs(tmean, None, 0.0, rs_measured)
    d = _wrevap(tmean, rh, n, lat, elevation, 0.0, m if month is None else month, rs,
                CONSTANTS["crwe"], water=True)
    d["EP"], d["EW"] = d.pop("ETP"), d.pop("ETW")
    return _out(tmean, d, ["G", "RT", "TP", "EP", "EW"], full)
