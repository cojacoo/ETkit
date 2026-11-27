"""Rainfall interception loss Ei."""

import numpy as np
import pandas as pd


def gash(precip, s=1.0, c=0.8, er=0.2):
    """Revised analytical interception model of :cite:t:`gash_estimating_1995`.

    Each rain day is treated as one storm (daily data).

    precip: gross rainfall per storm/day [mm];
    s: canopy storage capacity of the stand [mm]; c: canopy cover [-];
    er: ratio of mean wet-canopy evaporation to mean rainfall rate Ē_c/R̄ [-] (< 1).

    Rain needed to saturate the canopy: P'g = −(S_c/er) ln(1 − er), S_c = s/c.
    Ei = c Pg for Pg < P'g, else c [P'g + er (Pg − P'g)]. Trunk storage is
    ignored.
    """
    pg = np.asarray(precip, float)
    psat = -(s / c) / er * np.log(1 - er)
    ei = np.where(pg < psat, c * pg, c * (psat + er * (pg - psat)))
    return pd.Series(ei, index=precip.index) if isinstance(precip, pd.Series) else ei


def rutter(precip, ep, s=1.0, p=0.25, ds=0.12, b=3.7):
    """Running canopy water balance of :cite:t:`rutter_predictive_1971`.

    Meant for hourly (sub-daily) steps; all fluxes per step [mm].

    precip, ep: gross rainfall and potential (wet-canopy) evaporation per step;
    s: canopy storage capacity [mm]; p: free-throughfall fraction [-];
    ds, b: drainage D = ds·e^(b(C − S)) [mm per step, mm-1]; 0.12 mm h-1 is
    Rutter's 0.002 mm min-1.
    Evaporation E = Ep·min(C/S, 1).

    Returns pandas.DataFrame / dict with Ei (interception loss), drainage
    and storage C.
    """
    # ponytail: explicit step; for daily steps use gash().
    P, E = np.asarray(precip, float), np.asarray(ep, float)
    c = 0.0
    out = np.zeros((len(P), 3))
    for i in range(len(P)):
        c += (1 - p) * P[i]
        d = min(c, ds * np.exp(b * (c - s))) if c > 0 else 0.0
        c -= d
        e = min(E[i] * min(c / s, 1.0), c)
        c -= e
        out[i] = e, d, c
    idx = precip.index if isinstance(precip, pd.Series) else None
    return pd.DataFrame(out, index=idx, columns=["Ei", "drainage", "storage"])
