"""Aridity and drought indices with closed-form or rank-based standardisation.

Inputs are pandas.Series in mm with a DatetimeIndex; daily data are summed to
calendar months (as in :func:`compute_spei`). ``scale``
is the accumulation period in months. Standardisation is done per calendar
month over all years.
"""

import numpy as np
import pandas as pd
from scipy.stats import norm


def _acc(x, scale):
    f = pd.infer_freq(x.index[:5]) if len(x) > 4 else None
    if not (f or "").startswith("M"):
        x = x.resample("MS").sum(min_count=1)
    return x.rolling(scale, min_periods=scale).sum()


def _by_month(x):
    return x.groupby(x.index.month)


def aridity_index(precip, pet):
    """UNEP aridity index P/PET (long-term totals): < 0.05 hyper-arid,
    < 0.2 arid, < 0.5 semi-arid, < 0.65 dry sub-humid, ≥ 0.65 humid
    (:cite:t:`middleton_world_1992`)."""
    return np.sum(precip) / np.sum(pet)


def rdi(precip, pet, scale=3):
    """Standardised Reconnaissance Drought Index of :cite:t:`tsakiris_establishing_2005`.

    α_k = ΣP/ΣPET over ``scale`` months; RDI_st = (ln α_k − mean)/std per
    calendar month (log-normal assumption). Negative = dry."""
    y = np.log(_acc(precip, scale) / _acc(pet, scale))
    g = _by_month(y)
    return (y - g.transform("mean")) / g.transform("std")


def eddi(pet, scale=1):
    """Evaporative Demand Drought Index of :cite:t:`hobbins_evaporative_2016`.

    Non-parametric: ΣPET over ``scale`` months is ranked per calendar month,
    Tukey plotting position P = (i − 0.33)/(n + 0.33), EDDI = Φ⁻¹(P)
    (the exact inverse normal instead of the paper's polynomial approximation).
    Positive = high evaporative demand (drying)."""
    a = _acc(pet, scale)
    g = _by_month(a)
    p = (g.rank() - 0.33) / (g.transform("count") + 0.33)
    return pd.Series(norm.ppf(p), index=a.index).where(a.notna())


def esi(aet, pet, scale=1):
    """Evaporative Stress Index after :cite:t:`anderson_evaluation_2011`:
    standardised anomaly of f_RET = ΣAET/ΣPET per calendar month.
    Negative = stress."""
    f = _acc(aet, scale) / _acc(pet, scale)
    g = _by_month(f)
    return (f - g.transform("mean")) / g.transform("std")


def standardized(x, scale=1, how="mean"):
    """Rank-based standardised index of any variable, e.g. soil water, groundwater level
    (SGI, :cite:t:`bloomfield_analysis_2013`) or streamflow.

    Monthly mean (``how="sum"`` for fluxes) over ``scale`` months, ranked per calendar month,
    Gringorten plotting position, inverse normal: comparable with SPI, but no distribution is
    assumed. Negative = low. With n years it stays within ±Φ⁻¹(1 − 0.56/(n + 0.12))."""
    a = _acc(x, scale) if how == "sum" else x.resample("MS").mean().rolling(scale, min_periods=scale).mean()
    g = _by_month(a)
    p = (g.rank() - 0.44) / (g.transform("count") + 0.12)
    return pd.Series(norm.ppf(p), index=a.index)


def edi(precip, duration=365):
    """Daily Effective Drought Index of :cite:t:`byun_objective_1999`, fixed window.

    Effective precipitation EP = Σ_m P_m Σ_{n=m..D} 1/n weights recent rain most (m = days
    back). EDI is its anomaly from the calendar-day mean (smoothed over 5 days, as in the
    paper) divided by the calendar-day standard deviation. Negative = dry. The paper's
    lengthening of the window during dry spells is left out, as in ``climate_indices``.
    ``precip`` is daily [mm]; a gap blanks the following ``duration`` days."""
    p = precip.asfreq("D")
    w = np.cumsum(1 / np.arange(duration, 0, -1))[::-1]
    ep = pd.Series(np.nan, index=p.index)
    if len(p) >= duration:
        ep.iloc[duration - 1:] = np.convolve(p.to_numpy(float), w, "valid")
    day = p.index.month * 100 + p.index.day
    day = pd.Series(np.where(day == 229, 228, day), index=p.index)
    g = ep.groupby(day)
    m = g.mean()
    m = pd.concat([m.iloc[-2:], m, m.iloc[:2]]).rolling(5, center=True, min_periods=1).mean().iloc[2:-2]
    return ((ep - day.map(m)) / day.map(g.std(ddof=0))).rename("EDI")


def events(index, onset=-1.0, end=0.0):
    """Drought events of an index series (run theory; default as :cite:t:`mckee_relationship_1993`).

    An event is an unbroken run below ``end`` that reaches ``onset``. One row each: start, end,
    duration [time steps], severity (Σ of end − index), peak (lowest value)."""
    below = index < end
    rows = [dict(start=r.index[0], end=r.index[-1], duration=len(r), severity=(end - r).sum(), peak=r.min())
            for _, r in index[below].groupby((~below).cumsum()[below]) if r.min() <= onset]
    return pd.DataFrame(rows, columns=["start", "end", "duration", "severity", "peak"])
