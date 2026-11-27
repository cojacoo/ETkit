"""ET-based aridity and drought indices with closed-form standardisation.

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
