"""Combined (multi-variable) drought indicators.

Precipitation, soil water and vegetation answer to drought one after the other; the
indicators here merge them, as the European (EDO) and Australian drought monitors do.
"""

import warnings

import numpy as np
import pandas as pd
from scipy.stats import norm

from .drought import compute_spi
from .simple import _by_month

CDI_CLASSES = {0: "no drought", 1: "watch", 2: "warning", 3: "alert", 4: "full recovery",
               5: "temporary soil-moisture recovery", 6: "temporary fAPAR recovery"}


def dekadal(x):
    """Mean per dekad (days 1-10, 11-20, 21-end of month), labelled by its first day."""
    i = x.index
    start = i.normalize() - pd.to_timedelta(i.day - 1, "D") + pd.to_timedelta(np.minimum((i.day - 1) // 10, 2) * 10, "D")
    out = x.groupby(start).mean()
    full = pd.date_range(out.index[0].replace(day=1), out.index[-1], freq="D")
    return out.reindex(full[full.day.isin((1, 11, 21))])


def dekadal_anomaly(x, baseline=None):
    """z-score of the dekadal means against the same dekad of the other years.

    ``baseline`` is an optional (first, last) date pair. A z-score from n years cannot exceed
    (n - 1)/sqrt(n), e.g. 1.8 for 5 years, so short baselines give a warning.
    """
    d = dekadal(x)
    base = d if baseline is None else d.loc[str(baseline[0]):str(baseline[1])]
    key = lambda s: s.index.month * 100 + s.index.day
    g = base.groupby(key(base))
    if g.count().median() < 10:
        warnings.warn(f"dekadal baseline of about {g.count().median():.0f} years: anomalies are rough "
                      "(EDO uses 18-24 years).", stacklevel=2)
    k = pd.Series(key(d), index=d.index)
    return (d - k.map(g.mean())) / k.map(g.std())


def cdi(spi1, spi3, z_sm, z_fapar=None, spi_lag=0, max_recovery=4):
    """Classify the Combined Drought Indicator, CDI-v2 (:cite:t:`cammalleri_revision_2021`, Fig. 4).

    spi1, spi3 : monthly SPI-1 and SPI-3.
    z_sm, z_fapar : dekadal soil-moisture and fAPAR anomalies (:func:`dekadal_anomaly`).
        Without fAPAR the stages 3 (alert) and 6 cannot occur.
    spi_lag : 0 = a dekad sees the SPI of its own month (hindsight); 1 = of the previous
        month (what is known in real time). The paper does not state its choice.
    max_recovery : longest stay in stage 5 or 6 [dekads]. The paper gives the limit of 4 but
        not what follows; here the class that a full return to normal (z >= 0) would give.

    Returns a Series of stages 0-6 (see ``CDI_CLASSES``). Dekads with missing input are NaN
    and the next one continues from the last known stage.
    """
    month = pd.PeriodIndex(z_sm.index, freq="M") - spi_lag
    on_month = lambda s: pd.Series(s.to_numpy(), index=pd.PeriodIndex(s.index, freq="M")).reindex(month).to_numpy()
    s1, s3 = on_month(spi1), on_month(spi3)
    sm = z_sm.to_numpy(float)
    fa = np.zeros(len(sm)) if z_fapar is None else z_fapar.reindex(z_sm.index).to_numpy(float)

    out, prev, stay = np.full(len(sm), np.nan), 0, 0
    for i in range(len(sm)):
        if np.isnan([s1[i], s3[i], sm[i], fa[i]]).any():
            continue
        dry = s3[i] < -1 or s1[i] < -2
        if prev in (0, 4):                                # new event: precipitation must be dry
            c = 0 if not dry else 3 if fa[i] < -1 else 2 if sm[i] < -1 else 1
        elif fa[i] < -1:
            c = 3
        else:
            c = 2 if sm[i] < -1 else 1 if dry else 4
            if prev in (3, 6) and fa[i] < 0:
                temp = 6
            elif prev in (2, 5) and c != 2 and sm[i] < 0:
                temp = 5
            else:
                temp = 0
            if temp and not (prev == temp and stay >= max_recovery):
                c = temp
        stay = stay + 1 if c == prev else 1
        out[i] = prev = c
    return pd.Series(out, index=z_sm.index, name="cdi")


def compute_cdi(precip, swc, fapar=None, baseline=None, spi_lag=0):
    """Combined Drought Indicator (CDI-v2) of the European Drought Observatory.

    Cause-effect chain of agricultural drought (:cite:t:`sepulcre-canto_development_2012`,
    :cite:t:`cammalleri_revision_2021`): dry precipitation (SPI-3 < -1 or SPI-1 < -2) = watch,
    then dry soil (z < -1) = warning, then stressed vegetation (z < -1) = alert.

    precip : daily or monthly-total precipitation [mm], ideally 30 years, from any start before swc.
    swc, fapar : daily soil water (any linear unit: only the anomaly counts) and fAPAR
        (NDVI works alike). ``fapar=None``: watch and warning only.

    Returns a dekadal DataFrame: cdi (0-6), stage, spi1, spi3, z_sm, z_fapar.
    """
    spi1, spi3 = compute_spi(precip, scale=1), compute_spi(precip, scale=3)
    z_sm = dekadal_anomaly(swc, baseline)
    z_fa = None if fapar is None else dekadal_anomaly(fapar, baseline).reindex(z_sm.index)
    c = cdi(spi1, spi3, z_sm, z_fa, spi_lag)
    first = pd.DatetimeIndex(z_sm.index).to_period("M").to_timestamp()
    out = pd.DataFrame({"cdi": c, "stage": c.map(CDI_CLASSES), "spi1": spi1.reindex(first).to_numpy(),
                        "spi3": spi3.reindex(first).to_numpy(), "z_sm": z_sm})
    return out if z_fa is None else out.assign(z_fapar=z_fa)


def _monthly_mean(x, scale):
    return x.resample("MS").mean().rolling(scale, min_periods=scale).mean()


def msdi(precip, swc, scale=1):
    """Multivariate Standardized Drought Index, empirical (:cite:t:`hao_nonparametric_2014`).

    Per calendar month, the joint rank of precipitation and soil water: how many months were
    at most as wet in *both*, Gringorten plotting position, inverse normal. Negative = dry.
    The joint probability is never above the single ones, so the MSDI is shifted to the dry
    side (its mean is below 0): the SPI class limits do not carry the same frequency.
    """
    d = pd.concat([_monthly_mean(precip, scale), _monthly_mean(swc, scale)], axis=1).dropna()

    def joint(m):
        v = m.to_numpy()
        k = (v[:, None, :] >= v[None, :, :]).all(axis=2).sum(axis=1)
        return pd.Series(norm.ppf((k - 0.44) / (len(v) + 0.12)), index=m.index)
    return pd.concat([joint(m) for _, m in _by_month(d)]).sort_index().rename(f"MSDI-{scale}")


def percentile_cdi(precip, swc, pet, fapar=None, weights=None):
    """Australian Combined Drought Indicator (:cite:t:`guillory_drought_2023`).

    Monthly SPI-3, soil water, reference ET (inverted: high demand = dry) and fAPAR or NDVI
    are ranked per calendar month, averaged with weights and ranked again over all months:
    0 = driest, 1 = wettest. The default weights are the fallback in the authors' script
    (github.com/Laura-Guillory/DroughtMonitor), derived for Australia; the operational
    monitor uses weights per grid cell and month. Without fAPAR the rest is rescaled.
    """
    d = {"spi": compute_spi(precip, scale=3), "swc": _monthly_mean(swc, 1), "pet": -_monthly_mean(pet, 1)}
    if fapar is not None:
        d["fapar"] = _monthly_mean(fapar, 1)
    d = pd.DataFrame(d).dropna()
    w = pd.Series(weights or {"spi": 0.3206, "swc": 0.3218, "pet": 0.2470, "fapar": 0.1106}).reindex(d.columns)
    g = _by_month(d)
    rank = (g.rank() - 1) / g.transform("count")
    return ((rank * w).sum(axis=1) / w.sum()).rank(pct=True).rename("percentile_cdi")
