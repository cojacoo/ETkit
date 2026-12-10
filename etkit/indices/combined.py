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


def _cdi4(prev, dry, wet, sm, fa):
    """Next CDI stage, table 2a of the CDI v4.1.1 factsheet. ``wet``: SPI-1 > 0.5 and SPI-3 > 0."""
    low = lambda z, stage, temporary, over: stage if z <= -0.5 else temporary if z <= 0 else over
    dry_soil, stressed = sm <= -1, fa <= -1
    if prev in (0, 4):                                    # a new event
        if stressed and (dry or dry_soil):
            return 3
        return (2 if dry or not wet else 0) if dry_soil else 1 if dry else 0
    if stressed:
        return 3
    base = 2 if dry_soil else 1 if dry else 4             # the stage without memory
    if prev == 3:
        return low(fa, 3, 6, base)
    if prev == 2 and not dry_soil:
        return low(sm, 2, 5, base)
    return base


def _cdi2(prev, dry, sm, fa, stay, max_recovery):
    """Next CDI stage, CDI-v2 (:cite:t:`cammalleri_revision_2021`, Fig. 4)."""
    if prev in (0, 4):                                    # new event: precipitation must be dry
        return 0 if not dry else 3 if fa < -1 else 2 if sm < -1 else 1
    if fa < -1:
        return 3
    c = 2 if sm < -1 else 1 if dry else 4
    temp = 6 if prev in (3, 6) and fa < 0 else 5 if prev in (2, 5) and c != 2 and sm < 0 else 0
    return temp if temp and not (prev == temp and stay >= max_recovery) else c


def cdi(spi1, spi3, z_sm, z_fapar=None, spi_lag=0, max_recovery=4, version=4, snow=None, off_season=None):
    """Classify the Combined Drought Indicator of the European Drought Observatory.

    - spi1, spi3 : monthly SPI-1 and SPI-3.
    - z_sm, z_fapar : dekadal soil-moisture and fAPAR anomalies (:func:`dekadal_anomaly`).
      Without fAPAR the stages 3 (alert) and 6 cannot occur.
    - spi_lag : 0 = a dekad sees the SPI of its own month (hindsight); 1 = of the previous
      month (what is known in real time). EDO uses the last 30 and 90 days instead.
    - version : 4 = the operational CDI v4.1 (:cite:t:`edo_cdi_2026`), 2 = the published CDI-v2
      (:cite:t:`cammalleri_revision_2021`). Version 4 also ignores negative fAPAR anomalies when
      SPI-1 > 1 (too wet).
    - snow : dekadal, True = snow on the ground: soil and fAPAR anomalies are ignored.
    - off_season : dekadal, True = no crop on the field: fAPAR anomalies are ignored.
    - max_recovery : version 2 only, longest stay in stage 5 or 6 [dekads]. The paper gives the limit of
      4 but not what follows; here the class that a full return to normal (z >= 0) would give.

    Returns a Series of stages 0-6 (see ``CDI_CLASSES``). Dekads with missing input are NaN
    and the next one continues from the last known stage.
    """
    if version not in (2, 4):
        raise ValueError(f"version must be 4 or 2, not {version!r}")
    month = pd.PeriodIndex(z_sm.index, freq="M") - spi_lag
    on_month = lambda s: pd.Series(s.to_numpy(), index=pd.PeriodIndex(s.index, freq="M")).reindex(month).to_numpy()
    flag = lambda m: False if m is None else m.reindex(z_sm.index).eq(True).to_numpy()
    s1, s3 = on_month(spi1), on_month(spi3)
    sm = z_sm.to_numpy(float)
    fa = np.ones(len(sm)) if z_fapar is None else z_fapar.reindex(z_sm.index).to_numpy(float)
    ignored = 1.0                                         # an ignored anomaly counts as normal
    sm = np.where(flag(snow), ignored, sm)
    fa = np.where(flag(snow) | np.asarray(flag(off_season)), ignored, fa)
    if version == 4:
        fa = np.where((s1 > 1) & (fa < 0), ignored, fa)

    out, prev, stay = np.full(len(sm), np.nan), 0, 0
    for i in range(len(sm)):
        if np.isnan([s1[i], s3[i], sm[i], fa[i]]).any():
            continue
        if version == 4:
            c = _cdi4(prev, s3[i] <= -1 or s1[i] <= -2, s1[i] > 0.5 and s3[i] > 0, sm[i], fa[i])
        else:
            c = _cdi2(prev, s3[i] < -1 or s1[i] < -2, sm[i], fa[i], stay, max_recovery)
        stay = stay + 1 if c == prev else 1
        out[i] = prev = c
    return pd.Series(out, index=z_sm.index, name="cdi")


def compute_cdi(precip, swc, fapar=None, baseline=None, spi_lag=0, version=4, snow=None, off_season=None):
    """Combined Drought Indicator (CDI) of the European Drought Observatory.

    Cause-effect chain of agricultural drought (:cite:t:`sepulcre-canto_development_2012`): dry
    precipitation (SPI-3 <= -1 or SPI-1 <= -2) = watch, then dry soil (z <= -1) = warning, then stressed
    vegetation (z <= -1) = alert. The default is the operational version 4.1 (:cite:t:`edo_cdi_2026`), where
    dry soil can also start an event without dry precipitation; ``version=2`` is
    :cite:t:`cammalleri_revision_2021`.

    - precip : daily or monthly-total precipitation [mm], ideally 30 years, from any start before swc.
    - swc, fapar : daily soil water (any linear unit: only the anomaly counts) and fAPAR
      (NDVI works alike). ``fapar=None``: watch and warning only.
    - snow, off_season : daily True/False: snow on the ground; no crop on the field. A dekad counts
      when most of its days do. EDO uses satellite snow and crop maps.

    Returns a dekadal DataFrame: cdi (0-6), stage, spi1, spi3, z_sm, z_fapar.
    """
    spi1, spi3 = compute_spi(precip, scale=1), compute_spi(precip, scale=3)
    z_sm = dekadal_anomaly(swc, baseline)
    z_fa = None if fapar is None else dekadal_anomaly(fapar, baseline).reindex(z_sm.index)
    mask = lambda m: None if m is None else dekadal(m.astype(float)) > 0.5
    c = cdi(spi1, spi3, z_sm, z_fa, spi_lag, version=version, snow=mask(snow), off_season=mask(off_season))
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
