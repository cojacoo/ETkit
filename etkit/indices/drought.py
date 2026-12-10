"""Drought indices: scPDSI, SPI and SPEI.

- scPDSI: self-calibrating Palmer Drought Severity Index :cite:p:`wells_self-calibrating_2004`, on Palmer's
  monthly water balance :cite:p:`palmer_meteorological_1965`.
- SPI: :cite:t:`mckee_relationship_1993`.
- SPEI: :cite:t:`vicente-serrano_multiscalar_2010`, fitted with Pearson III (L-moments, default), gamma, or the
  log-logistic distribution of the original SPEI :cite:p:`begueria_standardized_2014`.

The first version came from the course "Climate Data: a hands-on Python course" (C. Jackisch, TU Bergakademie
Freiberg), which followed the Python package ``climate_indices`` (J. Adams, BSD-3-Clause). Results are checked
against the R package ``scPDSI``, see ``docs/science.md``.
"""

import warnings
from math import pi, sin, sqrt

import numpy as np
import pandas as pd
from scipy import special, stats

_PDSI_MIN, _PDSI_MAX = -4.0, 4.0
MM_TO_INCHES = 0.0393701


def _check_monthly_totals(**series):
    """Warn when monthly input looks like mean rates [mm d-1] instead of monthly totals [mm]."""
    for name, x in series.items():
        idx = getattr(x, "index", None)
        if not isinstance(idx, pd.DatetimeIndex) or len(idx) < 3:
            continue
        if pd.Series(idx).diff().median() >= pd.Timedelta("28D") and np.nanmax(np.asarray(x, float)) < 15:
            warnings.warn(f"{name}: monthly values below 15 mm look like mean rates [mm d-1]. "
                          "Pass monthly TOTALS [mm] (or daily data, which is summed).", stacklevel=3)


def _monthly(x):
    """Monthly totals on month starts; NaN where a month has no data."""
    return pd.Series(x, dtype=float).resample("MS").sum(min_count=1)


def _fill_with_month_mean(x):
    return x.fillna(x.groupby(x.index.month).transform("mean"))


def _from_january(p, cal_start, cal_end):
    """Record from its first January on, and the calibration years (default: all complete years)."""
    jan, dec = p.index[p.index.month == 1], p.index[p.index.month == 12]
    if len(jan) == 0 or len(dec) == 0 or dec[-1] < jan[0]:
        raise ValueError("Need at least one full calendar year of data")
    return p[jan[0]:], cal_start or jan[0].year, cal_end or dec[-1].year


# --- Palmer: water balance, Z-index, spells ----------------------------------------------------------------

def _water_balance(awc, pet, precip, evaporation="palmer", e2=None, u=9 * MM_TO_INCHES):
    """Two-layer water balance accounting (Palmer, 1965; Alley, 1984).

    ``evaporation="palmer"`` (default): the surface layer (1 inch) loses water
    at the potential rate. ``"two_stage"``: only its top ``u`` [inches] does
    (stage 1, capillary supply, :cite:t:`ritchie_model_1972`'s U); the rest
    leaves at most at the stage-2 diffusion rate ``e2`` [inches per month,
    scalar or one per month], e.g. from :func:`etkit.partition.shokri_or`.

    Monthly integral of a dry month (P < PET, net demand D = PET − P spread
    evenly over the month; stage-1 water W1 = Ss − (1 inch − u), ≥ 0):
    stage 1 lasts the fraction f1 = W1/D of the month, stage 2 the rest, so

        Ls = D                                    if W1 ≥ D
        Ls = W1 + min(e2 (1 − f1), D − W1, Ss − W1)   otherwise.

    With e2 ≥ D/month this is Palmer's Ls again. The lower layer is left as in
    Palmer (its loss is computed from Palmer's surface loss): it stands for
    root uptake, which the vapour-diffusion limit of the topsoil does not
    restrict, and the unmet surface demand is not shifted to the roots. Hence
    ET(two_stage) ≤ ET(palmer) in every month for the same state. Rain within
    a dry month that restarts stage 1 is not resolved (a monthly model).
    """
    total_months = pet.shape[0]
    if evaporation not in ("palmer", "two_stage"):
        raise ValueError(f"evaporation must be 'palmer' or 'two_stage', not {evaporation!r}")
    if evaporation == "two_stage":
        if e2 is None:
            raise ValueError("two_stage needs the stage-2 rate e2, e.g. from etkit.partition.shokri_or")
        e2 = np.broadcast_to(np.asarray(e2, dtype=np.float64), (total_months,))

    ET = np.zeros(total_months)
    PR = np.zeros(total_months)
    R = np.zeros(total_months)
    RO = np.zeros(total_months)
    PRO = np.zeros(total_months)
    L = np.zeros(total_months)
    PL = np.zeros(total_months)

    Ss_awc = min(1.0, awc)
    Su_awc = awc - Ss_awc

    S0 = awc
    Ss0 = Ss_awc
    Su0 = Su_awc

    for k in range(total_months):
        PR[k] = awc - S0
        PRO[k] = awc - PR[k]

        A = Ss0 - pet[k]
        B = precip[k] - pet[k]

        if A >= 0:
            pl_s = pet[k]
            pl_u = 0.0
        else:
            pl_s = Ss0
            pl_u = ((pet[k] - pl_s) * Su0) / awc if awc > 0 else 0.0
            if Su0 < pl_u:
                pl_u = Su0
        PL[k] = pl_s + pl_u

        if B >= 0:
            C = Ss_awc - Ss0
            if C >= B:
                Rs = B
                Ss = Ss0 + Rs
                Ru = 0.0
                Su = Su0
                ro = 0.0
            else:
                Rs = C
                Ss = Ss_awc
                D = B - Rs
                E = Su_awc - Su0
                if E > D:
                    Ru = D
                    ro = 0.0
                else:
                    Ru = E
                    ro = D - Ru
                Su = Su0 + Ru
            Ls = 0.0
            Lu = 0.0
            et = pet[k]
            ro_k = ro
        else:
            if Ss0 >= abs(B):
                Ls = abs(B)
                Ss = Ss0 - Ls
                Lu = 0.0
                Su = Su0
            else:
                Ls = Ss0
                Ss = 0.0
                Lu = min(((abs(B) - Ls) * Su0) / awc if awc > 0 else 0.0, Su0)
                Su = Su0 - Lu
            if evaporation == "two_stage":
                w1 = max(Ss0 - (Ss_awc - u), 0.0)        # stage-1 water left
                if w1 < abs(B):
                    Ls = w1 + min(e2[k] * (1 - w1 / abs(B)), abs(B) - w1, Ss0 - w1)
                    Ss = Ss0 - Ls
            Rs = 0.0
            Ru = 0.0
            ro_k = 0.0
            et = precip[k] + Ls + Lu

        R[k] = Rs + Ru
        L[k] = Ls + Lu
        ET[k] = et
        RO[k] = ro_k

        S0 = Ss + Su
        Ss0 = Ss
        Su0 = Su

    return ET, PR, R, RO, PRO, L, PL


def _z_index(P, PET, ET, PR, R, RO, PRO, L, PL, start_year, cal_start, cal_end):
    """Palmer's moisture anomaly index Z of monthly series that start in January of ``start_year``."""
    month = np.arange(len(P)) % 12
    cal = slice((cal_start - start_year) * 12, (cal_end - start_year + 1) * 12)

    def mean(x):
        return np.array([x[cal][month[cal] == m].mean() for m in range(12)])

    def coefficient(actual, potential):
        a, p = mean(actual), mean(potential)
        return np.where(p == 0, np.where(a == 0, 1.0, 0.0), a / np.where(p == 0, 1, p))[month]

    d = P - (coefficient(ET, PET) * PET + coefficient(R, PR) * PR + coefficient(RO, PRO) * PRO
             - coefficient(L, PL) * PL)
    D = mean(np.abs(d))
    K = 1.5 * np.log10(((mean(PET) + mean(R) + mean(RO)) / (mean(P) + mean(L)) + 2.8) / D) + 0.5
    return (17.67 * K / (D * K).sum())[month] * d


_PALMER_MB = (0.309, 2.691)          # (m, b) that give Palmer's own duration factors 0.897 and 1/3


def _duration_factors(z, wet):
    """Duration factors (m, b) of a wet or dry spell (Wells et al. 2004): X_t = b/(m+b) X_(t-1) + Z_t/(m+b).

    Line through the most extreme sums of the Z-index over 3 to 48 months, scaled to an index of 4. Wet
    extremes more than 25 % above the 98th percentile are left out; the longest spans are dropped until
    the points lie on a line (r >= 0.85)."""
    sign = 1 if wet else -1
    months = np.array([n for n in (3, 6, 9, 12, 18, 24, 30, 36, 42, 48) if n <= len(z)])

    def extreme(x):
        if not wet:
            return x.min()
        x = np.sort(x)
        return x[(x > 0) & (x / x[int(len(x) * 0.98)] < 1.25)].max(initial=0)

    sums = np.array([extreme(np.convolve(z, np.ones(n), "valid")) for n in months])
    n = len(months)
    while n > 4 and not sign * np.corrcoef(months[:n], sums[:n])[0, 1] >= 0.85:
        n -= 1
    slope = np.polyfit(months[:n], sums[:n], 1)[0]
    intercept = sign * np.max(sign * (sums[:n] - slope * months[:n]))
    m, b = slope / (sign * _PDSI_MAX), intercept / (sign * _PDSI_MAX)
    if not (m >= 0 and b > 0):
        warnings.warn(f"scPDSI: no plausible duration factors for {'wet' if wet else 'dry'} spells (record too "
                      "short?); Palmer's fixed ones are used.", stacklevel=2)
        return _PALMER_MB
    return m, b


def _pmdi(probability, X1, X2, X3):
    if X3 == 0:
        return X2 if abs(X2) > abs(X1) else X1
    if 0 < probability < 100:
        PRO = probability / 100.0
        if X3 <= 0:
            return (1.0 - PRO) * X3 + PRO * X1
        else:
            return (1.0 - PRO) * X3 + PRO * X2
    return X3


def _spells(z, wet, dry):
    """The PDSI's wet and dry spells with separate duration factors ``wet`` and ``dry`` (m, b).

    x1, x2: a wet and a dry spell that may be starting; x3: the established one. While it is undecided
    which of them holds, both are kept, and the months are filled backwards once a spell is established.
    Returns PDSI, PHDI and PMDI."""
    n = len(z)
    X, X3, PMDI = np.zeros(n), np.zeros(n), np.zeros(n)
    x1 = x2 = x3 = v = 0.0
    undecided = []                                  # (x1, x2) of the last months

    def fill_back(k, x):
        while undecided:
            k -= 1
            w, d = undecided.pop()
            x, other = (w, d) if x > 0 else (d, w)
            x = X[k] = x if x != 0 else other

    step = lambda x, zk, mb: mb[1] / sum(mb) * x + zk / sum(mb)
    for k, zk in enumerate(z):
        new, v_new, prob, goes_on = 0.0, 0.0, 0.0, False
        if x3 != 0:
            mb, sign = (wet, 1) if x3 > 0 else (dry, -1)
            new = step(x3, zk, mb)
            need = sum(mb) * (sign * 0.5 - mb[1] / sum(mb) * x3) + v       # what would end the spell
            v_new = zk - sign * mb[0] * 0.5 + sign * min(sign * v, 0)      # what has come towards it
            if sign * v_new > 0:
                v_new, goes_on = 0.0, True
            else:
                prob = min(100 * v_new / need, 100.0)
                if prob == 100:
                    new = v_new = 0.0
        if goes_on:
            x1 = x2 = 0.0
            X[k] = new
            undecided.clear()
        else:
            x1, x2 = max(step(x1, zk, wet), 0.0), min(step(x2, zk, dry), 0.0)
            if new == 0 and x1 >= 0.5:
                fill_back(k, x1)
                X[k], new, x1 = x1, x1, 0.0
            elif new == 0 and x2 <= -0.5:
                fill_back(k, x2)
                X[k], new, x2 = x2, x2, 0.0
            elif new == 0 and (x1 == 0 or x2 == 0):
                X[k] = x1 + x2
                fill_back(k, X[k])
            else:
                undecided.append((x1, x2))
                X[k] = new
        x3, v = new, v_new
        X3[k], PMDI[k] = x3, _pmdi(prob, x1, x2, x3)
    return X, np.where(X3 == 0, X, X3), PMDI


def _self_calibrate(z, cal_start_year, cal_end_year, input_start_year):
    """scPDSI, PHDI, PMDI and the Z-index after :cite:t:`wells_self-calibrating_2004`: duration factors from
    the record, then Z scaled so that the 2nd and 98th percentile of the index are -4 and +4."""
    cal = slice((cal_start_year - input_start_year) * 12, (cal_end_year - input_start_year + 1) * 12)
    wet, dry = _duration_factors(z[cal], True), _duration_factors(z[cal], False)
    lo, hi = np.quantile(_spells(z, wet, dry)[0][cal], [0.02, 0.98], method="inverted_cdf")
    z = np.where(z >= 0, z * (_PDSI_MAX / hi if hi > 0 else 1), z * (_PDSI_MIN / lo if lo < 0 else 1))
    return (*_spells(z, wet, dry), z)


def _monthly_e2(e2, index):
    """Stage-2 rate [mm/d, number or Series] -> mm per month on ``index`` (month starts)."""
    if isinstance(e2, pd.Series):
        months = index.to_period("M")
        e2 = e2.groupby(e2.index.to_period("M")).mean().reindex(months)
        e2 = e2.fillna(e2.groupby(months.month).transform("mean")).to_numpy()
    return np.asarray(e2, dtype=np.float64) * index.days_in_month.to_numpy()


def _bridge_gaps(p):
    """Monthly precipitation with gaps set to the calendar month's mean, and the mask of the gaps.

    The soil-water state needs a value in every month. A zero would invent a drought; the mean says
    "nothing unusual". The caller sets its results for the gap months to NaN.
    """
    gap = p.isna()
    if gap.any():
        warnings.warn(f"{int(gap.sum())} month(s) without precipitation: taken as average for the soil-water state, "
                      "NaN in the result. The following months (up to about a year) are less certain.", stacklevel=3)
    return _fill_with_month_mean(p), gap


def compute_scpdsi(prcp, pet, awc_mm=100, calibration_start_year=None, calibration_end_year=None,
                   evaporation="palmer", e2=None, u_mm=9.0):
    """Self-calibrating PDSI after :cite:t:`wells_self-calibrating_2004`, from daily or monthly data.

    Duration factors and the range of ``scpdsi``, ``phdi``, ``pmdi`` and ``zindex`` come from the record;
    ``pdsi`` has Palmer's fixed factors. The last months are provisional: a value can change until it is
    clear which spell it belongs to.

    Parameters
    ----------
    prcp, pet: pandas.Series
        Precipitation and reference ET [mm], daily or monthly totals. Months without precipitation are NaN
        in the result (see :func:`palmer_water_balance`).
    awc_mm: float
        Available water capacity [mm].
    calibration_start_year, calibration_end_year: int, optional
        Default: all complete years.
    evaporation, e2, u_mm:
        Evaporation of the surface layer, see :func:`palmer_water_balance`.

    Returns
    -------
    pandas.DataFrame with scpdsi, pdsi, phdi, pmdi and zindex per month.
    """
    _check_monthly_totals(prcp=prcp, pet=pet)
    p, cal_start, cal_end = _from_january(_monthly(prcp), calibration_start_year, calibration_end_year)
    p, gap = _bridge_gaps(p)
    e = _fill_with_month_mean(_monthly(pet).reindex(p.index))
    e2 = None if e2 is None else _monthly_e2(e2, p.index) * MM_TO_INCHES
    p_in, e_in = p.to_numpy() * MM_TO_INCHES, e.to_numpy() * MM_TO_INCHES
    balance = _water_balance(awc_mm * MM_TO_INCHES, e_in, p_in, evaporation, e2, u_mm * MM_TO_INCHES)
    year0 = p.index[0].year
    z = _z_index(p_in, e_in, *balance, year0, cal_start, cal_end)
    scpdsi, phdi, pmdi, z_calibrated = _self_calibrate(z, cal_start, cal_end, year0)
    pdsi = _spells(z, _PALMER_MB, _PALMER_MB)[0]
    return pd.DataFrame({"scpdsi": scpdsi, "pdsi": pdsi, "phdi": phdi, "pmdi": pmdi, "zindex": z_calibrated},
                        index=p.index).mask(gap)


def palmer_water_balance(prcp, pet, awc_mm=100, evaporation="palmer", e2=None, u_mm=9.0):
    """The monthly two-layer water balance inside PDSI/scPDSI, in mm.

    Palmer (1965) as in :func:`compute_scpdsi`: a surface layer of 1 inch
    (25.4 mm) and an underlying layer holding the rest of ``awc_mm``; the
    surface layer loses water at the potential rate, the lower layer in
    proportion to its relative storage. Daily input is summed to calendar
    months.

    Returns a DataFrame [mm per month]: precip, pet, aet (Palmer's actual ET),
    recharge, runoff, loss, and storage (soil water at the start of the month,
    0 … awc_mm). Months without precipitation count as average for the state and are NaN in the
    result. Palmer's AET can be compared with any ETkit AET method, and
    the storage with observed soil moisture.

    ``evaporation="two_stage"`` limits the surface layer after its top
    ``u_mm`` [mm] (stage 1, default 9 mm, Ritchie 1972) to the stage-2 rate
    ``e2`` [mm/d, number or daily/monthly Series], e.g.
    ``etkit.partition.shokri_or(tmean, rh)`` (Shokri & Or 2011). The lower
    layer is unchanged. Monthly integration: see ``_water_balance``.
    """
    _check_monthly_totals(prcp=prcp, pet=pet)
    p, gap = _bridge_gaps(_monthly(prcp))
    e = _fill_with_month_mean(_monthly(pet).reindex(p.index))
    et_, pr, r, ro, pro, loss, pl = _water_balance(awc_mm * MM_TO_INCHES, e.to_numpy() * MM_TO_INCHES,
                                                   p.to_numpy() * MM_TO_INCHES, evaporation,
                                                   None if e2 is None else _monthly_e2(e2, p.index) * MM_TO_INCHES,
                                                   u_mm * MM_TO_INCHES)
    mm = 1 / MM_TO_INCHES
    return pd.DataFrame({"precip": p, "pet": e, "aet": et_ * mm, "recharge": r * mm, "runoff": ro * mm,
                         "loss": loss * mm, "storage": pro * mm}, index=p.index).mask(gap)


# --- SPI and SPEI ------------------------------------------------------------------------------------------

def _lmoments(x):
    """Sample L-moments l1, l2 and L-skewness t3 :cite:p:`hosking_regional_1997`."""
    x = np.sort(x)
    n, i = len(x), np.arange(len(x))
    b0, b1, b2 = x.mean(), (i / (n - 1) * x).mean(), (i * (i - 1) / ((n - 1) * (n - 2)) * x).mean()
    l2 = 2 * b1 - b0
    return b0, l2, (6 * b2 - 6 * b1 + b0) / l2


def _cdf_gamma(x, sample):
    """Gamma distribution, maximum likelihood approximation of Thom (1958)."""
    sample = sample[sample > 0]
    a = np.log(sample.mean()) - np.log(sample).mean()
    shape = (1 + np.sqrt(1 + 4 * a / 3)) / (4 * a)
    return stats.gamma.cdf(x, shape, scale=sample.mean() / shape)


def _cdf_pearson(x, sample):
    """Pearson type III from L-moments :cite:p:`hosking_regional_1997`."""
    l1, l2, t3 = _lmoments(sample)
    t = abs(t3)
    if t < 1e-6:
        return stats.norm.cdf(x, l1, l2 * sqrt(pi))
    if t < 1 / 3:
        s = 3 * pi * t ** 2
        alpha = (1 + 0.2906 * s) / (s + 0.1882 * s ** 2 + 0.0442 * s ** 3)
    else:
        s = 1 - t
        alpha = ((0.36067 * s - 0.59567 * s ** 2 + 0.25361 * s ** 3)
                 / (1 - 2.78861 * s + 2.56096 * s ** 2 - 0.77045 * s ** 3))
    scale = sqrt(pi * alpha) * l2 * np.exp(special.gammaln(alpha) - special.gammaln(alpha + 0.5))
    return stats.pearson3.cdf(x, np.sign(t3) * 2 / sqrt(alpha), l1, scale)


def _cdf_loglogistic(x, sample):
    """Log-logistic from L-moments (Beguería et al. 2014), written as generalised logistic."""
    l1, l2, t3 = _lmoments(sample)
    k = -t3 if abs(t3) > 1e-6 else 1e-6
    alpha = l2 * sin(k * pi) / (k * pi)
    xi = l1 - alpha * (1 / k - pi / sin(k * pi))
    return special.expit(-np.log(np.maximum(1 - k * (x - xi) / alpha, 1e-300)) / k)


_CDF = {"gamma": _cdf_gamma, "pearson": _cdf_pearson, "log-logistic": _cdf_loglogistic}


def _standardise(x, scale, distribution, cal_start, cal_end, name):
    """Sums over ``scale`` months -> normal scores per calendar month, limited to +-3.09."""
    if distribution not in _CDF:
        raise ValueError(f"distribution must be one of {list(_CDF)}, not {distribution!r}")
    x = x.rolling(scale).sum() if scale > 1 else x
    out = pd.Series(np.nan, x.index, name=f"{name}-{scale}")
    for m in range(1, 13):
        now = x[x.index.month == m].dropna()
        sample = now[(now.index.year >= cal_start) & (now.index.year <= cal_end)].to_numpy()
        if (sample != 0).sum() < 4:
            continue
        dry = (sample == 0).mean()                                   # a month without rain is the driest case
        cdf = np.where(now <= 0, 0.0, _CDF[distribution](now.to_numpy(), sample))
        out[now.index] = stats.norm.ppf(dry + (1 - dry) * cdf).clip(-3.09, 3.09)
    return out


def compute_spi(prcp, scale=3, distribution="gamma", calibration_start_year=None, calibration_end_year=None):
    """Standardized Precipitation Index :cite:p:`mckee_relationship_1993`.

    Parameters
    ----------
    prcp: pandas.Series
        Precipitation [mm], daily or monthly totals.
    scale: int
        Number of months that are summed.
    distribution: str
        'gamma' (default) or 'pearson'.
    calibration_start_year, calibration_end_year: int, optional
        Default: all complete years.

    Returns
    -------
    pandas.Series, one value per month from the first January on.
    """
    _check_monthly_totals(prcp=prcp)
    if distribution == "log-logistic":
        raise ValueError("SPI: distribution must be 'gamma' or 'pearson'")
    p, *cal = _from_january(_monthly(prcp).clip(lower=0), calibration_start_year, calibration_end_year)
    return _standardise(p, scale, distribution, *cal, "SPI")


def compute_spei(prcp, pet, scale=3, distribution="pearson", calibration_start_year=None,
                 calibration_end_year=None):
    """Standardized Precipitation-Evapotranspiration Index :cite:p:`vicente-serrano_multiscalar_2010`.

    Parameters
    ----------
    prcp, pet: pandas.Series
        Precipitation and reference ET [mm], daily or monthly totals.
    scale: int
        Number of months that are summed.
    distribution: str
        'pearson' (default), 'gamma' or 'log-logistic'.
    calibration_start_year, calibration_end_year: int, optional
        Default: all complete years.

    Returns
    -------
    pandas.Series, one value per month from the first January on.
    """
    _check_monthly_totals(prcp=prcp, pet=pet)
    p, *cal = _from_january(_monthly(prcp), calibration_start_year, calibration_end_year)
    e = _fill_with_month_mean(_monthly(pet).reindex(p.index))
    # ponytail: 1000 mm keep P - PET positive for the gamma distribution; the others do not depend on it
    return _standardise(p - e + 1000, scale, distribution, *cal, "SPEI")
