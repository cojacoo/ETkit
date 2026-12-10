"""Evaluation against observations and driver importance.

>>> et.inspection.evaluate({"PT": et.PET("priestley_taylor"), ...}, X, y_obs)
>>> et.inspection.elasticity(et.PET("pm_fao56"), X)
>>> et.inspection.permutation_importance(et.AET("evap_19"), X, y_obs, block="Y")
>>> et.inspection.water_gate(et_obs, pet, soil_water)   # below which soil water does ET fall?

For stateless (PET) estimators ``sklearn.inspection.permutation_importance``
also works; for bucket models use the blocked version here, which shuffles
whole blocks (default: years) and so keeps the seasonal sequence inside
each block.
"""

import numpy as np
import pandas as pd

from .forcing.standard import COLUMNS

TEMPERATURES = {"tmean", "tmax", "tmin"}


def _ok(sim, obs):
    sim, obs = np.asarray(sim, float), np.asarray(obs, float)
    m = np.isfinite(sim) & np.isfinite(obs)
    return sim[m], obs[m]


def kge(sim, obs):
    """Kling-Gupta efficiency :cite:p:`gupta_decomposition_2009`."""
    s, o = _ok(sim, obs)
    r = np.corrcoef(s, o)[0, 1]
    return 1 - np.sqrt((r - 1) ** 2 + (s.std() / o.std() - 1) ** 2 + (s.mean() / o.mean() - 1) ** 2)


def nse(sim, obs):
    """Nash-Sutcliffe efficiency."""
    s, o = _ok(sim, obs)
    return 1 - np.sum((s - o) ** 2) / np.sum((o - o.mean()) ** 2)


def metrics(sim, obs):
    """KGE, NSE, r, RMSE, mean bias and relative bias [%] on finite pairs."""
    s, o = _ok(sim, obs)
    return pd.Series(dict(
        KGE=kge(s, o), NSE=nse(s, o), r=np.corrcoef(s, o)[0, 1],
        RMSE=np.sqrt(np.mean((s - o) ** 2)), bias=np.mean(s - o),
        pbias=100 * (s.sum() - o.sum()) / o.sum(), n=len(s)))


def evaluate(estimators, X, y, train=None):
    """Metrics table for several estimators.

    estimators: dict {label: estimator}. If ``train`` (a boolean mask or a
    slice of X's index) is given, each estimator is fitted there first and
    scored on the remaining steps; otherwise scored as given.
    Returns a DataFrame, one row per estimator.
    """
    y = pd.Series(np.asarray(y, float), index=X.index)
    test = np.ones(len(X), bool)
    if train is not None:
        mask = pd.Series(False, index=X.index)
        mask.loc[train] = True
        test = ~mask.to_numpy()
    rows = {}
    for label, est in estimators.items():
        if train is not None:
            est.fit(X, y.where(mask))  # NaN outside the training period is ignored
        sim = est.predict(X)
        rows[label] = metrics(sim[test], y.to_numpy()[test])
    return pd.DataFrame(rows).T


def consistent(Xa, base):
    """Keep dependent inputs consistent after drivers of ``base`` were changed in ``Xa``.

    - tmax and tmin move with tmean (diurnal range kept);
    - vapour pressure ea is the conserved humidity variable: if ea or the temperature
      changed, rh follows from ea and T; if only rh changed, ea follows from rh and T;
    - sunshine duration n scales with radiation rs.

    Used by :func:`elasticity` and :func:`scale_importance`.
    """
    from .meteo_utils import calc_e0
    Xa = Xa.copy()
    changed = lambda c: c in Xa and c in base and not np.allclose(Xa[c], base[c], equal_nan=True)
    if changed("tmean"):
        for t in ("tmax", "tmin"):
            if t in base:
                Xa[t] = base[t] + (Xa["tmean"] - base["tmean"])
    if "ea" in Xa and "rh" in Xa:
        if changed("ea") or changed("tmean"):
            Xa["rh"] = (100 * Xa["ea"] / calc_e0(Xa["tmean"])).clip(1, 100)
        elif changed("rh"):
            Xa["ea"] = Xa["rh"] / 100 * calc_e0(Xa["tmean"])
    if changed("rs") and "n" in base:
        Xa["n"] = (base["n"] * Xa["rs"] / base["rs"]).where(base["rs"] > 0, base["n"])
    Xa.attrs = base.attrs
    return Xa


def elasticity(estimator, X, drivers=None, delta=0.01, dt=1.0):
    """Sensitivity of the mean prediction to each driver.

    For most drivers the elasticity (ΔET/ET)/(ΔX/X) under a relative change
    ``delta``. Temperature (°C has no meaningful ratio) gets the relative change
    of ET per ``dt`` kelvin instead [K-1]; tmean, tmax and tmin are shifted
    together and reported once as "tmean". Dependent inputs are kept
    consistent (:func:`consistent`: rh follows ea, n follows rs), so a humidity
    elasticity is meaningful whether the method reads rh or ea.
    0 means the method does not use the driver. Central differences.
    """
    drivers = drivers or [c for c in X.columns if c in COLUMNS and c != "pet"]
    if "tmean" in drivers:
        drivers = [c for c in drivers if c not in ("tmax", "tmin")]
    base = np.nanmean(estimator.predict(X))
    out = {}
    for c in drivers:
        up, dn = X.copy(), X.copy()
        if c in TEMPERATURES:
            for t in TEMPERATURES & set(X.columns):  # shift all temperatures together
                up[t], dn[t] = X[t] + dt, X[t] - dt
            denom = 2 * dt
        else:
            up[c], dn[c] = X[c] * (1 + delta), X[c] * (1 - delta)
            denom = 2 * delta
        up, dn = consistent(up, X), consistent(dn, X)
        d = np.nanmean(estimator.predict(up)) - np.nanmean(estimator.predict(dn))
        out[c] = d / base / denom
    return pd.Series(out, name="elasticity")


def permutation_importance(estimator, X, y, block="Y", n_repeats=5, scoring=kge,
                           columns=None, random_state=0):
    """Drop in score when one driver's blocks are shuffled.

    Blocks are periods of length ``block`` (pandas period alias, default
    "Y" = calendar years; "M" for months). Within a block the time order is kept, so storage models still see
    realistic sequences. Returns a DataFrame with mean and std per driver.
    """
    rng = np.random.default_rng(random_state)
    columns = columns or [c for c in X.columns if c in COLUMNS]
    ref = scoring(estimator.predict(X), y)
    groups = X.index.to_period(block)
    labels = np.unique(groups)
    drops = {}
    for c in columns:
        d = []
        for _ in range(n_repeats):
            perm = dict(zip(labels, rng.permutation(labels)))
            vals = []
            for g in labels:  # ponytail: blocks of unequal length are cut/padded with NaN
                src = X[c].to_numpy()[groups == perm[g]]
                n = int((groups == g).sum())
                vals.append(np.resize(np.r_[src, np.full(max(n - len(src), 0), np.nan)], n))
            Xp = X.copy()
            Xp[c] = _assemble(groups, labels, vals)
            d.append(ref - scoring(estimator.predict(Xp), y))
        drops[c] = (np.mean(d), np.std(d))
    return pd.DataFrame(drops, index=["importance_mean", "importance_std"]).T.sort_values(
        "importance_mean", ascending=False)


def _assemble(groups, labels, vals):
    out = np.empty(len(groups))
    for g, v in zip(labels, vals):
        out[groups == g] = v
    return out


# ---------------------------------------------------------------------------
# Time-scale resolved importance and interactions
# ---------------------------------------------------------------------------

BOUNDS = {"precip": (0, None), "rs": (0, None), "wind": (0, None), "ppfd": (0, None), "n": (0, None),
          "rh": (1, 100), "fapar": (0, 1), "ea": (0.01, None), "swc": (0, None)}


def scale_components(x, windows=("M",)):
    """Split a series into time-scale components that add up to ``x``.

    Nested calendar-block means (pandas period aliases, increasing: "D" day,
    "W" week, "M" month) separate the fast components: the deviation from
    the block mean is the component below that block. The slowest block
    means are split into the mean seasonal cycle (mean per calendar month)
    and the remaining anomalies (unusual months, differences between years).
    Block means are exact projections, so removing a component from a series
    and decomposing it again leaves that component at zero.

    - daily data, ``("M",)``: "day-to-day" (within the month), "seasonal cycle", "anomalies";
    - half-hourly data, ``("D", "M")``: adds "diurnal" (within the day);
    - monthly data, ``()``: "seasonal cycle", "anomalies".
    """
    x = pd.Series(x, dtype=float)
    names = {"D": "diurnal", "W": "within-week", "M": "day-to-day"}
    out, prev = {}, x
    for w in windows:
        m = prev.groupby(prev.index.to_period(w)).transform("mean")
        out[names.get(w, f"< {w}")] = prev - m
        prev = m
    clim = prev.groupby(prev.index.month).transform("mean")
    out["seasonal cycle"] = clim
    out["anomalies"] = prev - clim
    return pd.DataFrame(out)


def variance_cascade(x, windows=("M",)):
    """Share of the variance of ``x`` in each time-scale component (:func:`scale_components`)."""
    c = scale_components(x, windows).dropna()
    return (c.var() / c.sum(axis=1).var()).rename("variance share")


def _ablate(X, cols, component, windows):
    Xa = X.copy()
    for c in cols:
        new = X[c] - scale_components(X[c], windows)[component]
        lo, hi = BOUNDS.get(c, (None, None))
        Xa[c] = new.clip(lo, hi)
    Xa.attrs = X.attrs
    return Xa


def scale_importance(model, X, drivers, windows=("M",), interactions=False, keep_consistent=True):
    """Which driver variability drives the model output at which time scale?

    For every driver and every time-scale component (:func:`scale_components`),
    the driver's component is removed (e.g. its day-to-day fluctuations, or its
    seasonal cycle) and the model is run again. Importance is the share of
    the output's variance at that scale that is lost:

    S = Var(y_c − y'_c) / Var(y_c)

    0: the driver's variability at this scale does not matter (or the method
    does not use it); 1: removing it removes all of the output's variability at
    that scale. S can exceed 1 when the removal creates new, compensating
    variability (non-linear methods, clipping). Dependent inputs are kept
    consistent (:func:`consistent`) unless ``keep_consistent=False``.
    With ``interactions=True`` pairs are removed together, and
    I = S_jk − S_j − S_k > 0 means synergy (the pair matters more together),
    < 0 redundancy or compensation.

    ``model``: an estimator with ``predict`` or a callable ``f(X) -> Series``.
    Returns a DataFrame (driver × component); with interactions also a dict
    {component: DataFrame (driver × driver)}.
    """
    f = model.predict if hasattr(model, "predict") else model
    run = lambda Xin: pd.Series(np.asarray(f(consistent(Xin, X) if keep_consistent else Xin), float),
                                index=Xin.index)
    y = run(X)
    yc = scale_components(y, windows)
    comps = list(yc.columns)
    S, cache = {}, {}
    for c in comps:
        for d in drivers:
            ya = scale_components(run(_ablate(X, [d], c, windows)), windows)[c]
            var = yc[c].var()
            S[(d, c)] = (yc[c] - ya).var() / var if var > 1e-12 else np.nan
    imp = pd.Series(S).unstack()[comps].reindex(drivers)
    if not interactions:
        return imp
    inter = {}
    for c in comps:
        m = pd.DataFrame(np.nan, index=drivers, columns=drivers)
        var = yc[c].var()
        for i, a in enumerate(drivers):
            for b in drivers[i + 1:]:
                if var <= 1e-12:
                    continue
                ya = scale_components(run(_ablate(X, [a, b], c, windows)), windows)[c]
                m.loc[a, b] = m.loc[b, a] = (yc[c] - ya).var() / var - imp.loc[a, c] - imp.loc[b, c]
        inter[c] = m
    return imp, inter


def observed_importance(y, X, drivers, windows=("M",), test=None, components=None, n_repeats=5,
                        interactions=True, random_state=0):
    """Which drivers carry information about *observed* ET at which time scale?

    Model-free counterpart of :func:`scale_importance`. Target and drivers are
    split into the same time-scale components; for each component a gradient
    boosting model (lightgbm if installed, else scikit-learn) learns
    y_c ~ drivers_c on the training period and is scored on the ``test`` period
    (default: the last third of the record):

    - r2: test R² per component (how predictable that scale is from the drivers),
    - importance: drop in test R² when a driver is permuted,
    - interactions: I = drop(j, k permuted together) − drop(j) − drop(k), as in
      :func:`scale_importance` (< 0: redundant/correlated drivers, > 0: synergy).

    ``components``: default all except "seasonal cycle": the climatological cycle
    repeats every year, so it is trivially predictable and its drivers (radiation,
    temperature, ...) are collinear and cannot be told apart from data.
    """
    from sklearn.metrics import r2_score
    try:
        from lightgbm import LGBMRegressor
        make = lambda: LGBMRegressor(n_estimators=300, learning_rate=0.05, num_leaves=15,
                                     min_child_samples=40, subsample=0.8, subsample_freq=1,
                                     random_state=random_state, verbose=-1)
    except ImportError:
        from sklearn.ensemble import HistGradientBoostingRegressor
        make = lambda: HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, random_state=random_state)
    rng = np.random.default_rng(random_state)
    yc = scale_components(y, windows)
    Xc = {d: scale_components(X[d], windows) for d in drivers}
    comps = components or [c for c in yc.columns if c != "seasonal cycle"]
    idx = pd.Series(y).dropna().index
    test = test or slice(idx[int(len(idx) * 2 / 3)], None)
    r2, imp, inter = {}, {}, {}
    for c in comps:
        data = pd.DataFrame({d: Xc[d][c] for d in drivers}).assign(_y=yc[c]).dropna()
        tr, te = data.drop(data.loc[test].index), data.loc[test]
        if len(tr) < 50 or len(te) < 20:
            continue
        mdl = make().fit(tr[drivers], tr["_y"])
        base = r2_score(te["_y"], mdl.predict(te[drivers]))

        def drop(cols):
            d = []
            for _ in range(n_repeats):
                Xp = te[drivers].copy()
                Xp[cols] = Xp[cols].to_numpy()[rng.permutation(len(Xp))]
                d.append(base - r2_score(te["_y"], mdl.predict(Xp)))
            return np.mean(d)
        r2[c] = base
        imp[c] = pd.Series({d: drop([d]) for d in drivers})
        if interactions:
            m = pd.DataFrame(np.nan, index=drivers, columns=drivers)
            for i, a in enumerate(drivers):
                for b in drivers[i + 1:]:
                    m.loc[a, b] = m.loc[b, a] = drop([a, b]) - imp[c][a] - imp[c][b]
            inter[c] = m
    return dict(r2=pd.Series(r2), importance=pd.DataFrame(imp), interactions=inter)


def seasonal_lags(y, X, drivers, max_lag=60):
    """Timing of the mean seasonal cycle: lag [days] at which each driver's
    climatological cycle best correlates with that of ``y`` (positive: y lags
    the driver), and that correlation. Daily data."""
    def clim(s):
        s = pd.Series(s, dtype=float).resample("D").mean()
        c = s.groupby(s.index.dayofyear).mean().reindex(range(1, 367)).interpolate(limit_direction="both")
        return c.rolling(31, center=True, min_periods=1).mean().to_numpy()
    cy = clim(y)
    rows = {}
    for d in drivers:
        cx = clim(X[d])
        r = {lag: np.corrcoef(np.roll(cx, lag), cy)[0, 1] for lag in range(-max_lag, max_lag + 1)}
        best = max(r, key=lambda k: r[k] if np.isfinite(r[k]) else -9)
        rows[d] = dict(lag_days=best, r=r[best], r_at_lag0=r[0])
    return pd.DataFrame(rows).T


# ---------------------------------------------------------------------------
# Situational control: is there water? Then what else limits ET?
# ---------------------------------------------------------------------------

def _gate_fit(f, water, month):
    """Least squares of f = month mean − slope · max(threshold − water, 0), slope ≥ 0."""
    groups = [month == m for m in np.unique(month)]
    flat = sum(((f[g] - f[g].mean()) ** 2).sum() for g in groups)
    best = (flat, np.nan, 0.0)
    for c in np.quantile(water, np.linspace(0.05, 0.95, 46)):
        x = np.maximum(c - water, 0)
        xd, fd = x.copy(), f.copy()
        for g in groups:
            xd[g] -= x[g].mean()
            fd[g] -= f[g].mean()
        sxx = (xd ** 2).sum()
        slope = max(-(xd @ fd) / sxx, 0.0) if sxx > 1e-12 else 0.0
        sse = ((fd + slope * xd) ** 2).sum()
        if sse < best[0]:
            best = (sse, c, slope)
    return best[1], best[2]


def water_gate(et, reference, water, n_boot=200, random_state=0):
    """Soil water as the gate of ET: below which threshold does ET/reference fall?

    Fits ET/reference = level of the calendar month − slope · max(threshold − water, 0).
    The monthly levels take up season and phenology, which would otherwise pass for a
    soil-water effect. Pass days without rain and interception only (daily Series).

    et : observed ET; reference : PET or another energy-based rate; water : soil water.

    Returns a Series:

    - threshold, slope; lo, hi: 5–95 % range of the threshold from resampling whole years;
    - found: share of the resamples that contain a gate at all;
    - skill: 1 − SSE(gate)/SSE(monthly levels only), each year predicted from the others.
      ≤ 0: the gate does not help in years it has not seen, so do not believe it;
    - dry_share: share of days below the threshold. Near 0.95: limited almost always, and
      the true threshold may lie above the observed range.
    """
    d = pd.DataFrame({"et": et, "ref": reference, "w": water}).dropna()
    d = d[d.ref > 0.5]                                   # the ratio is meaningless when the reference is ~0
    f, w = (d.et / d.ref).to_numpy(), d.w.to_numpy()
    month, year = d.index.month.to_numpy(), d.index.year.to_numpy()
    years = np.unique(year)
    c, slope = _gate_fit(f, w, month)

    sse_gate = sse_flat = 0.0
    for y in years:
        tr, te = year != y, (year == y) & np.isin(month, month[year != y])
        if not te.any():
            continue
        cy, sy = _gate_fit(f[tr], w[tr], month[tr])
        lim = lambda v: sy * np.maximum(cy - v, 0) if sy > 0 else np.zeros(len(v))
        for m in np.unique(month[te]):
            a, b = tr & (month == m), te & (month == m)
            sse_flat += ((f[b] - f[a].mean()) ** 2).sum()
            sse_gate += ((f[b] - (f[a] + lim(w[a])).mean() + lim(w[b])) ** 2).sum()

    rng = np.random.default_rng(random_state)
    boot = []
    for _ in range(n_boot):
        i = np.concatenate([np.flatnonzero(year == y) for y in rng.choice(years, len(years))])
        boot.append(_gate_fit(f[i], w[i], month[i])[0])
    boot = np.array(boot)
    lo, hi = np.nanquantile(boot, [0.05, 0.95]) if np.isfinite(boot).any() else (np.nan, np.nan)
    return pd.Series(dict(threshold=c, lo=lo, hi=hi, slope=slope, found=np.isfinite(boot).mean(),
                          skill=1 - sse_gate / sse_flat if sse_flat > 0 else np.nan,
                          dry_share=(w < c).mean(), n=len(d), years=len(years)))


def control_response(et, controls, n_boot=200, random_state=0):
    """How strongly ET responds to each control within one situation, in % of its mean per standard deviation.

    Multiple regression of ET on the ``controls`` (DataFrame, e.g. water, energy, demand, transport), all
    taken as deviations from the calendar month's mean (sub-daily data: from the month's mean for that hour),
    so that season, phenology and time of day do not count. Pass
    the days of one situation, e.g. those below the threshold of :func:`water_gate`. ``et`` may be
    observed or computed by a method: on the same days the results compare directly. Method ET is free of
    noise, so compare these responses and not correlations.

    Controls that vary together share their effect: look at lo and hi. Returns a DataFrame per
    control: response, lo, hi (5–95 %, resampling whole months of the record), and sd of the control.
    """
    d = pd.concat([pd.Series(et, name="_et"), controls], axis=1).dropna()
    season = [d.index.month, d.index.hour] if len(np.unique(d.index.hour)) > 1 else d.index.month
    dev = d - d.groupby(season).transform("mean")
    sd, mean = dev[controls.columns].std(), d["_et"].mean()

    def fit(x):
        return np.linalg.lstsq((x[controls.columns] / sd).to_numpy(), x["_et"].to_numpy(), rcond=None)[0] / mean * 100

    blocks = [x for _, x in dev.groupby(dev.index.to_period("M"))]
    rng = np.random.default_rng(random_state)
    boot = [fit(pd.concat([blocks[i] for i in rng.integers(len(blocks), size=len(blocks))])) for _ in range(n_boot)]
    lo, hi = np.quantile(boot, [0.05, 0.95], axis=0)
    return pd.DataFrame(dict(response=fit(dev), lo=lo, hi=hi, sd=sd), index=controls.columns)


def phase_lag(y, rs, n_boot=200, weights=None, random_state=0):
    """Time shift of ``y`` against solar radiation ``rs`` over the day [min]; negative = earlier, positive = later.

    Sub-daily data, e.g. half-hourly ET, observed or from a method, and incoming shortwave radiation. Regression
    y = a + b rs + c drs/dt, with one intercept a per day (:cite:t:`renner_using_2019`); the shift is that of a 24 h harmonic,
    atan2(-c w, b) / w. A method can match the daily sum of ET and still follow the wrong driver: dry air (VPD) lags
    the sun by one to two hours, stomata closing in the afternoon make ET peak early. Only days with
    at least 5 values before and 5 after the radiation-weighted noon count, so that gaps do not shift the result. Mask
    ``y`` (NaN) to pick situations, and compare methods with observations on the same half-hours.

    weights : optional weight per day (Series indexed by date). Returns a Series: lag, lo, hi (5-95 %, resampling whole months of
    the record), days. The resampled lags are in ``.attrs["boot"]``.
    """
    step = pd.Series(rs.index, index=rs.index).diff().median() / pd.Timedelta("1h")
    rs = rs.asfreq(pd.Timedelta(hours=step))
    d = pd.DataFrame({"y": y, "r": rs, "dr": (rs.shift(-1) - rs.shift(1)) / (2 * step)})
    day, hour = d.index.normalize(), d.index.hour + d.index.minute / 60
    noon = (rs * hour).groupby(day).transform("sum") / rs.groupby(day).transform("sum")
    d["pm"], d["day"] = hour > noon, day
    d = d.dropna()
    n = d.groupby("day").pm.agg(["sum", "count"])
    d = d[d.day.isin(n.index[(n["sum"] >= 5) & (n["count"] - n["sum"] >= 5)])]
    if d.empty:
        return pd.Series(dict(lag=np.nan, lo=np.nan, hi=np.nan, days=0))
    v = d[["y", "r", "dr"]] - d.groupby("day")[["y", "r", "dr"]].transform("mean")
    m = pd.DataFrame({"rr": v.r ** 2, "rd": v.r * v.dr, "dd": v.dr ** 2, "ry": v.r * v.y, "dy": v.dr * v.y}).groupby(d.day).sum()
    if weights is not None:
        m = m.mul(weights.reindex(m.index).fillna(0), axis=0)
    blocks = m.groupby(m.index.to_period("M")).sum().to_numpy()

    def lag(x):                                              # from the normal equations; both slopes share the determinant
        rr, rd, dd, ry, dy = x
        b, c = dd * ry - rd * dy, rr * dy - rd * ry
        w = 2 * np.pi / 24
        return np.arctan2(-c * w, b) / w * 60

    rng = np.random.default_rng(random_state)
    boot = np.array([lag(blocks[rng.integers(len(blocks), size=len(blocks))].sum(axis=0)) for _ in range(n_boot)])
    lo, hi = np.quantile(boot, [0.05, 0.95])
    out = pd.Series(dict(lag=lag(blocks.sum(axis=0)), lo=lo, hi=hi, days=len(m)))
    out.attrs["boot"] = boot
    return out


def mutual_information(x, y, given=None, k=8, random_state=0):
    """How much ``x`` and ``y`` tell about each other [%], of any form and not only along a straight line.

    Estimated from the ``k`` nearest neighbours :cite:p:`kraskov_estimating_2004` after both series are
    ranked and mapped to a normal distribution, so units and skewness do not count. The result is
    100 (1 - exp(-2 MI)) :cite:p:`linfoot_informational_1957`: the R² of a straight line that would carry the
    same information. 0 = independent, 100 = each determines the other.

    ``given``: a series whose information is already known. The result is then what ``x`` *adds* about ``y``
    :cite:p:`frenzel_partial_2007`. Take the season out first if it should not count. Short records give a few
    percent by chance: compare with a shuffled ``x``.
    """
    from scipy.spatial import cKDTree
    from scipy.special import digamma, ndtri

    d = pd.concat([pd.Series(s).rename(i) for i, s in enumerate([x, y] + ([] if given is None else [given]))],
                  axis=1).dropna()
    if len(d) <= k:
        raise ValueError(f"mutual_information needs more than {k} pairs, got {len(d)}")
    d = d.sample(frac=1, random_state=random_state).rank(method="first")     # ties in random order
    d = ndtri(((d - 0.5) / len(d)).to_numpy())
    radius = cKDTree(d).query(d, k + 1, p=np.inf)[0][:, -1] - 1e-12

    def count(*cols):
        tree = cKDTree(d[:, cols])
        return digamma(tree.query_ball_point(d[:, cols], radius, p=np.inf, return_length=True))

    if given is None:
        mi = digamma(k) + digamma(len(d)) - np.mean(count(0) + count(1))
    else:
        mi = digamma(k) - np.mean(count(0, 2) + count(1, 2) - count(2))
    return 100 * (1 - np.exp(-2 * max(mi, 0)))
