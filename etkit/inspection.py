"""Evaluation against observations and driver importance.

>>> et.inspection.evaluate({"PT": et.PET("priestley_taylor"), ...}, X, y_obs)
>>> et.inspection.elasticity(et.PET("pm_fao56"), X)
>>> et.inspection.permutation_importance(et.AET("evap_19"), X, y_obs, block="Y")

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


def elasticity(estimator, X, drivers=None, delta=0.01, dt=1.0):
    """Sensitivity of the mean prediction to each driver.

    For most drivers the elasticity (ΔET/ET)/(ΔX/X) under a relative change
    ``delta``. Temperatures (°C has no meaningful ratio) get the relative
    change of ET per ``dt`` kelvin instead [K-1]. Central differences.
    """
    drivers = drivers or [c for c in X.columns if c in COLUMNS and c != "pet"]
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
