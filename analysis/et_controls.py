"""Meta-analysis, steps 2 and 3: how ET responds to its controls in each situation, and which methods respond alike.

    python analysis/et_controls.py

Uses the daily Parquet files in docs/examples/data/flux. Days without rain (also the day before) and with at least
half of the latent heat flux measured. Days are split at the soil-water threshold; the threshold for odd years
comes from even years and the reverse, so no day is sorted by a threshold fitted to it.
Results are logged in docs/science.md.
"""
import sys
import warnings
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import numpy as np
import pandas as pd

import etkit as et

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", message=".*meant for monthly.*")   # complementary methods, run daily on purpose
FLUX = REPO / "docs" / "examples" / "data" / "flux"
SITES = {  # site: (observed ET, water measure, months, years)
    "SN-Dhr": ("et_obs_ebc", "swc_level1", range(7, 11), None),
    "FR-FBn": ("et_obs", "rain30", range(6, 10), None),
    "DE-Tha": ("et_obs_ebc", "swc_level2", range(5, 10), (2019, 2025)),   # sensor set-up changed in 2019
    "IT-Tor": ("et_obs_ebc", "swc_level2", range(6, 10), None),
    "DE-RuS": ("et_obs_ebc", "swc_level1", range(5, 10), None),
}
METHODS = ["pm_fao56", "penman", "priestley_taylor", "makkink", "turc", "hargreaves", "haude_daily", "mcnaughton_black",
           "brutsaert_stricker", "granger_gray"]
BUCKETS = ["lascam", "evap_7", "evap_5"]                    # driven by Priestley-Taylor, fitted on odd years


def load(site):
    X = pd.read_parquet(FLUX / f"{site}_daily.parquet")
    if site == "DE-Tha":                                    # 42 m sonic above the forest
        X["wind"] = et.forcing.standard.wind_2m(X["wind_z"], 42.0)
    X["vpd"] = et.calc_e0(X.tmean) * (1 - X.rh / 100)
    X["ea"] = et.calc_e0(X.tmean) * X.rh / 100
    X["rain30"] = X.precip.fillna(0).rolling(30).sum()
    X["pt"] = et.priestley_taylor(X.tmean, rn=X.rn, pressure=X.pressure).where(X.rn_measured > 0.9)
    return X


def simulate(X, obs, days, methods=METHODS, buckets=BUCKETS):
    """ET of every method on all days; buckets fitted to the odd years' selected days."""
    out = {}
    forcing = X.drop(columns=["g"], errors="ignore")        # G is missing or gap-filled at some sites
    forcing.attrs = X.attrs
    for m in methods:
        out[m] = et.PET(m).predict(forcing) if et.registry.get(m).kind == "PET" else et.AET(m).predict(forcing)
    b = pd.DataFrame({"precip": X.precip.fillna(0), "pet": X.pt.interpolate().bfill().clip(lower=0)})
    b.attrs = X.attrs
    y = X[obs].where(days & (X.index.year % 2 == 1))
    for m in buckets:
        out[m] = et.AET(m).fit(b, y).predict(b)
    return pd.DataFrame({k: np.asarray(v) for k, v in out.items()}, index=X.index)


def select(X, obs, water, months, years):
    """Days of the season without rain, with measured latent heat and all controls."""
    days = (X.index.month.isin(list(months)) & (X.precip < 0.5) & (X.precip.shift(1) < 0.5) & (X.le_measured >= 0.5)
            & X[[obs, "pt", "vpd", "wind", water]].notna().all(axis=1))
    return days & (X.index.year >= years[0]) & (X.index.year <= years[1]) if years else days


def thresholds(X, obs, water, days):
    """Soil-water threshold per day, fitted to the other half of the years (odd/even)."""
    odd = X.index.year % 2 == 1
    limit = pd.Series(np.nan, index=X.index)
    for half in (odd, ~odd):
        s = X[days & ~half]
        limit[half] = et.inspection.water_gate(s[obs], s.pt, s[water], n_boot=2).threshold
    return limit


def analyse(site):
    obs, water, months, years = SITES[site]
    X = load(site)
    days = select(X, obs, water, months, years)
    limit = thresholds(X, obs, water, days)
    C = pd.DataFrame({"water": X[water], "energy": X.rn, "demand": X.vpd, "transport": X.wind})
    sim = simulate(X, obs, days)
    rows, notes = [], []
    for name, pick in {"dry": days & (X[water] < limit), "wet": days & (X[water] >= limit)}.items():
        n = int(pick.sum())
        notes.append(dict(site=site, situation=name, days=n, months=X.index[pick].to_period("M").nunique(),
                          limits="/".join(f"{v:.1f}" for v in limit[days].unique()), et=X.loc[pick, obs].mean(),
                          et_pt=(X.loc[pick, obs].sum() / X.loc[pick, "pt"].sum())))
        if n < 60:
            continue
        for m in ["observed", *sim]:
            r = et.inspection.control_response(X.loc[pick, obs] if m == "observed" else sim.loc[pick, m], C[pick],
                                               n_boot=300 if m == "observed" else 2)
            for k, v in r.iterrows():
                rows.append(dict(site=site, situation=name, method=m, control=k, response=v.response,
                                 lo=v.lo, hi=v.hi))
    return pd.DataFrame(rows), pd.DataFrame(notes)


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    parts = [analyse(s) for s in SITES]
    R, N = (pd.concat(p, ignore_index=True) for p in zip(*parts))
    print(N.round(2).to_string(index=False))
    o = R[R.method == "observed"]
    o = o.assign(text=o.apply(lambda r: f"{r.response:+.0f} [{r.lo:+.0f}, {r.hi:+.0f}]", axis=1))
    print("\nObserved response [% of mean ET per standard deviation of the control]")
    order = ["water", "energy", "demand", "transport"]
    print(o.pivot(index=["site", "situation"], columns="control", values="text")[order].to_string())
    print("\nResponse of observed ET and of the methods")
    P = R.pivot(index=["site", "situation", "method"], columns="control", values="response")[order]
    print(P.round(0).astype(int).to_string())
    ref = R[R.method == "observed"].set_index(["site", "situation", "control"])
    S = R[R.method != "observed"].join(ref[["response", "lo", "hi"]], on=["site", "situation", "control"], rsuffix="_obs")
    S["inside"] = S.response.between(S.lo_obs, S.hi_obs)
    S["gap"] = (S.response - S.response_obs) ** 2
    print("\nRMS difference from the observed response [%], and share of responses inside the observed 5–95 % range")
    g = S.groupby(["method", "situation"]).agg(rms=("gap", lambda x: x.mean() ** 0.5), inside=("inside", "mean"))
    print(g.unstack().round(2).sort_values(("rms", "dry")).to_string())
