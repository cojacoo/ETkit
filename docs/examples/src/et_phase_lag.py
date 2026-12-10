"""Meta-analysis: does ET follow the sun at the right time of day? (Renner et al. 2019)

    python docs/examples/src/et_phase_lag.py

Shift against solar radiation [min], negative = earlier, on the days of et_controls.py, split at the soil-water
threshold. Only measured LE; every method on the same half-hours. "dry - wet" weights the wet days so that both
states have the same mix of calendar months. Needs the half-hourly Parquet files. Results: docs/science.md.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import numpy as np
import pandas as pd

import et_controls as E
import et_controls_thermal as T
import et_wet_canopy as W

et = E.et


def half_hours(site, X):
    """Half-hourly observations, drivers and methods [any unit: only the timing counts]."""
    file, elevation, _ = W.SITES[site]
    h = W.load(file, elevation)
    ra = h.wind / h.ustar ** 2 + 6.2 * h.ustar ** (-2 / 3)
    delta, gamma = 4098 * et.calc_e0(h.tmean) / (h.tmean + 237.3) ** 2, 0.000665 * h.pressure
    num = delta * h.avail + 1.2 * 1005 * h.vpd / ra
    rs = ra * ((num / h["le"].where(h["le"] > 10) - delta) / gamma - 1)          # surface resistance from measured LE
    noon = rs.where((h.sw > 300) & h.ok).groupby(h.index.normalize()).transform("median")
    sim = {"FAO-56": h["FAO-56"], "Penman, tower ra": h["Penman, tower ra"], "Priestley-Taylor": h["Priestley-Taylor"],
           "PM, rs constant all day": num / (delta + gamma * (1 + noon.clip(lower=0) / ra))}
    whole = lambda s: s
    sim |= T.thermal(site, X, daily=whole)
    if site == "DE-Tha":
        sim |= {k: v for k, v in T.tharandt(X, daily=whole).items() if k in ("PM-JPL", "TSEB-PT")}
    drivers = {"net radiation": h.rn, "VPD": h.vpd, "surface - air temp.": h.tsurf - h.tmean, "H": h.h, "GPP": h.gpp}
    out = pd.DataFrame({"LE observed": h["le"], **drivers, **{k: v.reindex(h.index) for k, v in sim.items()}})
    return h, out


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    for site in ["FR-FBn", "DE-Tha", "IT-Tor", "DE-RuS"]:
        obs, water, months, years = E.SITES[site]
        X = E.load(site)
        days = E.select(X, obs, water, months, years)
        dry = (X[water] < E.thresholds(X, obs, water, days)).astype(float).where(days)
        h, Z = half_hours(site, X)
        state = dry.reindex(h.index.normalize()).to_numpy()
        ok = h.ok & (h.sw > 50) & Z[["LE observed", "STIC", "VPD", "net radiation"]].notna().all(axis=1)
        n = dry.groupby(dry.index.month).value_counts().unstack().fillna(0)
        n = n[(n[0.0] >= 5) & (n[1.0] >= 5)]                                      # months with both states
        w = pd.Series(dry.index.month.map(n[1.0] / n[0.0]), dry.index).fillna(0)
        w_dry = pd.Series(dry.index.month.isin(n.index), dry.index).astype(float)
        rows = []
        for k in Z:
            lag = lambda s, weights=None: et.inspection.phase_lag(Z[k].where(ok & (state == s)), h.sw, weights=weights)
            a, b = lag(1), lag(0)
            c, d = lag(1, w_dry), lag(0, w)
            diff = c.attrs["boot"] - np.random.default_rng(1).permutation(d.attrs["boot"])
            lo, hi = np.quantile(diff, [0.05, 0.95])
            f = lambda r: f"{r.lag:+.0f} [{r.lo:+.0f}, {r.hi:+.0f}]"
            rows.append({"": k, "dry": f(a), "wet": f(b), "dry - wet": f"{c.lag - d.lag:+.0f} [{lo:+.0f}, {hi:+.0f}]",
                         "days": f"{a.days:.0f}/{b.days:.0f}"})
        print(f"\n{site} (months with both: {list(n.index)})")
        print(pd.DataFrame(rows).to_string(index=False))
