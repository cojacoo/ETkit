"""Meta-analysis, step 3 for the methods that need surface temperature or fAPAR: do they respond like real ET?

    python docs/examples/src/et_controls_thermal.py

Same days, thresholds and regression as et_controls.py, but only days on which all methods of the site run. STIC runs at
every site with longwave radiation; TSEB-PT, PT-JPL, PT-JPL-SM and PM-JPL at DE-Tha only (below-canopy PAR
gives fAPAR). Half-hourly models are averaged to days. Needs the half-hourly Parquet files. Results: docs/science.md.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import numpy as np
import pandas as pd

import et_controls as E
from et_wet_canopy import DATA, SITES as HH

et = E.et


def daily(s):
    return s.resample("D").mean().where(s.notna().resample("D").sum() >= 44)


def thermal(site, X, daily=daily):
    file, elevation, _ = HH[site]
    h = et.forcing.icos.fluxnet_hh(DATA / f"{file}.parquet", 50.0, 10.0, elevation)
    return {"STIC": daily(et.aet.stic(h.tsurf, h.tmean, h.rh, h.rn, pressure=h.pressure))}


def tharandt(X, daily=daily):
    """fAPAR methods and TSEB-PT as in notebook 13. RH, missing in 2022 there, from the FLUXNET product."""
    files = [DATA / f"ICOSETC_DE-Tha_{k}_INTERIM_L2.parquet" for k in ("FLUXES", "METEOSENS")]
    site = (50.962597, 13.565333, 388.0)
    d = et.forcing.icos.etc_l2(*files, *site, wind_height=42.0)
    h = et.forcing.icos.etc_l2_hh(*files, *site, wind_height=42.0)
    d["fapar"] = d.fapar.rolling(15, center=True, min_periods=5).median()
    d["rh"] = d.rh.fillna(X.rh.reindex(d.index))
    hf = et.forcing.icos.fluxnet_hh(DATA / f"{HH['DE-Tha'][0]}.parquet", *site)
    h["rh"] = h.rh.fillna(hf.rh.reindex(h.index))
    swc = d.filter(like="swc_level").mean(axis=1, skipna=False)
    f = d.fapar.reindex(h.index, method="ffill")
    lai = -np.log(1 - f.clip(0, 0.99)) / 0.5
    tmin = h.tmean.resample("D").min().reindex(h.index, method="ffill")
    kw = dict(g=d.g, tmax=d.tmax, pressure=d.pressure)
    return {
        "PT-JPL": et.aet.pt_jpl(d.tmean, d.rh, d.rn, d.fapar, **kw),
        "PT-JPL-SM": et.aet.pt_jpl_sm(d.tmean, d.rh, d.rn, d.fapar, swc, canopy_height=28.0, **kw),
        "PM-JPL": daily(et.aet.pm_jpl(h.tmean, tmin, h.rh, h.rn, f, g=h.g, lai=lai, biome="ENF", pressure=h.pressure)),
        "TSEB-PT": daily(et.aet.tseb_pt(h.tsurf, h.tmean, h.rh, h.wind_z, h.rn, lai.to_numpy(), 28.0, 42.0,
                                        pressure=h.pressure)),
    }


if __name__ == "__main__":
    rows = []
    for site in ["FR-FBn", "DE-Tha", "IT-Tor", "DE-RuS"]:
        obs, water, months, years = E.SITES[site]
        X = E.load(site)
        sim = thermal(site, X) | (tharandt(X) if site == "DE-Tha" else {})
        sim = pd.DataFrame({k: v.reindex(X.index) for k, v in sim.items()})
        ref = E.simulate(X, obs, E.select(X, obs, water, months, years))[["pm_fao56", "priestley_taylor", "evap_7"]]
        days = E.select(X, obs, water, months, years) & sim.notna().all(axis=1)
        limit = E.thresholds(X, obs, water, E.select(X, obs, water, months, years))
        C = pd.DataFrame({"water": X[water], "energy": X.rn, "demand": X.vpd, "transport": X.wind})
        for state, pick in {"dry": days & (X[water] < limit), "wet": days & (X[water] >= limit)}.items():
            if pick.sum() < 60:
                print(site, state, "only", int(pick.sum()), "days")
                continue
            for m, y in {"observed": X[obs], **ref, **sim}.items():
                r = et.inspection.control_response(y[pick], C[pick], n_boot=200 if m == "observed" else 2)
                rows.append(dict(site=site, state=state, days=int(pick.sum()), method=m, mean=y[pick].mean())
                            | {k: (f"{v.response:+.0f}" + (f" [{v.lo:+.0f}, {v.hi:+.0f}]" if m == "observed" else ""))
                               for k, v in r.iterrows()}
                            | {"r": np.corrcoef(y[pick], X.loc[pick, obs])[0, 1]})
    pd.set_option("display.width", 250)
    print(pd.DataFrame(rows).round(2).to_string(index=False))
