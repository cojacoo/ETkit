"""Meta-analysis, step 2: ET of the wet and the dry canopy, half-hourly.

    python docs/examples/src/et_wet_canopy.py

Needs the half-hourly Parquet files (icos_zip_to_parquet.py). Wet: at least 0.4 mm of measured rain in the last 2.5 h;
dry: none in 24 h. Only measured fluxes. Gas analysers lose latent heat in rain, so ET is bracketed by the
measured LE (too low) and the residual Rn - G - H (too high: it takes the whole closure gap). Results: docs/science.md.
"""
import sys
import warnings
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
import numpy as np
import pandas as pd

import etkit as et

warnings.filterwarnings("ignore")
DATA = REPO / "docs" / "examples" / "data"
W = 2.45 / 0.0864                                            # mm/d -> W m-2
SITES = {  # site: (file, elevation, months)
    "DE-Tha": ("ICOS_DE-Tha_FLUXNET_FLUXMET_HH_1996-2026_v1.3_r1", 388, range(5, 10)),
    "FR-FBn": ("ICOS_FR-FBn_FLUXNET_FLUXMET_HH_2008-2025_v1.3_r1", 436, range(1, 13)),
    "DE-RuS": ("ICOS_DE-RuS_FLUXNET_FLUXMET_HH_2011-2025_v1.3_r1", 106, range(5, 10)),
    "IT-Tor": ("ICOS_IT-Tor_FLUXNET_FLUXMET_HH_2008-2025_v1.3_r1", 2168, range(6, 10)),
    "UK-AMo": ("ICOS_UK-AMo_FLUXNET_FLUXMET_HH_2003-2024_v1.3_r1", 268, range(5, 10)),
}


def load(file, elevation):
    X = et.forcing.icos.fluxnet_hh(DATA / f"{file}.parquet", 50.0, 10.0, elevation)
    q = pd.read_parquet(DATA / f"{file}.parquet", columns=["TIMESTAMP_START", "P_F_QC", "H_F_MDS_QC"])
    q.index = pd.to_datetime(q.TIMESTAMP_START.astype(str), format="%Y%m%d%H%M")
    q = q.reindex(X.index)
    rain = (X.precip / 48).where(q.P_F_QC == 0)
    X["vpd"] = et.calc_e0(X.tmean) * (1 - X.rh / 100)
    g = X["g"].fillna(0) if "g" in X else 0 * X.rn
    X["avail"] = (X.rn - g) / 0.0864
    X["residual"] = X.avail - X.h
    X["wet"], X["dry"] = rain.rolling(5).sum() >= 0.4, rain.rolling(48).sum() == 0
    X["ok"] = ((X.le_qc == 0) & (q.H_F_MDS_QC == 0) & (X.tmean > 3) & (X.ustar > 0.05)
               & X[["rn", "vpd", "wind", "le", "h"]].notna().all(axis=1))
    X["sw"] = X.rs / 0.0864
    # Penman with the tower's own resistance (Thom 1972: momentum + excess) and r_s = 0
    ra = X.wind / X.ustar ** 2 + 6.2 * X.ustar ** (-2 / 3)
    delta = 4098 * et.calc_e0(X.tmean) / (X.tmean + 237.3) ** 2
    gamma = 0.000665 * X.pressure
    X["Penman, tower ra"] = (delta * X.avail + 1.2 * 1005 * X.vpd / ra) / (delta + gamma)
    X["Penman, energy part"] = delta * X.avail / (delta + gamma)
    kw = dict(rn=X.rn, g=g, rh=X.rh, pressure=X.pressure, clip_zero=False)
    X["FAO-56"] = et.pm_fao56(X.tmean, X.wind, **kw) * W
    X["Priestley-Taylor"] = et.priestley_taylor(X.tmean, **{k: v for k, v in kw.items() if k != "rh"}) * W
    return X


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    MODELS = ["Penman, tower ra", "Penman, energy part", "FAO-56", "Priestley-Taylor"]
    means, resp = [], []
    for site, (file, elevation, months) in SITES.items():
        X = load(file, elevation)
        X = X[X.index.month.isin(list(months)) & X.ok]
        for light, part in {"day": X.sw > 20, "night": X.sw <= 20}.items():
            for state in ("wet", "dry"):
                Y = X[part & X[state]]
                if len(Y) < 300:
                    continue
                means.append(dict(site=site, light=light, state=state, n=len(Y), Rn_G=Y.avail.mean(), H=Y.h.mean(),
                                  H_down=(Y.h < 0).mean(), LE=Y["le"].mean(), residual=Y.residual.mean(),
                                  closure=(Y["le"] + Y.h).sum() / Y.avail.sum(), vpd=Y.vpd.mean(), wind=Y.wind.mean(),
                                  **{m: Y[m].mean() for m in MODELS}))
                C = pd.DataFrame({"energy": Y.avail, "demand": Y.vpd, "transport": Y.wind})
                for what in ["le", "residual", *MODELS]:
                    boot = 200 if what in ("le", "residual") else 2      # method ET has no noise to resample
                    r = et.inspection.control_response(Y[what], C, n_boot=boot)
                    unit = Y[what].mean() / 100 / r.sd * [1, 0.1, 1]     # per W m-2, per 0.1 kPa, per m s-1
                    for k in r.index:
                        v, lo, hi = r.loc[k, ["response", "lo", "hi"]] * unit[k]
                        text = f"{v:+.2f}" + (f" [{min(lo, hi):+.2f}, {max(lo, hi):+.2f}]" if boot > 2 else "")
                        resp.append(dict(site=site, light=light, state=state, what=what, control=k, text=text))
    print("Means [W m-2]")
    print(pd.DataFrame(means).round(2).to_string(index=False))
    R = pd.DataFrame(resp)
    R = R[R.what.isin(["le", "residual"]) | (R.state == "wet")]
    print("\nResponse [W m-2] per W m-2 of energy, per 0.1 kPa of VPD, per m s-1 of wind")
    print(R.pivot(index=["site", "light", "state", "what"], columns="control", values="text").to_string())
