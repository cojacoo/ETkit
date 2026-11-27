"""Reader for daily FLUXNET-format files (ICOS ETC L2, FLUXNET2015, OzFlux …).

ICOS data need a (free) licence acceptance on https://data.icos-cp.eu, so this
module reads a downloaded file instead of fetching it. For DE-Tha (Tharandt):
``ICOS_DE-Tha_FLUXNET_1996-2026_v1.3_r1.zip``, file ``*_FLUXNET_DD_*.csv``.
"""

import io
import zipfile

import numpy as np
import pandas as pd

from .standard import site_attrs

# FLUXNET daily variable -> (standard name, factor)
_DD = {
    "TA_F": ("tmean", 1.0),
    "SW_IN_F": ("rs", 0.0864),     # W m-2 daily mean -> MJ m-2 d-1
    "NETRAD": ("rn", 0.0864),
    "G_F_MDS": ("g", 0.0864),
    "WS_F": ("wind", 1.0),         # at measurement height (above canopy)
    "PA_F": ("pressure", 1.0),     # kPa
    "P_F": ("precip", 1.0),        # mm d-1
}
LAMBDA = 2.45  # MJ kg-1, latent heat as in FAO-56


def fluxnet(path, lat_deg=None, lon=None, elevation=None, le="LE_F_MDS"):
    """Daily forcing and observed ET from a FLUXNET-format DD file or zip.

    Returns the standard forcing columns plus ``et_obs`` [mm d-1] from latent
    heat ``le`` (``LE_F_MDS``, or ``LE_CORR`` for the energy-balance-closure
    corrected flux) and its QC fraction ``et_qc`` (0–1, share of measured
    half-hours). Humidity: ``ea`` from TA_F and VPD_F. Missing values (−9999)
    become NaN.
    """
    if str(path).endswith(".zip"):
        z = zipfile.ZipFile(path)
        name = [n for n in z.namelist() if "_DD_" in n and n.endswith(".csv")][0]
        raw = pd.read_csv(z.open(name), na_values=[-9999])
    else:
        raw = pd.read_csv(path, na_values=[-9999])
    raw.index = pd.to_datetime(raw["TIMESTAMP"].astype(str), format="%Y%m%d")
    df = pd.DataFrame({std: raw[c] * f for c, (std, f) in _DD.items() if c in raw},
                      index=raw.index)
    es = 0.6108 * np.exp(17.27 * raw["TA_F"] / (raw["TA_F"] + 237.3))
    df["ea"] = (es - raw["VPD_F"] / 10).clip(lower=0.01)  # VPD in hPa
    df["et_obs"] = raw[le] * 0.0864 / LAMBDA
    if f"{le}_QC" in raw:
        df["et_qc"] = raw[f"{le}_QC"]
    df = df.asfreq("D")
    if lat_deg is not None:
        df.attrs = site_attrs(lat_deg, lon, elevation, source=f"FLUXNET DD {path}")
    return df
