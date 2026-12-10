"""Reader for daily FLUXNET-format files (ICOS ETC L2, FLUXNET2015, OzFlux …).

ICOS data need a (free) licence acceptance on https://data.icos-cp.eu, so this
module reads a downloaded file instead of fetching it. For DE-Tha (Tharandt):
``ICOS_DE-Tha_FLUXNET_1996-2026_v1.3_r1.zip``, file ``*_FLUXNET_DD_*.csv``.
"""

import io
import zipfile

import numpy as np
import pandas as pd

from .standard import site_attrs, wind_2m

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


def _read_nested(path, usecols):
    """Table from a CSV, a Parquet file, a zip, or an ICOS download zip that wraps a zip."""
    if str(path).endswith(".parquet"):
        import pyarrow.parquet as pq
        cols = [c for c in pq.read_schema(path).names if c in usecols]
        df = pd.read_parquet(path, columns=cols)
        return df.astype({c: "float64" for c in cols if not c.startswith("TIMESTAMP")})
    if not str(path).endswith(".zip"):
        return pd.read_csv(path, usecols=lambda c: c in usecols, na_values=[-9999])
    z = zipfile.ZipFile(path)
    csv = [n for n in z.namelist() if n.endswith(".csv") and not n.startswith("!")]
    if csv:
        return pd.read_csv(z.open(csv[0]), usecols=lambda c: c in usecols, na_values=[-9999])
    inner = [n for n in z.namelist() if n.endswith(".zip")][0]
    return _read_nested_bytes(z.read(inner), usecols)


def _read_nested_bytes(content, usecols):
    z = zipfile.ZipFile(io.BytesIO(content))
    name = [n for n in z.namelist() if n.endswith(".csv")][0]
    return pd.read_csv(z.open(name), usecols=lambda c: c in usecols, na_values=[-9999])


def _hh_index(df):
    df.index = pd.to_datetime(df.pop("TIMESTAMP_START").astype(str), format="%Y%m%d%H%M")
    return df


def _daily_mean(hh, min_cov):
    return hh.resample("D").mean().where(hh.notna().resample("D").mean() >= min_cov)


def _mdc_daily(s, days=7, min_raw=0.5):
    """Daily mean of a half-hourly flux after mean-diurnal-course gap filling
    (same half-hour, ±``days`` days); days with < ``min_raw`` measured
    half-hours are NaN. Returns (daily mean, raw coverage)."""
    tod = s.index.hour * 2 + s.index.minute // 30
    wide = s.groupby([s.index.normalize(), tod]).first().unstack()
    clim = wide.rolling(2 * days + 1, center=True, min_periods=3).mean()
    cov = wide.notna().mean(axis=1)
    daily = wide.fillna(clim).mean(axis=1).where(cov >= min_raw)
    return daily.asfreq("D"), cov.asfreq("D")


def _winds(df, wind_height):
    """Keep the measured wind as ``wind_z``; ``wind`` at 2 m (FAO-56 eq. 47) when the height is known.

    FAO eq. 47 assumes a grass profile; over tall canopies the 2 m value is only a convention."""
    df["wind_z"] = df["wind"]
    if wind_height:
        df["wind"] = wind_2m(df["wind_z"], wind_height)
    return df


def etc_l2(fluxes, meteo, lat_deg, lon, elevation, wind_height=None, min_cov=0.75):
    """Daily forcing and observed ET from ICOS ETC L2 *interim* files.

    Data: ICOS RI et al. (2026), Ecosystem final quality (L2) product in
    ETC-Archive and associated formats, INTERIM release 2026-2, ICOS ERIC
    Carbon Portal, https://doi.org/10.18160/JX1S-VXZQ (CC BY 4.0)
    :cite:p:`icos_etc_l2_interim_2026`. Cite it when you use the data.

    fluxes: ``ICOSETC_<site>_FLUXES_INTERIM_L2`` (.csv or the ICOS .zip);
    meteo:  ``ICOSETC_<site>_METEOSENS_INTERIM_L2``.
    Uses the main sensors (suffix _1_1_1); G is the mean of the four plates.
    Soil water content [%]: ``swc`` (main sensor) and ``swc_level1`` … ``swc_level4``,
    the mean over the profiles at each depth level (1 = shallowest; the depths are in
    the ICOS site metadata).
    Meteorology: daily means (sums for P) where ≥ ``min_cov`` of the
    half-hours are valid. Wind: ``wind_z`` is the sonic WS at measurement height;
    ``wind`` is converted to 2 m (FAO-56 eq. 47) when ``wind_height`` is given,
    else it stays at measurement height. The grass profile is only a convention
    over tall forest.

    Observed ET [mm d-1]::

      et_obs      from LE after mean-diurnal-course gap filling
                  (days with < 50 % measured half-hours are NaN)
      et_obs_ebc  et_obs × ebc_ratio: energy-balance closure correction that
                  preserves the Bowen ratio
      ebc_ratio   (Rn − G)/(H + LE) from centred 31-day sums (FLUXNET2015
                  style); outside [0.5, 2] or undefined: the median ratio
      et_cov      share of measured LE half-hours

    Light and CO2::

      ppfd        incoming PPFD [mol m-2 d-1]
      fapar       fraction of absorbed PAR, 1 - (PPFD_OUT + PPFD_BC_IN)/PPFD_IN
                  (one below-canopy sensor; PAR reflected by the soil ignored)
      co2         CO2 mole fraction at the EC system [umol mol-1]
    """
    flx = _hh_index(_read_nested(fluxes, ["TIMESTAMP_START", "LE", "H", "WS", "CO2"]))
    swc_cols = [f"SWC_{p}_{d}_1" for p in range(1, 5) for d in range(1, 5)]
    mcols = (["TIMESTAMP_START", "TA_1_1_1", "RH_1_1_1", "SW_IN_1_1_1", "NETRAD_1_1_1", "PA_1_1_1", "P_1_1_1"]
             + [f"G_{i}_1_1" for i in range(1, 5)] + swc_cols
             + ["PPFD_IN_1_1_1", "PPFD_OUT_1_1_1", "PPFD_BC_IN_1_1_1"])
    met = _hh_index(_read_nested(meteo, mcols))
    ta = met["TA_1_1_1"]
    df = pd.DataFrame({
        "tmean": _daily_mean(ta, min_cov),
        "tmax": ta.resample("D").max().where(ta.notna().resample("D").mean() >= min_cov),
        "tmin": ta.resample("D").min().where(ta.notna().resample("D").mean() >= min_cov),
        "rh": _daily_mean(met["RH_1_1_1"], min_cov),
        "rs": _daily_mean(met["SW_IN_1_1_1"], min_cov) * 0.0864,
        "rn": _daily_mean(met["NETRAD_1_1_1"], min_cov) * 0.0864,
        "g": _daily_mean(met.filter(like="G_").mean(axis=1), min_cov) * 0.0864,
        "pressure": _daily_mean(met["PA_1_1_1"], min_cov),
        "precip": met["P_1_1_1"].resample("D").sum(min_count=1).where(
            met["P_1_1_1"].notna().resample("D").mean() >= min_cov),
        "wind": _daily_mean(flx["WS"], min_cov),
        "swc": _daily_mean(met["SWC_1_1_1"], min_cov),
    })
    # soil water content per depth level (ICOS index _P_D_1: profile P, depth level D, 1 = shallowest),
    # averaged over the profiles that report it
    for d in range(1, 5):
        level = met[[c for c in swc_cols if c in met and c.split("_")[2] == str(d)]].mean(axis=1)
        df[f"swc_level{d}"] = _daily_mean(level, min_cov)
    le, cov = _mdc_daily(flx["LE"])
    h, _ = _mdc_daily(flx["H"])
    df["et_obs"] = le * 0.0864 / LAMBDA
    # closure ratio from 31-day sums (as FLUXNET2015's +-15 day window): daily ratios are
    # erratic in winter (Rn - G and H + LE near zero) and would drop those months
    avail = (df.rn - df.g) / 0.0864
    both = avail.notna() & (h + le).notna()
    roll = lambda x: x.where(both).rolling(31, center=True, min_periods=10).sum()
    ratio = (roll(avail) / roll(h + le)).where(lambda r: r.between(0.5, 2))
    df["ebc_ratio"] = ratio.fillna(ratio.median())
    df["et_obs_ebc"] = df.et_obs * df.ebc_ratio
    df["et_cov"] = cov
    # light and CO2 for the optimality and PT-JPL models (columns absent at a site stay NaN)
    ppfd = {k: _daily_mean(met[f"PPFD_{k}_1_1_1"], min_cov) if f"PPFD_{k}_1_1_1" in met else np.nan
            for k in ("IN", "OUT", "BC_IN")}
    df["ppfd"] = ppfd["IN"] * 0.0864                                       # umol m-2 s-1 -> mol m-2 d-1
    df["fapar"] = np.clip(1 - (ppfd["OUT"] + ppfd["BC_IN"]) / ppfd["IN"], 0, 1)
    df["co2"] = _daily_mean(flx["CO2"], min_cov) if "CO2" in flx else np.nan
    df = _winds(df, wind_height)
    df = df.asfreq("D")
    df.attrs = site_attrs(lat_deg, lon, elevation, wind_height=wind_height,
                          source=f"ICOS ETC L2 interim ({fluxes}, {meteo})")
    return df


def etc_l2_hh(fluxes, meteo, lat_deg, lon, elevation, wind_height=None):
    """Half-hourly forcing and fluxes from ICOS ETC L2 *interim* files (no gap filling).

    Same files, citation and column names as :func:`etc_l2`. Rates keep the
    daily units of ETkit, so the same methods run on half-hours:
    rs, rn, g [MJ m-2 d-1 equivalent = W m-2 × 0.0864], ppfd [mol m-2 d-1 rate],
    et_obs and precip [mm d-1 rates; × 1/48 for mm per half-hour]. Wind as in
    :func:`etc_l2` (``wind`` at 2 m when ``wind_height`` is given, ``wind_z`` measured). Extra columns:
    le, h [W m-2], lw_in, lw_out [W m-2] and tsurf [°C], the radiometric
    surface temperature from the longwave radiometers (emissivity 0.98).
    """
    flx = _hh_index(_read_nested(fluxes, ["TIMESTAMP_START", "LE", "H", "WS", "CO2"]))
    swc_cols = [f"SWC_{p}_{d}_1" for p in range(1, 5) for d in range(1, 5)]
    mcols = (["TIMESTAMP_START", "TA_1_1_1", "RH_1_1_1", "SW_IN_1_1_1", "NETRAD_1_1_1", "PA_1_1_1", "P_1_1_1",
              "LW_IN_1_1_1", "LW_OUT_1_1_1", "PPFD_IN_1_1_1", "PPFD_OUT_1_1_1", "PPFD_BC_IN_1_1_1"]
             + [f"G_{i}_1_1" for i in range(1, 5)] + swc_cols)
    met = _hh_index(_read_nested(meteo, mcols))
    col = lambda df, c: df[c] if c in df else pd.Series(np.nan, index=df.index)
    df = pd.DataFrame({
        "tmean": met["TA_1_1_1"], "rh": met["RH_1_1_1"],
        "rs": met["SW_IN_1_1_1"] * 0.0864, "rn": met["NETRAD_1_1_1"] * 0.0864,
        "g": met.filter(like="G_").mean(axis=1) * 0.0864, "pressure": met["PA_1_1_1"],
        "precip": met["P_1_1_1"], "lw_in": col(met, "LW_IN_1_1_1"), "lw_out": col(met, "LW_OUT_1_1_1"),
        "ppfd": col(met, "PPFD_IN_1_1_1") * 0.0864,
    })
    ppfd_in = col(met, "PPFD_IN_1_1_1")
    df["fapar"] = np.clip(1 - (col(met, "PPFD_OUT_1_1_1") + col(met, "PPFD_BC_IN_1_1_1")) / ppfd_in.where(ppfd_in > 50), 0, 1)
    for d in range(1, 5):
        df[f"swc_level{d}"] = met[[c for c in swc_cols if c in met and c.split("_")[2] == str(d)]].mean(axis=1)
    from ..aet.thermal import surface_temperature
    df["tsurf"] = surface_temperature(df["lw_out"], df["lw_in"])
    df = df.join(flx.rename(columns={"LE": "le", "H": "h", "WS": "wind", "CO2": "co2"}), how="outer")
    df = _winds(df, wind_height)
    df["precip"] = df["precip"] * 48                                    # mm per half-hour -> rate [mm d-1]
    df["et_obs"] = df["le"] * 0.0864 / LAMBDA
    df = df.asfreq("30min")
    df.attrs = site_attrs(lat_deg, lon, elevation, wind_height=wind_height,
                          source=f"ICOS ETC L2 interim half-hourly ({fluxes}, {meteo})")
    return df


_HH = {  # FLUXNET name -> (ETkit name, factor); rates in ETkit daily units (W m-2 x 0.0864)
    "TA_F": ("tmean", 1), "RH": ("rh", 1), "SW_IN_F": ("rs", 0.0864), "NETRAD": ("rn", 0.0864),
    "G_F_MDS": ("g", 0.0864), "PA_F": ("pressure", 1), "P_F": ("precip", 1), "WS_F": ("wind", 1),
    "LW_IN_F": ("lw_in", 1), "LW_OUT": ("lw_out", 1), "PPFD_IN": ("ppfd", 0.0864), "CO2_F_MDS": ("co2", 1),
    "USTAR": ("ustar", 1), "LE_F_MDS": ("le", 1), "LE_CORR": ("le_corr", 1), "H_F_MDS": ("h", 1),
    "GPP_NT_VUT_REF": ("gpp", 1), "LE_F_MDS_QC": ("le_qc", 1),
}


def fluxnet_hh(path, lat_deg, lon, elevation, wind_height=None):
    """Half-hourly forcing and fluxes from a FLUXNET-format HH file (e.g. ICOS FLUXNET product).

    Same column names and units as :func:`etc_l2_hh` (rates in ETkit daily units,
    also precip; wind at 2 m when ``wind_height`` is given, ``wind_z`` measured), plus ``le_corr`` (energy-balance corrected LE),
    ``et_obs_ebc`` from it, ``gpp`` [µmol m-2 s-1, night-time partitioning],
    ``le_qc`` (0 measured, 1–3 gap-filled), ``ustar`` and ``swc_level1…`` from
    SWC_F_MDS_1…. Relative humidity is filled from TA_F and VPD_F where RH is
    missing; ``tsurf`` from the longwave radiometers (ε = 0.98).
    """
    want = set(_HH) | {"TIMESTAMP_START", "VPD_F"} | {f"SWC_F_MDS_{i}" for i in range(1, 7)}
    raw = _hh_index(_read_nested(path, want))
    df = pd.DataFrame({std: raw[c] * f for c, (std, f) in _HH.items() if c in raw}, index=raw.index)
    es = 0.6108 * np.exp(17.27 * raw["TA_F"] / (raw["TA_F"] + 237.3))
    rh_vpd = (100 * (1 - raw["VPD_F"] / 10 / es)).clip(1, 100)
    df["rh"] = df["rh"].fillna(rh_vpd) if "rh" in df else rh_vpd
    for c in sorted(c for c in raw if c.startswith("SWC_F_MDS_")):
        df[f"swc_level{c.rsplit('_', 1)[1]}"] = raw[c]
    if {"lw_out", "lw_in"} <= set(df):
        from ..aet.thermal import surface_temperature
        df["tsurf"] = surface_temperature(df["lw_out"], df["lw_in"])
    df = _winds(df, wind_height)
    df["precip"] = df["precip"] * 48                                    # mm per half-hour -> rate [mm d-1]
    df["et_obs"] = df["le"] * 0.0864 / LAMBDA
    if "le_corr" in df:
        df["et_obs_ebc"] = df["le_corr"] * 0.0864 / LAMBDA
    df = df.asfreq("30min")
    df.attrs = site_attrs(lat_deg, lon, elevation, wind_height=wind_height, source=f"FLUXNET HH {path}")
    return df
