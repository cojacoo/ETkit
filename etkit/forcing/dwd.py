"""Daily station data from the DWD Climate Data Center (opendata.dwd.de).

Adapted from the course module ``dwd.py`` (C. Jackisch, v0.6, 2026). Uses only
the standard library for downloads. Data: DWD CDC, licence CC BY 4.0
(https://opendata.dwd.de/climate_environment/CDC/Terms_of_use.pdf).

Products used: daily ``kl`` (climate; recent + historical) and daily ``solar``
(global radiation, a subset of stations).
"""

import io
import re
import urllib.request
import zipfile

import pandas as pd

from .standard import site_attrs, wind_2m

BASE = "https://opendata.dwd.de/climate_environment/CDC/observations_germany/climate/daily/"

# DWD daily KL column -> (standard name, factor). DWD units: °C, %, hPa, m/s, mm, h.
_KL = {
    "TMK": ("tmean", 1.0),
    "TXK": ("tmax", 1.0),
    "TNK": ("tmin", 1.0),
    "UPM": ("rh", 1.0),
    "VPM": ("ea", 0.1),       # hPa -> kPa
    "PM": ("pressure", 0.1),  # hPa -> kPa
    "FM": ("wind", 1.0),      # at sensor height, converted to 2 m below
    "SDK": ("n", 1.0),
    "RSK": ("precip", 1.0),
}


def _get(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        return r.read()


def _read_zip(content):
    z = zipfile.ZipFile(io.BytesIO(content))
    name = [n for n in z.namelist() if n.startswith("produkt")][0]
    df = pd.read_csv(z.open(name), sep=";", na_values=[-999, "-999"],
                     skipinitialspace=True)
    df.columns = df.columns.str.strip()
    df.index = pd.to_datetime(df["MESS_DATUM"].astype(str).str[:8], format="%Y%m%d")
    return df


def _find(folder, pattern):
    html = _get(BASE + folder).decode("latin1")
    hits = re.findall(r'href="(' + pattern + r')"', html)
    return BASE + folder + hits[0] if hits else None


def stations():
    """DWD station list for the daily KL product as DataFrame (index: station id)."""
    raw = _get(BASE + "kl/historical/KL_Tageswerte_Beschreibung_Stationen.txt")
    df = pd.read_fwf(io.BytesIO(raw), skiprows=2, header=None, encoding="latin1")
    df = df.iloc[:, :9]
    df.columns = ["station_id", "start", "end", "elevation", "lat", "lon",
                  "name", "state", "access"]
    df["start"] = pd.to_datetime(df["start"].astype(str), format="%Y%m%d")
    df["end"] = pd.to_datetime(df["end"].astype(str), format="%Y%m%d")
    return df.set_index("station_id")


def station(name_or_id, station_list=None):
    """Metadata of one station. A name matches case-insensitively; among several
    matches an exact name wins, then the most recent and longest record."""
    st = stations() if station_list is None else station_list
    if isinstance(name_or_id, int):
        sel = st.loc[[name_or_id]]
    else:
        sel = st[st["name"].str.contains(name_or_id, case=False, na=False, regex=False)]
        exact = sel[sel["name"].str.lower() == name_or_id.lower()]
        sel = exact if len(exact) else sel
        if len(sel) == 0:
            raise ValueError(f"No DWD station matches '{name_or_id}'.")
        sel = sel.assign(dur=sel["end"] - sel["start"]).sort_values(
            ["end", "dur"], ascending=False)
    row = sel.iloc[0]
    return dict(station_id=int(sel.index[0]), name=row["name"], lat_deg=float(row["lat"]),
                lon=float(row["lon"]), elevation=float(row["elevation"]))


def daily(name_or_id, start=None, end=None, period="all", wind_height=10.0):
    """Daily forcing of a DWD station in the ETkit standard schema.

    Parameters
    ----------
    name_or_id: str or int
        station name (partial match) or DWD station id.
    start, end: str or datetime, optional
        period to return.
    period: {"all", "recent", "historical"}
        which DWD archive(s) to read. "all" merges both, recent data win on overlap.
    wind_height: float
        anemometer height [m] for the conversion of FM to 2 m (FAO-56 eq. 47).
        DWD standard is 10 m; check the station metadata for exceptions.

    Returns
    -------
    pandas.DataFrame with standard columns (see ``etkit.forcing.COLUMNS``) and
    site metadata in ``attrs``. Solar radiation ``rs`` is included where the
    station has daily solar data; otherwise use sunshine duration ``n``.
    """
    meta = station(name_or_id)
    sid = f"{meta['station_id']:05d}"
    parts = []
    if period in ("all", "historical"):
        url = _find("kl/historical/", rf"tageswerte_KL_{sid}_[0-9_]+_hist\.zip")
        if url:
            parts.append(_read_zip(_get(url)))
    if period in ("all", "recent"):
        try:
            parts.append(_read_zip(_get(f"{BASE}kl/recent/tageswerte_KL_{sid}_akt.zip")))
        except Exception:  # station without recent data
            pass
    if not parts:
        raise ValueError(f"No daily KL data for station {sid}.")
    raw = pd.concat(parts)
    raw = raw[~raw.index.duplicated(keep="last")].sort_index()

    df = pd.DataFrame({std: raw[col] * f for col, (std, f) in _KL.items()
                       if col in raw}, index=raw.index)
    df["wind"] = wind_2m(df["wind"], wind_height)

    url = _find("solar/", rf"tageswerte_ST_{sid}_row\.zip")
    if url:
        sol = _read_zip(_get(url))
        df["rs"] = (sol["FG_STRAHL"] * 0.01).reindex(df.index)  # J cm-2 -> MJ m-2

    df = df.loc[start:end].asfreq("D")
    df.attrs = site_attrs(meta["lat_deg"], meta["lon"], meta["elevation"],
                          wind_height=wind_height, source="DWD CDC daily kl",
                          station_id=meta["station_id"], name=meta["name"])
    return df
