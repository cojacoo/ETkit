"""Convert Meteostat daily data (https://meteostat.net) to the ETkit schema.

Fetch the data with the ``meteostat`` package (version 2); this module standardises it.

>>> station = meteostat.stations.meta("10488")
>>> daily = meteostat.daily(station.id, date(2023, 1, 1), date(2024, 12, 31)).fetch()
>>> df = et.forcing.from_meteostat(daily, station.latitude, station.elevation, station.longitude)
"""

import pandas as pd

from .standard import site_attrs, wind_2m


def from_meteostat(df, lat_deg, elevation, lon=None, wind_height=10.0):
    """Standardise a Meteostat daily DataFrame.

    Meteostat units: temperature °C, ``wspd`` km/h at ``wind_height`` (10 m
    for most SYNOP stations), ``rhum`` %, ``pres`` hPa, ``tsun`` min, ``prcp`` mm.

    Missing wind stays NaN.
    """
    conv = {
        "temp": ("tmean", 1.0),
        "tmax": ("tmax", 1.0),
        "tmin": ("tmin", 1.0),
        "rhum": ("rh", 1.0),
        "pres": ("pressure", 0.1),
        "wspd": ("wind", 1 / 3.6),
        "tsun": ("n", 1 / 60),
        "prcp": ("precip", 1.0),
    }
    out = pd.DataFrame({std: df[col].astype(float) * f for col, (std, f) in conv.items()
                        if col in df}, index=pd.DatetimeIndex(df.index))
    if "wind" in out:
        out["wind"] = wind_2m(out["wind"], wind_height)
    if "tmean" not in out and {"tmax", "tmin"} <= set(out):
        out["tmean"] = (out["tmax"] + out["tmin"]) / 2
    out.attrs = site_attrs(lat_deg, lon, elevation, wind_height=wind_height,
                           source="Meteostat")
    return out
