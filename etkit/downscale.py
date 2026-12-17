"""Daily → sub-daily (hourly, half-hourly) disaggregation of radiation, PET and ET.

Daily values are distributed over the day with a weight shape that follows the
sun; the daily mean is conserved exactly. Two shapes:

- ``"cosz"`` (default): cosine of the solar zenith angle at the middle of each
  step, i.e. the shape of extraterrestrial radiation (FAO-56 eqs. 24–33,
  :cite:t:`allen_crop_1998`). Solar time includes the equation of time and the
  longitude offset from the time-zone meridian.
- ``"sine"``: a half sine between sunrise and sunset, as in the course code
  (``dwd.daylight``); slightly broader than ``"cosz"`` in the morning and evening.

Optional aerodynamic term: given sub-daily vapour pressure deficit ``vpd``, the
weight becomes ``rad_share * w_sun + (1 - rad_share) * w_vpd`` with ``w_vpd`` the
daytime VPD normalised per day. VPD peaks in the afternoon, so ET shifts later
than the sun, as observed (phase lag, :cite:t:`renner_using_2019`). A
``rad_share`` near the Priestley-Taylor share of the radiative term (~0.75) is a
reasonable default.

ETkit keeps rates in daily units, so the output is a rate [mm d-1] (or
[MJ m-2 d-1]) at each sub-daily step whose daily mean equals the input value.

The shape is a clear-sky, energy-limited idealisation: clouds, morning dew,
stomatal closure at noon and nocturnal ET are not resolved (``night_fraction``
puts a constant share at night). Check it against half-hourly data before
using sub-daily output quantitatively (docs/science.md: DE-Tha and DE-RuS).
"""

import numpy as np
import pandas as pd


def _solar(index, lat_deg, lon, utc_offset):
    """cos(zenith) and solar hour at timestamps given in local standard time (UTC + utc_offset)."""
    j = index.dayofyear.to_numpy()
    hour = (index.hour + index.minute / 60).to_numpy()
    b = 2 * np.pi * (j - 81) / 364
    eot = 0.1645 * np.sin(2 * b) - 0.1255 * np.cos(b) - 0.025 * np.sin(b)      # equation of time [h], FAO-56 eq. 32
    solar_hour = hour + (lon - 15 * utc_offset) / 15 + eot
    omega = np.pi / 12 * (solar_hour - 12)
    phi = np.radians(lat_deg)
    decl = 0.409 * np.sin(2 * np.pi * j / 365 - 1.39)                           # FAO-56 eq. 24
    cosz = np.sin(phi) * np.sin(decl) + np.cos(phi) * np.cos(decl) * np.cos(omega)
    ws = np.arccos(np.clip(-np.tan(phi) * np.tan(decl), -1, 1))                  # sunset hour angle
    return cosz, solar_hour, ws


def weights(days, lat_deg, lon, freq="1h", shape="cosz", utc_offset=None, night_fraction=0.0,
            vpd=None, rad_share=0.75):
    """Sub-daily weights (summing to 1 per day) for the days in ``days``.

    Parameters
    ----------
    days: DatetimeIndex of days (time of day ignored).
    lat_deg, lon: site coordinates [°], longitude positive east.
    freq: sub-daily step, e.g. "1h" or "30min"; timestamps mark the start of a step.
    shape: "cosz" (default) or "sine".
    utc_offset: hours of the data's local standard time relative to UTC
        (ICOS and FLUXNET: UTC+1 in central Europe; DWD hourly: UTC). Default:
        round(lon/15).
    night_fraction: share of the daily total spread evenly over the night steps.
    vpd: optional sub-daily vapour pressure deficit [kPa] at ``freq`` (same
        timestamps); mixes an aerodynamic weight into the daytime shape. Days
        without VPD fall back to the sun shape.
    rad_share: share of the sun-shaped weight when ``vpd`` is given (0..1).
    """
    utc_offset = round(lon / 15) if utc_offset is None else utc_offset
    days = pd.DatetimeIndex(days).normalize().unique()
    if len(days) == 0:
        return pd.Series(dtype=float)
    step = pd.Timedelta(freq)
    idx = pd.DatetimeIndex(np.concatenate([pd.date_range(d, d + pd.Timedelta("1D") - step, freq=freq) for d in days]))
    cosz, solar_hour, ws = _solar(idx + step / 2, lat_deg, lon, utc_offset)
    if shape == "cosz":
        w = np.clip(cosz, 0, None)
    elif shape == "sine":
        half = np.degrees(ws) / 15                                                  # half day length [h]
        x = (solar_hour - (12 - half)) / (2 * half)
        w = np.where((x > 0) & (x < 1), np.sin(np.pi * np.clip(x, 0, 1)), 0.0)
    else:
        raise ValueError("shape must be 'cosz' or 'sine'")
    w = pd.Series(w, index=idx)
    day = idx.normalize()
    w = w / w.groupby(day).transform("sum")
    if vpd is not None:
        v = pd.Series(vpd, dtype=float).reindex(idx).clip(lower=0).where(w > 0, 0.0).fillna(0.0)
        vsum = v.groupby(day).transform("sum")
        wv = (v / vsum.replace(0, np.nan)).fillna(w)                            # no VPD that day: sun shape
        w = rad_share * w + (1 - rad_share) * wv
    if night_fraction:
        night = (w == 0).astype(float)
        n_night = night.groupby(day).transform("sum").replace(0, np.nan)
        w = ((1 - night_fraction) * w + (night_fraction * night / n_night).fillna(0))
        w = w / w.groupby(day).transform("sum")
    return w


def to_subdaily(daily, lat_deg, lon, freq="1h", shape="cosz", utc_offset=None, night_fraction=0.0,
                vpd=None, rad_share=0.75):
    """Disaggregate a daily series (rate, e.g. PET [mm d-1] or rs [MJ m-2 d-1]) to ``freq``.

    Returns rates in the same daily units at each sub-daily step; their daily
    mean equals the input. Multiply by the step length in days to get amounts
    per step (e.g. mm per hour = rate / 24). See :func:`weights` for the arguments.

    >>> pet_hourly = et.downscale.to_subdaily(pet_daily, 50.96, 13.57, freq="1h", utc_offset=1)
    >>> pet_hourly = et.downscale.to_subdaily(pet_daily, 50.96, 13.57, "1h", utc_offset=1, vpd=vpd_hourly)
    """
    daily = pd.Series(daily, dtype=float)
    w = weights(daily.index, lat_deg, lon, freq, shape, utc_offset, night_fraction, vpd, rad_share)
    n = w.groupby(w.index.normalize()).transform("size")
    return (daily.reindex(w.index.normalize()).to_numpy() * w * n).rename(daily.name)
