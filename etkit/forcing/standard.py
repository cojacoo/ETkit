"""Standard forcing schema shared by all data sources.

Column names follow the pyet argument names, so a standardised DataFrame can
be passed straight to any method with :func:`call`. Site metadata is stored in
``DataFrame.attrs``.
"""

import inspect

import numpy as np
from numpy import deg2rad, log

COLUMNS = {
    "tmean": "mean air temperature [°C]",
    "tmax": "maximum air temperature [°C]",
    "tmin": "minimum air temperature [°C]",
    "rh": "mean relative humidity [%]",
    "rhmax": "maximum relative humidity [%]",
    "rhmin": "minimum relative humidity [%]",
    "ea": "actual vapour pressure [kPa]",
    "wind": "wind speed at 2 m [m s-1] (convert with wind_2m; ICOS/FLUXNET readers do this when wind_height is given)",
    "wind_z": "wind speed at measurement height wind_height [m s-1] (TSEB-PT)",
    "rs": "incoming solar radiation [MJ m-2 d-1]",
    "n": "sunshine duration [h]",
    "pressure": "air pressure [kPa]",
    "precip": "precipitation [mm d-1] (a rate also for sub-daily data: mm per half-hour × 48)",
    "pet": "potential ET [mm d-1] (input to AET methods)",
    "rn": "net radiation [MJ m-2 d-1] (sub-daily data: rate, W m-2 × 0.0864)",
    "g": "soil heat flux [MJ m-2 d-1]",
    "swc": "soil water content [vol-%]",
    "fapar": "fraction of absorbed photosynthetically active radiation [-]",
    "ppfd": "photosynthetic photon flux density [mol m-2 d-1]",
    "co2": "CO2 mole fraction [umol mol-1]",
    "tsurf": "radiometric surface temperature [°C]",
    "lai": "leaf area index [m2 m-2]",
}

ATTRS = {
    "lat": "latitude [rad] (pyet convention)",
    "lat_deg": "latitude [°]",
    "lon": "longitude [°]",
    "elevation": "elevation [m a.s.l.]",
    "wind_height": "original wind measurement height [m]",
    "canopy_height": "canopy height [m]",
    "biome": "IGBP land-cover class, e.g. 'ENF' (MOD16 parameters)",
    "source": "data source",
    "station_id": "station identifier",
    "name": "station name",
}


def wind_2m(u, z):
    """Wind speed at 2 m from measurement height z [m], FAO-56 eq. 47
    (:cite:t:`allen_crop_1998`), for a logarithmic profile over short grass."""
    return u * 4.87 / log(67.8 * z - 5.42)


def site_attrs(lat_deg, lon, elevation, **extra):
    """Build the standard ``attrs`` dict."""
    return dict(lat=deg2rad(lat_deg), lat_deg=lat_deg, lon=lon,
                elevation=elevation, **extra)


def call(func, forcing, **kwargs):
    """Call an ETkit method with the matching columns and attrs of ``forcing``.

    Columns that are entirely NaN are skipped, so a method falls back to its
    own alternatives (e.g. sunshine duration ``n`` when ``rs`` is missing).
    Explicit ``kwargs`` take precedence.

    >>> et.forcing.call(et.pm_fao56, df)
    """
    params = inspect.signature(func).parameters
    args = {k: forcing[k] for k in forcing.columns
            if k in params and forcing[k].notna().any()}
    args.update({k: v for k, v in forcing.attrs.items() if k in params})
    args.update(kwargs)
    lat = args.get("lat")
    if lat is not None and np.nanmax(np.abs(np.asarray(lat, float))) > np.pi / 2:
        raise ValueError("lat must be in radians (pyet convention); use site_attrs(lat_deg, ...) "
                         "or np.deg2rad(lat_deg).")
    return func(**args)
