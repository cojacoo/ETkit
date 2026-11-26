"""Actual ET from the complementary relationship (Bouchet, 1963).

"""

from numpy import full_like, log, sqrt, where

from ..combination import _lambda_gamma_dlt_ea_es
from ..meteo_utils import calc_e0, calc_vpc, extraterrestrial_r
from ..rad_utils import calc_rad_net
from ..utils import check_rh, clip_zeros, get_index, pet_out


def _tws_bisect(tmean, beta_gamma, ea, n_iter=60):
    """Solve T - Ta - (beta/gamma)(e*(T) - ea) = 0 on [Tdew, Ta] by bisection.

    For beta < 0 the root is bracketed by the dew point and Ta. For beta >= 0
    the root lies at or above Ta, and the caller caps it at Ta.
    """
    x = log(ea / 0.6108)
    lo = 237.3 * x / (17.27 - x)  # dew point, inverse of FAO-56 eq. 11
    hi = full_like(lo, 1.0) * tmean
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        f = mid - tmean - beta_gamma * (calc_e0(mid) - ea)
        lo = where(f < 0, mid, lo)
        hi = where(f < 0, hi, mid)
    return 0.5 * (lo + hi)


def szilagyi_jozsa(
    tmean,
    wind=None,
    rs=None,
    rn=None,
    tmax=None,
    tmin=None,
    rhmax=None,
    rhmin=None,
    rh=None,
    pressure=None,
    elevation=None,
    lat=None,
    ea=None,
    alpha=1.31,
    aw=2.626,
    bw=1.381,
    albedo=0.23,
    clip_zero=True,
):
    """Actual evapotranspiration after :cite:t:`szilagyi_new_2008`.

    Parameters
    ----------
    tmean: pandas.Series
        average day temperature [°C].
    wind: pandas.Series, optional
        mean day wind speed at 2 m [m/s]. If None, Penman evaporation is
        approximated without wind after :cite:t:`valiantzas_simplified_2006`
        (needs rs, lat and rh or rhmax/rhmin).
    rs: pandas.Series, optional
        incoming solar radiation [MJ m-2 d-1].
    rn: pandas.Series, optional
        net radiation [MJ m-2 d-1].
    tmax, tmin: pandas.Series, optional
        maximum / minimum day temperature [°C].
    rhmax, rhmin, rh: pandas.Series, optional
        maximum / minimum / mean daily relative humidity [%].
    pressure: float or pandas.Series, optional
        atmospheric pressure [kPa].
    elevation: float, optional
        the site elevation [m].
    lat: float, optional
        the site latitude [rad].
    ea: pandas.Series, optional
        actual vapor pressure [kPa].
    alpha: float, optional
        Priestley-Taylor coefficient. 1.31 after :cite:t:`szilagyi_new_2008`.
    aw, bw: float, optional
        Penman wind function f(u) = aw + bw u [mm d-1 kPa-1]. The defaults are
        Penman (1948) in SI units; use aw=1.313, bw=1.381 for Penman (1956).
    albedo: float, optional
        surface albedo [-].
    clip_zero: bool, optional
        if True, replace all negative values with 0.

    Returns
    -------
    pandas.Series containing the calculated actual evapotranspiration [mm d-1].

    Notes
    -----
    Complementary relationship in the form of :cite:t:`szilagyi_new_2008`:

    .. math:: ET = 2 E_{PT}(T_{ws}) - E_{Pen}

    E_Pen is Penman's (1948) evaporation. E_PT is Priestley-Taylor evaporation
    evaluated at the wet-environment surface temperature T_ws, found from
    the Bowen ratio of a wet surface:

    .. math:: \\frac{R_n - \\lambda E_{Pen}}{\\lambda E_{Pen}} =
        \\gamma \\frac{T_{ws} - T_a}{e^*(T_{ws}) - e_a}

    T_ws is capped at T_a. Days with Rn <= 0.1 MJ m-2 d-1 or E_Pen <= 0
    return NaN.

    """
    pressure, gamma, dlt, lambd, ea, es = _lambda_gamma_dlt_ea_es(
        elevation, pressure, tmean, tmax, tmin, rhmax, rhmin, rh, ea
    )
    rn = calc_rad_net(
        tmean, rn, rs, lat, None, None, tmax, tmin, rhmax, rhmin, rh,
        elevation, None, 1.35, -0.35, ea, albedo, 0.25, 0.5, None,
    )
    if wind is not None:
        epen = (dlt * rn / lambd + gamma * (aw + bw * wind) * (es - ea)) / (
            dlt + gamma
        )
    else:
        if rs is None or lat is None:
            raise ValueError("Without wind, rs and lat are needed (Valiantzas, 2006).")
        rhm = check_rh(rh) if rh is not None else (check_rh(rhmax) + check_rh(rhmin)) / 2
        ra = extraterrestrial_r(get_index(tmean), lat).values
        epen = (
            0.047 * rs * sqrt(tmean + 9.5)
            - 2.4 * (rs / ra) ** 2
            + 0.09 * (tmean + 20) * (1 - rhm / 100)
        )
    valid = (rn > 0.1) & (epen > 0)
    epen = epen.where(valid)
    beta_gamma = (rn / (lambd * epen) - 1) / gamma
    tws = _tws_bisect(tmean.values, beta_gamma.values, ea.values)
    tws = where(tws > tmean.values, tmean.values, tws)
    dlt_ws = calc_vpc(tws)
    ept = alpha * dlt_ws / (dlt_ws + gamma) * rn / lambd
    et = 2 * ept - epen
    et = clip_zeros(et, clip_zero)
    return pet_out(tmean, et, "Szilagyi-Jozsa")
