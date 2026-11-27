"""Actual ET from the complementary relationship (CR) of :cite:t:`bouchet_evapotranspiration_1963`.

Two CR formulations by Szilagyi and co-workers, sharing the same terms:

- :func:`szilagyi_jozsa`: symmetric linear CR, ET = 2 Ew - Ep :cite:p:`szilagyi_new_2008`.
- :func:`szilagyi`: calibration-free nonlinear "full flux" CR
  :cite:p:`szilagyi_calibration-free_2017,szilagyi_thermodynamic_2021`.
"""

from numpy import clip, exp, full_like, log, sqrt, where

from ..combination import _lambda_gamma_dlt_ea_es
from ..meteo_utils import calc_e0, calc_vpc, extraterrestrial_r
from ..rad_utils import calc_rad_net
from ..utils import check_rh, clip_zeros, get_index, pet_out


def _tws_bisect(tmean, beta_gamma, ea, n_iter=60):
    """Solve T - Ta - (beta/gamma)(e*(T) - ea) = 0 on [Tdew, Ta] by bisection.

    For beta < 0 the root is bracketed by the dew point and Ta. For beta >= 0
    the root lies at or above Ta and the result is Ta, i.e. T_ws is capped at
    Ta :cite:p:`szilagyi_thermodynamic_2021`.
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


def _cr_terms(tmean, wind, rs, rn, g, tmax, tmin, rhmax, rhmin, rh, pressure,
              elevation, lat, ea, aw, bw, albedo):
    """Penman Ep, wet-surface temperature T_ws (capped at Ta) and helpers.

    All evaporation terms in mm d-1, i.e. Qn = (Rn - G) / lambda.
    """
    pressure, gamma, dlt, lambd, ea, es = _lambda_gamma_dlt_ea_es(
        elevation, pressure, tmean, tmax, tmin, rhmax, rhmin, rh, ea
    )
    rn = calc_rad_net(
        tmean, rn, rs, lat, None, None, tmax, tmin, rhmax, rhmin, rh,
        elevation, None, 1.35, -0.35, ea, albedo, 0.25, 0.5, None,
    )
    qn = (rn - g) / lambd
    if wind is not None:
        fu = aw + bw * wind
        ep = (dlt * qn + gamma * fu * (es - ea)) / (dlt + gamma)
    else:
        if rs is None or lat is None:
            raise ValueError("Without wind, rs and lat are needed (Valiantzas, 2006).")
        fu = None
        rhm = check_rh(rh) if rh is not None else (check_rh(rhmax) + check_rh(rhmin)) / 2
        ra = extraterrestrial_r(get_index(tmean), lat).values
        ep = (
            0.047 * rs * sqrt(tmean + 9.5)
            - 2.4 * (rs / ra) ** 2
            + 0.09 * (tmean + 20) * (1 - rhm / 100)
        )
    valid = (rn > 0.1) & (ep > 0)
    ep = ep.where(valid)
    beta_gamma = (qn / ep - 1) / gamma  # Bowen ratio of the wet patch / gamma
    tws = _tws_bisect(tmean.values, beta_gamma.values, ea.values)
    return dict(ep=ep, qn=qn, tws=tws, gamma=gamma, ea=ea, es=es, dlt=dlt, fu=fu)


def _priestley_taylor_at(t, qn, gamma, alpha):
    d = calc_vpc(t)
    return alpha * d / (d + gamma) * qn


_DOC_INPUTS = """
    tmean: pandas.Series
        average temperature [°C].
    wind: pandas.Series, optional
        mean wind speed at 2 m [m/s].
    rs: pandas.Series, optional
        incoming solar radiation [MJ m-2 d-1].
    rn: pandas.Series, optional
        net radiation [MJ m-2 d-1].
    g: float or pandas.Series, optional
        soil heat flux [MJ m-2 d-1].
    tmax, tmin: pandas.Series, optional
        maximum / minimum temperature [°C].
    rhmax, rhmin, rh: pandas.Series, optional
        maximum / minimum / mean relative humidity [%].
    pressure: float or pandas.Series, optional
        atmospheric pressure [kPa].
    elevation: float, optional
        the site elevation [m].
    lat: float, optional
        the site latitude [rad].
    ea: pandas.Series, optional
        actual vapor pressure [kPa].
    albedo: float, optional
        surface albedo [-].
    clip_zero: bool, optional
        if True, replace all negative values with 0."""


def szilagyi_jozsa(
    tmean,
    wind=None,
    rs=None,
    rn=None,
    g=0,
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
    tmean, wind, rs, rn, g, tmax, tmin, rhmax, rhmin, rh, pressure, elevation,
    lat, ea, albedo, clip_zero:
        see :func:`szilagyi`. If ``wind`` is None, Penman evaporation is
        approximated after :cite:t:`valiantzas_simplified_2006`
        (needs rs, lat and rh or rhmax/rhmin).
    alpha: float, optional
        Priestley-Taylor coefficient. 1.31 after :cite:t:`szilagyi_new_2008`.
    aw, bw: float, optional
        Penman wind function f(u) = aw + bw u [mm d-1 kPa-1], Penman (1948).

    Returns
    -------
    pandas.Series containing the calculated actual evapotranspiration [mm d-1].

    Notes
    -----
    Symmetric linear CR :cite:p:`szilagyi_new_2008`:

    .. math:: ET = 2 E_w - E_p, \\quad E_w = \\alpha \\frac{\\Delta(T_{ws})}
        {\\Delta(T_{ws}) + \\gamma} \\frac{R_n - G}{\\lambda}

    E_p is Penman (1948). T_ws, the wet-surface temperature, solves the Bowen
    ratio of a small wet patch,

    .. math:: \\frac{Q_n - E_p}{E_p} = \\gamma \\frac{T_{ws} - T_a}{e^*(T_{ws}) - e_a}

    and is capped at T_a :cite:p:`szilagyi_thermodynamic_2021`. Days with
    Rn <= 0.1 MJ m-2 d-1 or E_p <= 0 return NaN. Superseded by the nonlinear
    formulation in :func:`szilagyi`.

    """
    t = _cr_terms(tmean, wind, rs, rn, g, tmax, tmin, rhmax, rhmin, rh,
                  pressure, elevation, lat, ea, aw, bw, albedo)
    ew = _priestley_taylor_at(t["tws"], t["qn"], t["gamma"], alpha)
    et = 2 * ew - t["ep"]
    et = clip_zeros(et, clip_zero)
    return pet_out(tmean, et, "Szilagyi-Jozsa")


def szilagyi(
    tmean,
    wind,
    rs=None,
    rn=None,
    g=0,
    tmax=None,
    tmin=None,
    rhmax=None,
    rhmin=None,
    rh=None,
    pressure=None,
    elevation=None,
    lat=None,
    ea=None,
    alpha=1.15,
    aw=2.6,
    bw=1.404,
    albedo=0.23,
    nonlinear=True,
    clip_zero=True,
):
    """Actual evapotranspiration from the calibration-free nonlinear CR of
    :cite:t:`szilagyi_calibration-free_2017`, as derived in
    :cite:t:`szilagyi_thermodynamic_2021` ("full flux" version).

    Parameters
    ----------""" + _DOC_INPUTS + """
    alpha: float, optional
        Priestley-Taylor coefficient. 1.15 after
        :cite:t:`szilagyi_calibration-free_2017` (CONUS, monthly);
        :cite:t:`szilagyi_thermodynamic_2021` calibrated 1.14 at seven
        Australian FLUXNET sites.
    aw, bw: float, optional
        Penman wind function f(u) = aw + bw u [mm d-1 kPa-1]. Default
        0.26 (1 + 0.54 u) mm d-1 hPa-1 :cite:p:`szilagyi_thermodynamic_2021`.
    nonlinear: bool, optional
        if True, y = 2X^2 - X^3 :cite:p:`brutsaert_generalized_2015,szilagyi_calibration-free_2017`;
        if False, the linear CR y = X.

    Returns
    -------
    pandas.Series containing the calculated actual evapotranspiration [mm d-1].

    Notes
    -----
    With Qn = (Rn - G) / lambda in mm d-1:

    - E_p: Penman (1948) at the air temperature T_a.
    - E_w: Priestley-Taylor at the wet-surface temperature T_ws of
      :cite:t:`szilagyi_new_2008`, capped at T_a.
    - E_p,dry: Penman with e_a = 0 at the dry-environment air temperature
      T_a,dry = T_a + e_a / gamma (eq. 7 in :cite:t:`szilagyi_thermodynamic_2021`).

    .. math:: X = \\frac{E_{p,dry} - E_p}{E_{p,dry} - E_w} \\frac{E_w}{E_p},
        \\quad y = \\frac{E}{E_p} = 2X^2 - X^3

    X is clipped to [0, 1], so 0 <= E <= E_p.

    The CR targets monthly or longer means. :cite:t:`szilagyi_thermodynamic_2021`
    advises against routine daily application, and near sudden wetness
    contrasts (e.g. coasts). Use monthly mean forcing (with rn), or aggregate
    the daily output over at least a month.

    """
    t = _cr_terms(tmean, wind, rs, rn, g, tmax, tmin, rhmax, rhmin, rh,
                  pressure, elevation, lat, ea, aw, bw, albedo)
    ep, qn, gamma = t["ep"], t["qn"], t["gamma"]
    ew = _priestley_taylor_at(t["tws"], qn, gamma, alpha)
    tadry = tmean + t["ea"] / gamma
    ddry = calc_vpc(tadry)
    epdry = (ddry * qn + gamma * t["fu"] * calc_e0(tadry)) / (ddry + gamma)
    x = (epdry - ep) / (epdry - ew) * ew / ep
    x = clip(x.where(epdry > ew), 0, 1)
    y = 2 * x**2 - x**3 if nonlinear else x
    et = clip_zeros(y * ep, clip_zero)
    return pet_out(tmean, et, "Szilagyi")


def brutsaert_stricker(
    tmean,
    wind,
    rs=None,
    rn=None,
    g=0,
    tmax=None,
    tmin=None,
    rhmax=None,
    rhmin=None,
    rh=None,
    pressure=None,
    elevation=None,
    lat=None,
    ea=None,
    alpha=1.26,
    aw=2.626,
    bw=1.381,
    albedo=0.23,
    clip_zero=True,
):
    """Advection-aridity (AA) actual ET after :cite:t:`brutsaert_advection-aridity_1979`.

    Parameters as in :func:`szilagyi_jozsa`; alpha is the Priestley-Taylor
    coefficient (1.26).

    Notes
    -----
    Symmetric linear CR with E_w evaluated at air temperature:

    .. math:: ET = 2 E_w - E_p = (2\\alpha - 1) \\frac{\\Delta}{\\Delta + \\gamma}
        \\frac{R_n - G}{\\lambda} - \\frac{\\gamma}{\\Delta + \\gamma} f(u) (e_s - e_a)

    E_p is Penman (1948). Using Δ(T_a) instead of Δ(T_ws) is the difference to
    :func:`szilagyi_jozsa` :cite:p:`szilagyi_new_2008`. Days with
    Rn <= 0.1 MJ m-2 d-1 or E_p <= 0 return NaN.
    """
    t = _cr_terms(tmean, wind, rs, rn, g, tmax, tmin, rhmax, rhmin, rh,
                  pressure, elevation, lat, ea, aw, bw, albedo)
    ew = _priestley_taylor_at(tmean, t["qn"], t["gamma"], alpha)
    et = clip_zeros(2 * ew - t["ep"], clip_zero)
    return pet_out(tmean, et, "Brutsaert-Stricker")


def granger_gray(
    tmean,
    wind,
    rs=None,
    rn=None,
    g=0,
    tmax=None,
    tmin=None,
    rhmax=None,
    rhmin=None,
    rh=None,
    pressure=None,
    elevation=None,
    lat=None,
    ea=None,
    aw=2.626,
    bw=1.381,
    albedo=0.23,
    clip_zero=True,
):
    """Actual ET from the generalised Penman equation of :cite:t:`granger_evaporation_1989`.

    Parameters as in :func:`szilagyi_jozsa`.

    Notes
    -----
    .. math:: ET = \\frac{\\Delta G Q_n + \\gamma G E_a}{\\Delta G + \\gamma}, \\quad
        G = \\frac{1}{0.793 + 0.20 e^{4.902 D}} + 0.006 D, \\quad
        D = \\frac{E_a}{E_a + Q_n}

    with the drying power E_a = f(u)(e_s - e_a) (Penman 1948 wind function),
    Q_n = (R_n - G)/λ and the relative drying power D. The relative
    evaporation G is the 1989 empirical fit; Granger & Pomeroy (1997) later
    revised it. Days with Rn <= 0.1 MJ m-2 d-1 return NaN.
    """
    t = _cr_terms(tmean, wind, rs, rn, g, tmax, tmin, rhmax, rhmin, rh,
                  pressure, elevation, lat, ea, aw, bw, albedo)
    qn = t["qn"].where(t["ep"].notna())
    dry = t["fu"] * (t["es"] - t["ea"])
    d = dry / (dry + qn)
    gg = 1 / (0.793 + 0.20 * exp(4.902 * d)) + 0.006 * d
    et = (t["dlt"] * gg * qn + t["gamma"] * gg * dry) / (t["dlt"] * gg + t["gamma"])
    return pet_out(tmean, clip_zeros(et, clip_zero), "Granger-Gray")
