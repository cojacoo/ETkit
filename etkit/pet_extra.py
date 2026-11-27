"""PET methods added in ETkit (not in pyet 1.5.0)."""

import inspect

from numpy import asarray

from .combination import penman
from .meteo_utils import calc_e0, calc_ea, calc_lambda, calc_press, calc_psy, calc_rho
from .utils import clip_zeros, get_index, pet_out

# (constant, elevation coefficient) of the two published Turc-Wendling variants
TURC_WENDLING = {
    "dvwk": (162.0, 0.0003),     # H = 0 below 200 m, capped at 600 m (Ruhr-Uni Bochum Formelsammlung)
    "wendling1995": (165.0, 0.00019),  # capped at 600 m (LANUV NRW Klimaatlas, after Wendling 1995)
}


# Monthly Haude factors f [mm hPa-1 d-1] for the daily proxy e_s(tmax) - ea.
# Fitted (least squares) to DWD's operational Haude PET (AMBAV VPGH) at
# Dresden-Klotzsche 1991-2010; validation 2011-2025: +2 % (KGE 0.95), Chemnitz
# 2011-2025: +7 % (KGE 0.92). pyet's table (0.27-0.39) with this proxy gives
# about 1.6x VPGH. TODO: compare with DVWK-M 238 (1996) / DWA-M 504.
HAUDE_F = (0.148, 0.167, 0.180, 0.268, 0.261, 0.240, 0.224, 0.223, 0.215, 0.183, 0.149, 0.136)


def haude_daily(tmax, ea, k=1.0, clip_zero=True):
    """Haude (1955) PET from daily data: the 14:00 values are approximated.

    .. math:: PET = k f_{month} (e_s(T_{max}) - e_a)

    Haude's method needs the vapour pressure deficit at 14:00. With daily data
    the best proxies are T14 ≈ tmax and e14 ≈ the daily mean vapour pressure
    ``ea`` [kPa] (vapour pressure changes little over the day). Feeding daily
    *mean* temperature and humidity into :func:`etkit.haude` instead
    underestimates the deficit by about half, which gives a PET below measured
    forest ET. The monthly factors ``HAUDE_F`` are fitted to DWD's Haude PET
    (AMBAV VPGH); see the comment there.
    """
    month = get_index(tmax).month
    f = asarray([HAUDE_F[m - 1] for m in month])
    pet = k * f * (calc_e0(tmax) - ea) * 10  # kPa -> hPa
    return pet_out(tmax, clip_zeros(pet, clip_zero), "Haude (daily)")


def turc_wendling(tmean, rs, elevation=0.0, k=1.0, variant="wendling1995", clip_zero=True):
    """Grass reference ET after Turc (1961) as modified by :cite:t:`wendling_berechnung_1995`.

    .. math:: ET = \\frac{(R_G + 93 k)(T + 22)}{c (T + 123)(1 + c_h H)}

    Parameters
    ----------
    tmean: pandas.Series [°C]; rs: global radiation [MJ m-2 d-1] (converted
    to J cm-2 d-1 inside); elevation H [m]; k: coastal factor (1.0 inland;
    0.6 within 50 km of the coast in the DVWK variant, 0.5 in Wendling 1995).
    variant: "dvwk" (c = 162, c_h = 0.0003, H = 0 below 200 m) or
    "wendling1995" (c = 165, c_h = 0.00019). H is capped at 600 m in both.

    The published constants differ between sources; see docs/science.md.
    "wendling1995" is the default: it is closer to DWD's FAO-56 ETo at
    Chemnitz (−14 % vs −16 % for "dvwk", 2015–2025).
    """
    c, ch = TURC_WENDLING[variant]
    h = min(max(elevation, 0.0), 600.0)
    if variant == "dvwk" and h <= 200:
        h = 0.0
    et = (100 * rs + 93 * k) * (tmean + 22) / (c * (tmean + 123) * (1 + ch * h))
    return pet_out(tmean, clip_zeros(et, clip_zero), "Turc-Wendling")


def penman_open_water(tmean, wind, albedo=0.08, aw=1.313, bw=1.381, **kwargs):
    """Open-water evaporation with Penman's equation as recommended by
    :cite:t:`mcmahon_estimating_2013` (Supplement S4).

    Albedo 0.08 for open water and the Penman (1956) wind function
    f(u) = 1.313 + 1.381 u2 [mm d-1 kPa-1], which reproduces Lake Hefner and
    the Rothamsted tank; Penman's 1948 function (2.626 + 1.381 u2, the
    :func:`etkit.penman` default) overestimates large-lake evaporation by
    10–15 % (Shuttleworth 1992). Other arguments as in :func:`etkit.penman`.
    """
    return penman(tmean, wind, albedo=albedo, aw=aw, bw=bw, **kwargs).rename(
        "Penman_open_water")


_sig = inspect.signature(penman)
penman_open_water.__signature__ = _sig.replace(parameters=[
    p.replace(default={"albedo": 0.08, "aw": 1.313}.get(p.name, p.default))
    for p in _sig.parameters.values()])


def mcnaughton_black(tmean, ea=None, rh=None, rs_canopy=100.0, pressure=None, elevation=None,
                     clip_zero=True):
    """Imposed evaporation of a well-coupled (tall, rough) canopy,
    :cite:t:`mcnaughton_study_1973`.

    .. math:: \\lambda ET = \\frac{\\rho c_p D}{\\gamma r_s}

    For forests the aerodynamic resistance is small against the canopy
    resistance, so ET follows the vapour pressure deficit D and r_s, not the
    available energy (decoupling coefficient Ω → 0, Jarvis & McNaughton 1986).

    ea: actual vapour pressure [kPa], or rh: mean relative humidity [%]; rs_canopy: canopy (bulk stomatal)
    resistance [s m-1]. The 100 s m-1 default is an ETkit choice for a
    transpiring conifer canopy, not a published constant: calibrate it.
    """
    pressure = calc_press(elevation, pressure)
    ea = calc_ea(tmean=tmean, rh=rh, ea=ea)
    d = (calc_e0(tmean) - ea).clip(lower=0)
    rcp = calc_rho(pressure, tmean, ea) * 1.013e-3 * 86400  # MJ m-3 K-1 per day
    et = rcp * d / (calc_psy(pressure) * rs_canopy) / calc_lambda(tmean)
    return pet_out(tmean, clip_zeros(et, clip_zero), "McNaughton-Black")
