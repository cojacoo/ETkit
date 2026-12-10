"""ET from radiometric surface temperature: STIC and TSEB-PT.

Both are instantaneous energy-balance models built for thermal remote sensing.
Use them on half-hourly data (rates as mm d-1 equivalents, inputs rn/g in
MJ m-2 d-1 equivalents = W m-2 × 0.0864) and aggregate the output; on daily
means they lose their physical meaning (surface-air temperature differences
average out). Surface temperature can come from a tower's longwave
radiometers, see :func:`surface_temperature`.

- ``stic``: Surface Temperature Initiated Closure, :cite:t:`mallick_surface_2014`,
  :cite:t:`mallick_reintroducing_2015`. Analytical closure, no resistance
  parameterisation.
- ``tseb_pt``: Two-Source Energy Balance, Priestley-Taylor initialisation,
  series resistances, :cite:t:`norman_source_1995`, :cite:t:`kustas_evaluation_1999`.
"""

import numpy as np
import pandas as pd

from ..meteo_utils import calc_e0, calc_lambda, calc_press, calc_psy, calc_rho, calc_vpc

SIGMA = 5.67e-8
CP = 1013.0
K = 0.41
GRAV = 9.81


def surface_temperature(lw_out, lw_in, emissivity=0.98):
    """Radiometric surface temperature [°C] from up- and downwelling longwave [W m-2].

    T_s = ((LW_out - (1 - ε) LW_in) / (ε σ))^(1/4).
    """
    return ((lw_out - (1 - emissivity) * lw_in) / (emissivity * SIGMA)) ** 0.25 - 273.15


def _magnus(t):
    """Saturation vapour pressure [hPa] and its slope [hPa K-1] (FAO-56 Magnus form)."""
    e = 6.108 * np.exp(17.27 * t / (t + 237.3))
    return e, 4098 * e / (t + 237.3) ** 2


def _out(idx, lam, le, name, full, **extra):
    et = pd.Series(np.asarray(le * 0.0864 / lam, float), index=idx, name=name)   # W m-2 -> mm d-1
    if not full:
        return et
    return pd.DataFrame({"ET": et, **{k: np.asarray(v, float) for k, v in extra.items()}}, index=idx)


def stic(tsurf, tmean, rh, rn, g=0.0, alpha=1.26, closure="2015", pressure=None,
         elevation=0.0, full=False):
    """STIC actual ET [mm d-1 rate] after :cite:t:`mallick_surface_2014` (2015 closure).

    The surface vapour pressure follows from the surface temperature T_s and
    the dew point T_d through the surface dew-point temperature T_sd
    (linearised saturation curve):

    .. math::
        T_{sd} = \\frac{e^*_s - e_a - s_3 T_s + s_1 T_d}{s_1 - s_3}, \\quad
        M = \\frac{s_1 (T_{sd} - T_d)}{s_2 (T_s - T_d)}, \\quad
        e_s = e_a + M (e^*_s - e_a)

    (s_1, s_3 slopes at T_d and T_s, s_2 = (e*_s − e_a)/(T_s − T_d)). The
    closure gives the evaporative fraction and both conductances:

    .. math::
        Λ = \\frac{2αΔ(e_s - e_a)}{(e_s - e_a)(2Δ + 2γ) + γ(1 + M)(e^*_s - e_s)}, \\quad
        g_A = \\frac{Λ φ γ}{ρ c_p (e_s - e_a)}, \\quad
        g_S = g_A \\frac{e_s - e_a}{e^*_s - e_s}

    and λE from Penman-Monteith with g_A, g_S and φ = R_n − G.

    Parameters
    ----------
    tsurf, tmean [°C]; rh [%]; rn, g [MJ m-2 d-1 rate]; alpha: Priestley-Taylor α;
    closure: "2015" (moisture term γ(1+M), Mallick et al. 2015) or "2014" (γ·1).
    full: DataFrame with ET, M (surface moisture), gA, gS [m s-1], EF.

    Notes
    -----
    The JPL code (STIC-JPL) adds empirical switches for dry and sparse
    surfaces (root-zone moisture, FVC ≤ 0.25) and an iteration of the
    canopy-air vapour pressure; they are not included. By day λE is capped at φ, as there. Use half-hourly data.
    """
    pressure = calc_press(elevation, pressure)
    gam = calc_psy(pressure, tmean) * 10                            # hPa K-1
    es_a, dlt = _magnus(tmean)
    ea = es_a * np.clip(rh, 1, 100) / 100
    td = 237.3 * np.log(ea / 6.108) / (17.27 - np.log(ea / 6.108))  # dew point (inverse Magnus)
    es_s, s3 = _magnus(tsurf)
    _, s1 = _magnus(td)
    with np.errstate(divide="ignore", invalid="ignore"):
        tsd = (es_s - ea - s3 * tsurf + s1 * td) / (s1 - s3)
        s2 = (es_s - ea) / (tsurf - td)
        m = np.clip(s1 * (tsd - td) / (s2 * (tsurf - td)), 1e-4, 0.9999)
    e_surf = ea + m * (es_s - ea)
    grad, deficit = e_surf - ea, es_s - e_surf
    phi = (rn - g) / 0.0864                                          # W m-2
    rho = calc_rho(pressure, tmean, ea / 10)
    mf = m if closure == "2015" else 0.0
    den = grad * (2 * dlt + 2 * gam) + gam * (1 + mf) * deficit
    ef = np.clip(2 * alpha * dlt * grad / den, 0, 1)
    ga = np.clip(2 * phi * alpha * dlt * gam / (rho * CP * den), 1e-4, 0.2)
    gs = np.clip(ga * grad / deficit, 1e-4, 0.2)
    vpd = es_a - ea
    le = (dlt * phi + rho * CP * ga * vpd) / (dlt + gam * (1 + ga / gs))
    le = np.where(np.isfinite(le), np.where((le > phi) & (phi > 0), phi, le), np.nan)   # by day at most the available energy
    return _out(getattr(tmean, "index", None), calc_lambda(tmean), le, "STIC", full,
                M=m, gA=ga, gS=gs, EF=ef)


def _psi(zeta):
    """Businger-Dyer stability functions (momentum, heat) for ζ = z/L."""
    zeta = np.clip(zeta, -2, 1)       # usual validity range; beyond it the log profile breaks down
    x = (1 - 16 * np.minimum(zeta, 0)) ** 0.25
    psi_m = np.where(zeta < 0, 2 * np.log((1 + x) / 2) + np.log((1 + x**2) / 2) - 2 * np.arctan(x) + np.pi / 2,
                     -5 * np.minimum(zeta, 1))
    psi_h = np.where(zeta < 0, 2 * np.log((1 + x**2) / 2), -5 * np.minimum(zeta, 1))
    return psi_m, psi_h


def tseb_pt(tsurf, tmean, rh, wind_z, rn, lai, canopy_height, wind_height, temp_height=None, fg=1.0, alpha=1.26,
            leaf_width=0.05, clumping=1.0, pressure=None, elevation=0.0, n_iter=10, full=False):
    """TSEB-PT actual ET [mm d-1 rate], series resistances (:cite:t:`kustas_evaluation_1999`).

    The radiometric temperature is split into canopy and soil temperature,
    T_rad⁴ = f_c T_c⁴ + (1 − f_c) T_s⁴, with f_c = 1 − exp(−0.5 Ω LAI).
    The canopy starts at Priestley-Taylor transpiration
    λE_c = α f_g Δ/(Δ+γ) R_n,c; H_c = R_n,c − λE_c gives T_c, then T_s, the
    soil fluxes H_s and λE_s = R_n,s − G − H_s. Where λE_s < 0, α is lowered
    in steps of 0.1 (canopy stress) until λE_s ≥ 0 (Norman et al. 1995).

    - R_n,s = R_n exp(0.9 ln(1 − f_c)), G = 0.35 R_n,s (Norman et al. 1995).
    - d = 0.65 h, z_0m = 0.125 h; aerodynamic resistance with Monin-Obukhov
      stability (Businger-Dyer), wind attenuation a = 0.28 LAI^(2/3) h^(1/3) s^(-1/3),
      canopy boundary-layer resistance R_x = 90/LAI √(s/u_{d+z0m}), soil
      resistance R_s = 1/(0.0025 (T_s − T_c)^(1/3) + 0.012 u_s).

    Parameters
    ----------
    tsurf, tmean [°C]; rh [%]; wind_z [m s-1] at ``wind_height`` (not 2 m); rn [MJ m-2 d-1 rate];
    lai [-]; canopy_height h [m]; wind_height, temp_height: measurement heights [m]
    (temp_height defaults to wind_height); leaf_width s [m]; clumping Ω.
    full: DataFrame with ET, T (canopy), Es (soil), Tc, Ts, alpha_final.
    """
    z_u = wind_height
    z_t = wind_height if temp_height is None else temp_height
    pressure = calc_press(elevation, pressure)
    idx = getattr(tmean, "index", None)
    ta = np.asarray(tmean, float) + 273.15
    trad = np.asarray(tsurf, float) + 273.15
    u = np.maximum(np.asarray(wind_z, float), 0.5)
    rn_w = np.asarray(rn, float) / 0.0864
    lai = np.broadcast_to(np.asarray(lai, float), ta.shape)
    h = canopy_height
    es = calc_e0(np.asarray(tmean, float))
    ea = es * np.clip(np.asarray(rh, float), 0, 100) / 100
    rho = np.asarray(calc_rho(pressure, np.asarray(tmean, float), ea), float)
    dlt = np.asarray(calc_vpc(np.asarray(tmean, float)), float)
    gam = np.asarray(calc_psy(pressure, np.asarray(tmean, float)), float) * np.ones_like(ta)
    fc = 1 - np.exp(-0.5 * clumping * lai)
    rns = rn_w * np.exp(0.9 * np.log(np.clip(1 - fc, 1e-3, 1)))
    rnc = rn_w - rns
    g = 0.35 * rns
    d, z0m = 0.65 * h, 0.125 * h
    a = 0.28 * lai ** (2 / 3) * h ** (1 / 3) * leaf_width ** (-1 / 3)
    L = np.full_like(ta, np.inf)
    alpha_ = np.full_like(ta, alpha)
    tc = ta.copy()
    for _ in range(n_iter):                                     # stability loop
        zeta_u = np.where(np.isfinite(L), (z_u - d) / L, 0.0)
        zeta_t = np.where(np.isfinite(L), (z_t - d) / L, 0.0)
        psi_m, _ = _psi(zeta_u)
        _, psi_h = _psi(zeta_t)
        ln_m = np.log((z_u - d) / z0m) - psi_m
        ustar = K * u / ln_m
        ra = ln_m * (np.log((z_t - d) / z0m) - psi_h) / (K**2 * u)
        uc = u * np.log((h - d) / z0m) / ln_m
        u_dz = uc * np.exp(-a * (1 - (d + z0m) / h))
        u_s = uc * np.exp(-a * (1 - 0.05 / h))
        rx = 90.0 / lai * np.sqrt(leaf_width / u_dz)
        alpha_ = np.full_like(ta, alpha)                        # every stability step starts from potential transpiration
        for _ in range(14):                                     # alpha reduction loop
            lec = np.maximum(alpha_ * fg * dlt / (dlt + gam) * rnc, 0)
            hc = rnc - lec
            for _ in range(15):                                 # T_c / T_s fixed point
                ts = np.maximum((trad**4 - fc * tc**4) / (1 - fc), 200.0**4) ** 0.25
                rs = 1 / (0.0025 * np.maximum(ts - tc, 0) ** (1 / 3) + 0.012 * u_s)
                tac = (ta / ra + ts / rs + tc / rx) / (1 / ra + 1 / rs + 1 / rx)
                tc = tac + hc * rx / (rho * CP)
            hs = rho * CP * (ts - tac) / rs
            les = rns - g - hs
            bad = (les < 0) & (alpha_ > 0)
            if not bad.any():
                break
            alpha_ = np.where(bad, np.maximum(alpha_ - 0.1, 0), alpha_)
        les = np.where(les < 0, 0.0, les)
        hsum = rho * CP * (tac - ta) / ra
        L = np.where(np.abs(hsum) > 1e-3, -rho * CP * ustar**3 * ta / (K * GRAV * hsum), np.inf)
    le = np.maximum(lec + les, 0)
    lam = np.asarray(calc_lambda(np.asarray(tmean, float)), float)
    return _out(idx, lam, le, "TSEB-PT", full, T=lec * 0.0864 / lam, Es=les * 0.0864 / lam,
                Tc=tc - 273.15, Ts=ts - 273.15, alpha_final=alpha_)
