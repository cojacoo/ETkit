"""Thornthwaite, Szilagyi-Jozsa, and the standardised indices."""

import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit.aet.complementary import _tws_bisect

IDX = pd.date_range("2001-01-01", "2003-12-31", freq="D")


def test_thornthwaite_constant_temperature_at_equator():
    """T = 10 °C all year at the equator: hand-computed Thornthwaite (1948)."""
    tmean = pd.Series(10.0, index=IDX)
    pet = et.thornthwaite(tmean, 0.0)
    i = 12 * 2**1.514
    a = 6.75e-7 * i**3 - 7.71e-5 * i**2 + 1.792e-2 * i + 0.49239
    dl = et.daylight_hours(pd.date_range("2001-01-01", "2001-01-31"), 0.0).mean()
    expected = 16 * (100 / i) ** a * dl / 12 / 30  # mm d-1, N cancels
    assert pet.iloc[10] == pytest.approx(expected, rel=1e-6)
    assert pet.resample("YS").sum().iloc[0] == pytest.approx(expected * 365, rel=1e-3)


def test_thornthwaite_cold_and_hot_branches():
    t = np.where(IDX.month <= 6, -5.0, 30.0)
    pet = et.thornthwaite(pd.Series(t, index=IDX), 0.0)
    assert (pet[IDX.month <= 6] == 0).all()
    # Willmott et al. (1985) branch for T >= 26.5 °C, unadjusted mm/month
    raw = -415.85 + 32.24 * 30 - 0.43 * 30**2
    jul = pet[(IDX.year == 2001) & (IDX.month == 7)]
    dl = et.daylight_hours(jul.index, 0.0).mean()
    assert jul.iloc[0] == pytest.approx(raw * dl / 12 * 31 / 30 / 31, rel=1e-6)


def test_tws_solves_wet_surface_bowen_ratio():
    ta = np.array([10.0, 20.0, 25.0])
    ea = np.array([0.8, 1.2, 1.0])
    bg = np.array([-5.0, -10.0, -2.0])  # beta/gamma < 0 (advective)
    tws = _tws_bisect(ta, bg, ea)
    resid = tws - ta - bg * (et.calc_e0(tws) - ea)
    assert np.abs(resid).max() < 1e-6
    assert (tws < ta).all()


def test_szilagyi_jozsa_saturated_air_limit():
    """At rh = 100 %, E_Pen is equilibrium evaporation and T_ws = Ta,
    so ET = (2 alpha - 1) E_eq."""
    n = len(IDX)
    tmean = pd.Series(15.0, index=IDX)
    rn = pd.Series(10.0, index=IDX)
    rh = pd.Series(100.0, index=IDX)
    wind = pd.Series(2.0, index=IDX)
    sj = et.szilagyi_jozsa(tmean, wind, rn=rn, rh=rh, elevation=0)
    dlt = et.calc_vpc(15.0)
    gamma = et.calc_psy(et.calc_press(0))
    eeq = dlt / (dlt + gamma) * 10.0 / et.calc_lambda(15.0)
    assert sj.iloc[0] == pytest.approx((2 * 1.31 - 1) * eeq, rel=1e-6)
    assert sj.notna().sum() == n


def test_spi_is_standard_normal_for_gamma_precip():
    pytest.importorskip("scipy")
    from etkit.indices import compute_spi

    rng = np.random.default_rng(0)
    idx = pd.date_range("1961-01-01", "2020-12-01", freq="MS")
    p = pd.Series(rng.gamma(2.0, 30.0, len(idx)), index=idx)
    s = compute_spi(p, scale=1)
    assert abs(s.mean()) < 0.1
    assert abs(s.std() - 1) < 0.1


@pytest.mark.parametrize("dist", ["pearson", "gamma"])
def test_spei_is_standard_normal(dist):
    """Regression: course code mapped all negative P-PET to -3.09 for Pearson III."""
    pytest.importorskip("scipy")
    from etkit.indices import compute_spei

    rng = np.random.default_rng(2)
    idx = pd.date_range("1981-01-01", "2020-12-31")
    p = pd.Series(rng.gamma(0.6, 4.0, len(idx)), index=idx)
    e = pd.Series(2 + 1.5 * np.sin(2 * np.pi * (idx.dayofyear - 110) / 365), index=idx)
    s = compute_spei(p, e, scale=3, distribution=dist)
    assert abs(s.mean()) < 0.1
    assert abs(s.std() - 1) < 0.1


def test_wind_2m_fao56_factor():
    assert et.forcing.wind_2m(1.0, 10.0) == pytest.approx(0.748, abs=1e-3)
    assert et.forcing.wind_2m(1.0, 2.0) == pytest.approx(1.0, abs=2e-3)


def test_from_meteostat_units_and_call():
    idx = pd.date_range("2020-01-01", periods=3)
    ms = pd.DataFrame({"tmin": [1.0, 2, 3], "tmax": [9.0, 10, 11], "wspd": [36.0, 36, 36],
                       "rhum": [80.0, 80, 80], "pres": [1013.0, 1013, 1013],
                       "tsun": [120.0, 0, 60], "prcp": [0.0, 5, 1]}, index=idx).convert_dtypes()   # as Meteostat 2 delivers it
    f = et.forcing.from_meteostat(ms, lat_deg=50.0, elevation=300.0)
    assert f["wind"].iloc[0] == pytest.approx(10 * 0.748, abs=1e-2)  # 36 km/h at 10 m
    assert f["n"].iloc[0] == 2.0 and f["pressure"].iloc[0] == pytest.approx(101.3)
    assert f.attrs["lat"] == pytest.approx(np.deg2rad(50.0))
    pm = et.forcing.call(et.pm_fao56, f)
    ref = et.pm_fao56(f.tmean, f.wind, tmax=f.tmax, tmin=f.tmin, rh=f.rh, n=f.n,
                      pressure=f.pressure, lat=f.attrs["lat"], elevation=300.0)
    pd.testing.assert_series_equal(pm, ref)


def test_penman_default_is_penman_1948_si():
    """ETkit change vs pyet 1.5.0: default wind function 2.626 + 1.381 u."""
    t, u, rn, rh = (pd.Series(v, index=IDX) for v in (15.0, 2.0, 10.0, 60.0))
    a = et.penman(t, u, rn=rn, rh=rh, elevation=0)
    b = et.penman(t, u, rn=rn, rh=rh, elevation=0, aw=2.626, bw=1.381)
    pd.testing.assert_series_equal(a, b)


def _cr_case(rh):
    s = lambda v: pd.Series(v, index=IDX[:1])
    return et.szilagyi(s(15.0), s(2.0), rn=s(10.0), rh=s(rh), elevation=0)


def test_szilagyi_wet_limit_equals_penman():
    """Saturated air: Ew >= Ep, X clipped to 1, so E = Ep (wet environment)."""
    s = lambda v: pd.Series(v, index=IDX[:1])
    ep = et.penman(s(15.0), s(2.0), rn=s(10.0), rh=s(100.0), elevation=0, aw=2.6, bw=1.404)
    assert _cr_case(100.0).iloc[0] == pytest.approx(ep.iloc[0], rel=1e-6)


def test_szilagyi_decreases_with_drying_and_nonlinear_below_linear():
    e = [_cr_case(rh).iloc[0] for rh in (90, 70, 50, 30, 10)]
    assert all(a > b for a, b in zip(e, e[1:]))
    s = lambda v: pd.Series(v, index=IDX[:1])
    lin = et.szilagyi(s(15.0), s(2.0), rn=s(10.0), rh=s(50.0), elevation=0, nonlinear=False)
    assert _cr_case(50.0).iloc[0] <= lin.iloc[0]
