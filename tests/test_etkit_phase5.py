"""Tests for ETkit phase 5: Morton CRAE/CRWE, Turc-Wendling, Penman open water, McNaughton-Black."""

import numpy as np
import pandas as pd
import pytest

import etkit as et

from .test_etkit_phase2 import forcing

# McMahon et al. (2013), Supplement S21: Alice Springs, July 1980
ALICE = dict(rh=55.5, n=8.34, lat=np.radians(-23.7951), elevation=546.0)
T = pd.Series([11.8], index=pd.to_datetime(["1980-07-01"]))


def test_morton_crae_worked_example():
    r = et.aet.morton_crae(T, precip_annual=285.8, full=True, **ALICE).iloc[0]
    assert r.G == pytest.approx(181.2221, rel=2e-3)     # S21.55
    assert r.RT == pytest.approx(39.1275, rel=2e-3)     # S21.67
    assert r.TP == pytest.approx(9.1963, abs=0.01)      # iteration table
    assert r.ETP == pytest.approx(3.0543, rel=1e-3)     # S21.88
    assert r.ETW == pytest.approx(1.7083, rel=1e-3)     # S21.89
    assert r.ET == pytest.approx(0.3624, abs=2e-3)      # S21.90


def test_morton_crwe_radiation_matches_worked_example():
    """The CRWE table in S21 is not reproducible past C-29 (its f_T needs an
    unclipped stability factor, against C-29a and the Fortran listing), so only
    the radiation steps are checked; see docs/science.md."""
    r = et.aet.morton_crwe(T, full=True, **ALICE).iloc[0]
    assert r.G == pytest.approx(176.47, rel=2e-3)
    assert r.RT == pytest.approx(74.446, rel=2e-3)
    assert r.EW <= r.EP and r.EW >= r.EP / 2


def test_morton_cold_month_and_wang_calibration():
    t = pd.Series([-3.0, 18.0], index=pd.to_datetime(["2001-01-01", "2001-07-01"]))
    kw = dict(rh=80.0, n=np.array([2.0, 7.0]), lat=np.radians(51.0), elevation=300.0,
              precip_annual=700.0, full=True)
    m = et.aet.morton_crae(t, **kw)
    w = et.aet.morton_crae(t, calibration="wang2001", **kw)
    assert np.isfinite(m.to_numpy()).all()
    assert not np.allclose(w.ETW, m.ETW)  # Wang et al. (2001) constants are used
    assert (m.ET <= m.ETW + 1e-12).all() and (m.ETW <= m.ETP + 1e-12).all()


def test_turc_wendling_hand_value():
    t, rs = pd.Series([18.0]), pd.Series([20.0])  # 2000 J cm-2 d-1
    assert et.turc_wendling(t, rs, elevation=100, variant="dvwk").iloc[0] == pytest.approx(
        2093 * 40 / (162 * 141))
    assert et.turc_wendling(t, rs, elevation=900).iloc[0] == pytest.approx(
        2093 * 40 / (165 * 141 * (1 + 0.00019 * 600)))


def test_penman_open_water_and_mcnaughton_black():
    X = forcing()
    ow = et.forcing.call(et.penman_open_water, X)
    ref = et.penman(X.tmean, X.wind, rh=X.rh, rs=X.rs, lat=X.attrs["lat"], elevation=400.0,
                    tmax=X.tmax, tmin=X.tmin, albedo=0.08, aw=1.313, bw=1.381)
    assert np.allclose(ow, ref)
    ea = et.calc_ea(tmean=X.tmean, rh=X.rh)
    a = et.mcnaughton_black(X.tmean, ea, rs_canopy=100.0, elevation=400.0)
    b = et.mcnaughton_black(X.tmean, ea, rs_canopy=200.0, elevation=400.0)
    assert np.allclose(a, 2 * b)  # ET ∝ D / r_s
    assert (et.mcnaughton_black(X.tmean, et.calc_e0(X.tmean), elevation=400.0) == 0).all()


def test_icos_etc_l2_reader(tmp_path):
    t = pd.date_range("2022-06-01", periods=48 * 30, freq="30min")
    ts = t.strftime("%Y%m%d%H%M")
    le = np.full(len(t), 100.0)
    le[::3] = -9999  # one third missing: filled from the mean diurnal course
    pd.DataFrame({"TIMESTAMP_START": ts, "LE": le, "H": 50.0, "WS": 3.0}).to_csv(tmp_path / "f.csv", index=False)
    met = {"TIMESTAMP_START": ts, "TA_1_1_1": 15.0, "RH_1_1_1": 70.0, "SW_IN_1_1_1": 200.0,
           "NETRAD_1_1_1": 200.0, "PA_1_1_1": 97.0, "P_1_1_1": 0.1, "SWC_1_1_1": 20.0,
           **{f"G_{i}_1_1": 20.0 for i in range(1, 5)}}
    pd.DataFrame(met).to_csv(tmp_path / "m.csv", index=False)
    d = et.forcing.icos.etc_l2(tmp_path / "f.csv", tmp_path / "m.csv", 51.0, 13.6, 388.0)
    assert d.et_obs.iloc[5] == pytest.approx(100 * 0.0864 / 2.45)
    assert d.et_obs_ebc.iloc[5] == pytest.approx(d.et_obs.iloc[5] * 180 / 150)  # (Rn-G)/(H+LE)
    assert d.rs.iloc[5] == pytest.approx(200 * 0.0864) and d.precip.iloc[5] == pytest.approx(4.8)
    assert d.et_cov.iloc[5] == pytest.approx(2 / 3)
    assert d.swc_level1.iloc[5] == pytest.approx(20.0) and d.swc_level2.isna().all()   # only SWC_1_1_1 in the file


def test_marrmot_names_and_burns_metadata():
    cat = et.aet.bucket.catalogue()
    assert len(cat) == 23 and cat.alias.is_unique
    assert cat.loc["evap_19", "alias"] == "lascam" and cat.loc["evap_19", "rank_burns2026"] == 1
    assert cat.rank_burns2026.notna().sum() == 15            # the 15 equations tested by Burns et al.
    assert et.registry.get("gr4j").name == "evap_11"
    X = pd.DataFrame({"precip": 2.0, "pet": 3.0}, index=pd.date_range("2001-01-01", periods=60))
    assert np.allclose(et.AET("lascam").predict(X), et.AET("evap_19").predict(X))


def test_morton_ignores_station_rs_unless_asked():
    t = pd.Series([11.8], index=pd.to_datetime(["1980-07-01"]))
    X = pd.DataFrame({"tmean": t, "rh": 55.5, "n": 8.34, "rs": 25.0, "precip": 285.8 / 365.25})
    X.attrs = {"lat": np.radians(-23.7951), "elevation": 546.0}
    auto = et.forcing.call(et.aet.morton_crae, X).iloc[0]
    assert auto == pytest.approx(0.3624, abs=2e-3)               # rs column not used
    forced = et.aet.morton_crae(t, 55.5, 8.34, X.attrs["lat"], 546, precip_annual=285.8, rs_measured=25.0)
    assert forced.iloc[0] != pytest.approx(auto)


def test_palmer_water_balance_closes():
    idx = pd.date_range("2001-01-01", "2006-12-31", freq="D")
    rng = np.random.default_rng(5)
    p = pd.Series(rng.gamma(0.5, 4, len(idx)), index=idx)
    e = pd.Series(1.5 + 1.5 * np.sin(2 * np.pi * (idx.dayofyear - 110) / 365), index=idx)
    w = et.indices.palmer_water_balance(p, e, awc_mm=150)
    end_storage = w.storage.iloc[-1] + w.recharge.iloc[-1] - w.loss.iloc[-1]
    assert w.precip.sum() - w.aet.sum() - w.runoff.sum() - (end_storage - 150) == pytest.approx(0, abs=1e-6)
    assert (w.aet <= w.pet + 1e-9).all() and w.storage.between(0, 150).all()


def test_haude_daily_hand_value():
    idx = pd.date_range("2020-07-01", periods=1)
    tmax, ea = pd.Series(25.0, idx), pd.Series(1.4, idx)
    es = 0.6108 * np.exp(17.27 * 25 / (25 + 237.3))
    assert et.haude_daily(tmax, ea).iloc[0] == pytest.approx(0.224 * (es - 1.4) * 10)
