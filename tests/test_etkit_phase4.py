"""Tests for ETkit phase 4 (partitioning), new indices and inspection."""

import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit.partition.canopy import CP

from .test_etkit_phase2 import IDX, forcing


def _sw_inputs(lai):
    X = forcing()
    rn = pd.Series(8 + 6 * np.sin(2 * np.pi * (IDX.dayofyear - 110) / 365), index=IDX)
    ea = et.calc_ea(tmean=X.tmean, rh=X.rh)
    return X, rn, ea, lai


def test_shuttleworth_wallace_components_sum_to_total():
    X, rn, ea, lai = _sw_inputs(2.0)
    r = et.partition.shuttleworth_wallace(X.tmean, rn, ea, X.wind, lai, elevation=400.0)
    assert np.allclose(r.E + r["T"], r.ET, rtol=1e-9)
    assert (r["T"] > r.E).mean() > 0.9  # LAI 2 with dry soil: transpiration dominates


def test_shuttleworth_wallace_reduces_to_penman_monteith():
    """Closed canopy (no radiation at the soil) and a sealed soil: ET = PM with
    r_a = r_a^a + r_a^c and r_s = r_s^c (SW85, limit LAI -> inf)."""
    X, rn, ea, lai = _sw_inputs(8.0)
    r = et.partition.shuttleworth_wallace(X.tmean, rn, ea, X.wind, lai, elevation=400.0,
                                          rss=1e12, extinction=50.0)
    p = et.calc_press(400.0)
    gam, dlt, lam = et.calc_psy(p), et.calc_vpc(X.tmean), et.calc_lambda(X.tmean)
    rcp = et.calc_rho(p, X.tmean, ea) * CP * 86400
    ra = et.calc_res_aero(X.wind, croph=0.5) + 25 / (2 * lai)
    pm = (dlt * rn + rcp * (et.calc_e0(X.tmean) - ea) / ra) / (dlt + gam * (1 + 100 / (0.5 * lai) / ra))
    assert np.allclose(r.ET, pm / lam, rtol=1e-6)


def test_fao56_dual_kc():
    eto = pd.Series(5.0, index=IDX[:60])
    rain = pd.Series(0.0, index=eto.index)
    rain.iloc[0] = 30.0
    r = et.partition.fao56_dual_kc(eto, rain, kcb=1.0, wind=2.0, rhmin=45.0, h=3.0, fc=0.5)
    # day 1, wet surface: Ke = min(Kcmax - Kcb, few Kcmax), Kcmax = 1.2 (u2=2, RHmin=45)
    assert r.Ke.iloc[0] == pytest.approx(min(1.2 - 1.0, 0.5 * 1.2))
    assert r.E.iloc[0] == pytest.approx(0.2 * 5)
    # surface dries: E -> 0, De -> TEW = 1000 (0.30 - 0.075) 0.1 = 22.5 mm
    assert r.E.iloc[-1] < 1e-3 and r.De.iloc[-1] == pytest.approx(22.5, abs=0.01)
    # root zone: stress starts once Dr > p TAW = 0.5 * 75 mm
    assert r.Ks.iloc[-1] < 1 and (r.Ks[r.Dr.shift(fill_value=0) <= 37.5] == 1).all()


def test_ritchie_two_stages():
    ep = pd.Series(5.0, index=IDX[:20])
    e = et.partition.ritchie(ep, 0 * ep, u=9.0, alpha=3.5)
    assert e.iloc[0] == 5 and e.iloc[1] == pytest.approx(4)  # stage 1 ends after U = 9 mm
    assert e.iloc[2] == pytest.approx(3.5)                   # stage 2, t = 1
    assert e.iloc[3] == pytest.approx(3.5 * (np.sqrt(2) - 1))
    assert e.iloc[2:].sum() == pytest.approx(3.5 * np.sqrt(18))
    b = et.partition.black(ep, 0 * ep, beta=3.5)
    assert b.sum() == pytest.approx(3.5 * np.sqrt(20))       # ΣE = β √t


def test_boesten_stroosnijder_cumulative_law():
    ep = pd.Series(2.0, index=IDX[:40])
    e = et.partition.boesten_stroosnijder(ep, 0 * ep, beta=3.5)
    assert e.cumsum().iloc[5] == pytest.approx(12.0)                 # ΣEp = 12 <= β² = 12.25
    assert e.sum() == pytest.approx(3.5 * np.sqrt(80))               # β √ΣEp
    wet = et.partition.boesten_stroosnijder(ep, ep.where(ep.index.day == 15, 0) * 50, beta=3.5)
    assert wet.iloc[14] == pytest.approx(2.0)                        # big rain resets


def test_gash_and_rutter():
    p = np.array([0.5, 2.0, 20.0])
    s, c, er = 1.0, 0.8, 0.2
    psat = -(s / c) / er * np.log(1 - er)
    ei = et.partition.gash(p, s, c, er)
    assert ei[0] == pytest.approx(c * 0.5)
    assert ei[2] == pytest.approx(c * (psat + er * (20 - psat)))
    # Rutter: hourly storm then drying; mass balance closes
    rain = np.r_[np.full(5, 2.0), np.zeros(20)]
    r = et.partition.rutter(rain, np.full(25, 0.2), s=1.0, p=0.25)
    assert (0.75 * rain.sum()) == pytest.approx(r.Ei.sum() + r.drainage.sum() + r.storage.iloc[-1])
    assert r.storage.max() <= 1.6


def test_kuzmin():
    e = et.partition.kuzmin(np.array([-5.0]), np.array([3.0]), np.array([0.3]))
    es = 6.112 * np.exp(22.46 * -5 / (272.62 - 5))
    assert e[0] == pytest.approx((0.18 + 0.294) * (es - 3.0))


def test_simple_drought_indices():
    idx = pd.date_range("1991-01-01", "2020-12-31", freq="D")
    rng = np.random.default_rng(4)
    p = pd.Series(rng.gamma(0.5, 4, len(idx)), index=idx)
    pet = pd.Series(2 + 1.5 * np.sin(2 * np.pi * (idx.dayofyear - 110) / 365), index=idx)
    r = et.indices.rdi(p, pet, scale=3).dropna()
    assert abs(r.mean()) < 0.05 and r.std() == pytest.approx(1, rel=0.05)
    pet2 = pet * rng.uniform(0.8, 1.2, len(idx))
    e, a = et.indices.eddi(pet2, scale=1), pet2.resample("MS").sum()
    assert (e.groupby(e.index.month).rank() == a.groupby(a.index.month).rank()).all()
    assert abs(e.mean()) < 0.05 and e.max() == pytest.approx(-e.min(), rel=0.01)  # Tukey position is near-symmetric
    s = et.indices.esi(0.6 * pet2 * rng.uniform(0.9, 1.1, len(idx)), pet2).dropna()
    assert abs(s.mean()) < 1e-9 and s.std() == pytest.approx(1, rel=0.05)
    assert et.indices.aridity_index(p, pet) == pytest.approx(p.sum() / pet.sum())


def test_inspection():
    X = forcing()
    y = et.PET("makkink").predict(X)
    m = et.inspection.metrics(y * 1.1, y)
    assert m.pbias == pytest.approx(10) and m.r == pytest.approx(1)
    assert et.inspection.kge(y, y) == pytest.approx(1)
    el = et.inspection.elasticity(et.PET("makkink"), X)
    assert el["rs"] == pytest.approx(1, rel=1e-3)   # Makkink is linear in rs
    assert el["wind"] == 0 and el["tmean"] > 0
    ev = et.inspection.evaluate({"mk": et.PET("makkink"), "pt": et.PET("priestley_taylor")}, X, y,
                                train=slice("2001", "2002"))
    assert ev.loc["mk", "KGE"] == pytest.approx(1, abs=1e-4) and ev.loc["mk", "n"] == 365
    imp = et.inspection.permutation_importance(et.PET("makkink"), X, y, n_repeats=2)
    assert imp.index[0] == "rs" and imp.loc["wind", "importance_mean"] == 0
