"""Tests for ETkit phase 3: bucket AET, stress factors, Budyko curves, CR family."""

import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit.aet import bucket as b

from .test_etkit_phase2 import IDX, forcing

S, SMAX, EP = 60.0, 150.0, 4.0


@pytest.mark.parametrize("flux, expected", [
    ("evap_1", 4.0), ("evap_3", 3.2), ("evap_4", 4 / 3), ("evap_6", 2.56), ("evap_7", 1.6),
    ("evap_11", 2.56), ("evap_19", 1.6), ("evap_20", 4.0), ("evap_21", 2.4),
    ("evap_22", 2.0), ("evap_23", 2.88),
])
def test_flux_hand_values(flux, expected):
    """S = 60, Smax = 150, Ep = 4 with the default parameters (hand-computed)."""
    assert float(getattr(b, flux)(S, SMAX, EP)) == pytest.approx(expected)


def test_fluxes_limited_by_storage():
    for n in b.SINGLE_STORE:
        assert float(getattr(b, f"evap_{n}")(1.0, SMAX, EP)) <= 1.0 + 1e-12, n


def test_fao56_ks_equals_evap_3():
    dr = np.linspace(0, 100, 11)
    ks = et.aet.fao56_ks(dr, taw=100, p=0.4)
    assert np.allclose(ks * EP, b.evap_3(100 - dr, 100, EP, p1=0.6))
    assert ks[0] == 1 and ks[-1] == 0


def test_feddes_shape():
    h = np.array([0, -10, -17.5, -25, -100, -200, -4100, -8000, -10000])
    assert np.allclose(et.aet.feddes(h), [0, 0, 0.5, 1, 1, 1, 0.5, 0, 0])
    # low transpiration demand: h3 moves to h3l = -800
    assert et.aet.feddes(-800, tp=0.5) == 1 and et.aet.feddes(-800, tp=6) < 1


def test_bucket_water_balance_closes():
    rng = np.random.default_rng(1)
    p = pd.Series(rng.gamma(0.4, 6, len(IDX)), index=IDX)
    pet = pd.Series(2 + 2 * np.sin(2 * np.pi * IDX.dayofyear / 365), index=IDX)
    for name in b.MODELS:
        r = b.bucket(p, pet, getattr(b, name), smax=120, full=True)
        bal = p.sum() - r.aet.sum() - r.runoff.sum() - (r.storage.iloc[-1] - 120)
        assert abs(bal) < 1e-8, name
        assert (r.storage >= -1e-12).all() and (r.storage <= 120 + 1e-12).all(), name


def test_evap_1_wet_bucket_is_potential():
    pet = pd.Series(3.0, index=IDX[:30])
    aet = b.MODELS["evap_1"](pd.Series(10.0, index=pet.index), pet)
    assert np.allclose(aet, 3.0)


def test_fit_recovers_bucket_parameters():
    rng = np.random.default_rng(2)
    X = pd.DataFrame(dict(precip=rng.gamma(0.4, 6, len(IDX)),
                          pet=2 + 2 * np.sin(2 * np.pi * (IDX.dayofyear - 110) / 365)), index=IDX)
    y = et.AET("evap_19", smax=180.0, p1=1.0, p2=0.6).predict(X)
    m = et.AET("evap_19", p1=1.0).fit(X, y)
    assert m.params_["smax"] == pytest.approx(180, rel=1e-3)
    assert m.params_["p2"] == pytest.approx(0.6, rel=1e-3)


def test_pipeline_pet_to_bucket():
    X = forcing()
    X["precip"] = np.random.default_rng(3).gamma(0.4, 6, len(X))
    pipe = et.Pipeline(et.PET("makkink"), et.AET("evap_19", p1=1.0, p2=1.0))
    y = pipe.set_params(aet__smax=200.0).predict(X)
    pipe.set_params(aet=et.AET("evap_19", p1=1.0, p2=1.0))
    assert pipe.fit(X, y).aet.params_["smax"] == pytest.approx(200, rel=1e-3)
    assert pipe.get_params()["pet__method"] == "makkink"
    sk = pytest.importorskip("sklearn.base")
    assert sk.clone(pipe).get_params(deep=False).keys() == {"pet", "aet"}


def test_budyko_curves():
    # hand values at aridity index 1
    assert et.aet.budyko.budyko(1.0, 1.0) == pytest.approx(
        np.sqrt(np.tanh(1) * (1 - np.exp(-1))))
    assert et.aet.turc_pike(1.0, 1.0) == pytest.approx(2**-0.5)
    assert et.aet.fu(1.0, 1.0) == pytest.approx(2 - 2 ** (1 / 2.6))
    assert et.aet.zhang(1.0, 1.0) == pytest.approx(2 / 3)
    assert et.aet.turc_pike(800, 500, nu=1.8) == et.aet.choudhury_yang(800, 500, n=1.8)
    # energy limit (phi -> 0) and water limit (phi -> inf)
    for f in (et.aet.budyko.budyko, et.aet.fu, et.aet.choudhury_yang, et.aet.zhang):
        assert f(1000.0, 1.0) == pytest.approx(1.0, rel=0.02), f.__name__
        assert f(1.0, 1000.0) == pytest.approx(1.0, rel=0.02), f.__name__


def test_brutsaert_stricker_is_2pt_minus_penman():
    X = forcing()
    rn = pd.Series(8 + 6 * np.sin(2 * np.pi * (IDX.dayofyear - 110) / 365), index=IDX)
    kw = dict(rh=X.rh, elevation=400.0, rn=rn)
    aa = et.brutsaert_stricker(X.tmean, X.wind, clip_zero=False, **kw)
    ref = (2 * et.priestley_taylor(X.tmean, clip_zero=False, **kw)
           - et.penman(X.tmean, X.wind, clip_zero=False, **kw))
    assert np.allclose(aa, ref, rtol=1e-6)


def test_granger_gray_bounded_by_penman():
    X = forcing()
    gg = et.forcing.call(et.granger_gray, X).dropna()
    ep = et.forcing.call(et.penman, X).loc[gg.index]
    assert (gg >= 0).all() and (gg <= 1.01 * ep).all()
    assert 0.3 < gg.sum() / ep.sum() < 1
