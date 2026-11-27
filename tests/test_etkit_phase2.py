"""Tests for the ETkit method registry and the scikit-style estimators (phase 2)."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit import registry

IDX = pd.date_range("2001-01-01", "2003-12-31", freq="D")
DOY = IDX.dayofyear.to_numpy()


def forcing():
    rng = np.random.default_rng(0)
    s = np.sin(2 * np.pi * (DOY - 110) / 365)
    f = pd.DataFrame(dict(
        tmean=9 + 9 * s + rng.normal(0, 2, len(IDX)),
        rs=12 + 10 * s + rng.normal(0, 3, len(IDX)).clip(-5, 5),
        rh=75 - 10 * s + rng.normal(0, 5, len(IDX)),
        wind=2 + rng.gamma(2, 0.5, len(IDX)),
    ), index=IDX)
    f["tmax"], f["tmin"] = f.tmean + 5, f.tmean - 5
    f.attrs = dict(lat=np.deg2rad(50.9), elevation=400.0)
    return f


def test_every_public_method_is_registered():
    homes = (et, et.aet, et.aet.budyko, et.partition, et.indices)
    for name, m in registry.METHODS.items():
        found = [getattr(h, m.func.__name__, None) for h in homes] + [et.aet.bucket.MODELS.get(name)]
        assert any(f is m.func for f in found), name
        assert set(m.params) <= set(m.defaults)
        assert all(p in registry.METHODS for p in m.parents), name


def test_drivers_agree_with_pyet_methods_table():
    """Every driver ticked in pyet's methods.xlsx is an argument of the function."""
    xl = pd.read_excel(Path(__file__).parents[1] / "methods.xlsx").set_index("pyet func.")
    cols = {"T": {"tmean"}, "RH": {"rh", "rhmin", "rhmax", "ea"}, "R": {"rs", "rn", "n"},
            "u2": {"wind"}, "Lat.": {"lat"}, "El.": {"elevation", "pressure"}}
    for func, row in xl.iterrows():
        d = registry.get(func).drivers
        args = set(d["required"]) | set(d["optional"])
        for col, names in cols.items():
            if str(row[col]).startswith("x"):
                assert args & names, (func, col)


def test_query_and_genealogy():
    q = registry.query(kind="PET", needs={"tmean", "lat"})
    assert {"thornthwaite", "hamon", "oudin"} <= set(q.index)
    assert "pm_fao56" not in q.index and "makkink" not in q.index
    full = registry.query(needs={"tmean", "wind", "rs", "rh", "lat", "elevation"})
    assert {"pm_fao56", "priestley_taylor", "szilagyi"} <= set(full.index)
    g = registry.genealogy()
    assert ("pm", "pm_fao56") in set(map(tuple, g.to_numpy()))
    cr = registry.query(family="complementary")
    assert cr.kind.drop("morton_crwe").eq("AET").all() and cr.kind["morton_crwe"] == "PET"


def test_fit_recovers_priestley_taylor_alpha():
    X = forcing()
    y = et.PET("priestley_taylor", alpha=1.05).predict(X)
    m = et.PET("priestley_taylor").fit(X, y)
    assert m.params_["alpha"] == pytest.approx(1.05, rel=1e-4)
    assert m.score(X, y) == pytest.approx(1.0)
    # explicitly passed parameters stay fixed
    assert et.PET("priestley_taylor", alpha=1.26).fit(X, y).params_ == {}


def test_kind_is_checked():
    with pytest.raises(ValueError):
        et.PET("szilagyi")
    et.AET("szilagyi")


def test_sklearn_interop():
    pytest.importorskip("sklearn")
    from sklearn.base import clone
    from sklearn.inspection import permutation_importance
    from sklearn.model_selection import GridSearchCV, TimeSeriesSplit

    X = forcing()
    y = et.PET("makkink", k=0.6).predict(X)
    m = clone(et.PET("makkink", elevation=400.0))
    assert m.get_params() == {"method": "makkink", "elevation": 400.0}
    gs = GridSearchCV(et.PET("makkink"), {"k": [0.5, 0.6, 0.7]},
                      cv=TimeSeriesSplit(3)).fit(X, y)
    assert gs.best_params_ == {"k": 0.6}
    imp = permutation_importance(et.PET("makkink", k=0.6), X, y, n_repeats=3,
                                 random_state=0)
    imp = pd.Series(imp.importances_mean, index=X.columns)
    assert imp.idxmax() == "rs" and imp["wind"] == 0
