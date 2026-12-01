"""Guards against silent misuse, found in the documentation review (2026-12-01)."""

import numpy as np
import pandas as pd
import pytest

import etkit as et

from .test_etkit_phase2 import forcing


def test_latitude_in_degrees_is_rejected():
    X = forcing()
    X.attrs = dict(X.attrs, lat=50.8)
    with pytest.raises(ValueError, match="radians"):
        et.forcing.call(et.pm_fao56, X)


def test_predict_returns_series_and_warns_on_wrong_timestep():
    X = forcing()
    out = et.PET("pm_fao56").predict(X)
    assert isinstance(out, pd.Series) and out.index.equals(X.index)
    with pytest.warns(UserWarning, match="monthly"):
        et.AET("szilagyi").predict(X)                       # CR method on daily data


def test_registry_navigation_fixes(capsys):
    assert et.registry.get("compute_scpdsi").name == "scpdsi"   # function names resolve
    assert "tseb_pt" in et.catalogue(kind="AET", timestep="half-hourly").index
    assert "14:00" in et.catalogue().loc["haude", "inputs"]
    et.info("haude")
    out = capsys.readouterr().out
    assert "CAVEAT" in out and ":cite:" not in out
    assert "cl_scale" in et.registry.get("pm_jpl").defaults


def test_monthly_means_passed_to_palmer_warn():
    idx = pd.date_range("2000-01-01", periods=36, freq="MS")
    p, e = pd.Series(2.0, idx), pd.Series(2.5, idx)          # mm/d means, not totals
    with pytest.warns(UserWarning, match="TOTALS"):
        et.indices.palmer_water_balance(p, e)


def test_elasticity_reports_temperature_once_and_humidity_via_ea():
    X = forcing()
    X["ea"] = et.calc_ea(tmean=X.tmean, rh=X.rh)
    el = et.inspection.elasticity(et.PET("pm_fao56"), X, ["tmean", "tmax", "tmin", "rh", "ea"])
    assert "tmax" not in el.index and el["ea"] < 0 and el["rh"] < 0   # humidity matters through either
