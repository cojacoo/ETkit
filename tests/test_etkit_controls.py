"""The curated control codes must agree with what the methods do when an input changes."""
import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit import registry

CHANGE = {"water": ["precip", "swc"], "energy": ["rn", "rs", "n", "ppfd"],
          "demand": ["rh", "rhmax", "rhmin", "ea"], "transport": ["wind", "wind_z"]}
CODES = registry.controls(code=True)
RUNNABLE = [n for n in CODES.index if registry.METHODS[n].kind in ("PET", "AET")
            and registry.METHODS[n].timestep != "long-term"]


def forcing():
    i = pd.date_range("2019-01-01", periods=1095)
    doy = i.dayofyear.to_numpy()
    s = np.sin(2 * np.pi * (doy - 105) / 365)
    df = pd.DataFrame({"tmean": 12 + 10 * s, "tmax": 18 + 10 * s, "tmin": 6 + 10 * s, "rh": 45.0, "rhmax": 70.0,
                       "rhmin": 30.0, "rs": 14 + 10 * s, "rn": 8 + 7 * s, "g": 0.2, "n": 7 + 4 * s, "wind": 2.5,
                       "wind_z": 3.0, "pressure": 97.0, "precip": np.where(doy % 9 == 0, 14.0, 0.0), "fapar": 0.6,
                       "ppfd": 28 + 20 * s, "co2": 410.0, "swc": 13 + 8 * s, "lai": 3.0, "tsurf": 14 + 12 * s}, index=i)
    df["ea"] = et.calc_e0(df.tmean) * df.rh / 100
    df.attrs = et.forcing.site_attrs(51.0, 13.5, 300.0, canopy_height=20.0, wind_height=30.0, biome="ENF")
    return df


def run(name, df):
    m = registry.METHODS[name]
    if "pet" in m.drivers["required"]:
        df = df.assign(pet=2.0)
    return np.asarray((et.PET if m.kind == "PET" else et.AET)(name).predict(df), float)


def test_every_method_has_a_code():
    assert set(CODES.index) == {n for n, m in registry.METHODS.items() if m.kind != "index"}
    assert set(registry._CODE) <= set(registry.METHODS)


@pytest.mark.parametrize("name", RUNNABLE)
def test_code_matches_behaviour(name):
    df = forcing()
    if "monthly" == registry.METHODS[name].timestep:
        attrs, df = df.attrs, df.resample("MS").mean()
        df.attrs = attrs
    base = run(name, df)
    assert np.isfinite(base).any()
    for control, cols in CHANGE.items():
        changed = df.copy()
        changed.attrs = df.attrs
        changed[cols] *= 0.9
        responds = np.nanmax(np.abs(run(name, changed) - base)) > 1e-6
        assert responds == (CODES.loc[name, control] == "D"), f"{name}: {control}"
