"""Soil-water gate: recovers a known threshold, rejects a purely seasonal one."""
import numpy as np
import pandas as pd
import pytest

from etkit.inspection import water_gate

IDX = pd.date_range("2005-01-01", "2016-12-31")
IDX = IDX[IDX.month.isin(range(5, 10))]
RNG = np.random.default_rng(0)
SEASON = np.sin(2 * np.pi * (IDX.dayofyear - 60) / 365)
YEAR = pd.Series(RNG.normal(0, 4, 12), index=range(2005, 2017))
WATER = pd.Series(22 + 5 * SEASON + YEAR[IDX.year].to_numpy() + RNG.normal(0, 1.5, len(IDX)), index=IDX)
PET = pd.Series(4 + SEASON, index=IDX)


def noise():
    return RNG.normal(0, 0.05, len(IDX))


def test_threshold_is_recovered():
    f = 0.8 - 0.05 * np.maximum(20 - WATER, 0) + noise()
    g = water_gate(f * PET, PET, WATER)
    assert g.threshold == pytest.approx(20, abs=1) and g.lo <= 20.5 and g.hi >= 19.5
    assert g.slope == pytest.approx(0.05, rel=0.15) and g.skill > 0.3 and g.found == 1


def test_season_alone_is_no_gate():
    f = 0.6 + 0.2 * SEASON + noise()                     # ET/PET and soil water share only the season
    assert np.corrcoef(f, WATER)[0, 1] > 0.3             # ... and look related
    assert water_gate(f * PET, PET, WATER).skill < 0.15  # but soil water explains little beyond it
    assert water_gate((0.6 + noise()) * PET, PET, WATER).skill < 0.01
