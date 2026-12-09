import numpy as np
import pandas as pd
import pytest

import etkit as et

rng = np.random.default_rng(3)
I = pd.date_range("1981-01-01", "2020-12-01", freq="MS")
P = pd.Series(rng.gamma(4, 15, len(I)), I)
E = pd.Series(60 - 50 * np.cos(2 * np.pi * (I.month - 0.5) / 12), I)
GAP = slice("2005-04", "2005-06")


def test_missing_rain_is_not_a_drought():
    q = P.copy()
    q[GAP] = np.nan
    full = et.indices.compute_scpdsi(P, E).scpdsi
    with pytest.warns(UserWarning, match="without precipitation"):
        s = et.indices.compute_scpdsi(q, E).scpdsi
    assert s[GAP].isna().all() and s.drop(s[GAP].index).notna().all()
    assert s["2005-07":"2006-03"].min() > -2.5                 # was -4 with the gap read as zero rain
    assert (s - full)["2010":].abs().max() < 0.3               # forgotten after some years
    with pytest.warns(UserWarning):
        w = et.indices.palmer_water_balance(q, E)
    assert w[GAP].isna().all().all() and w.storage["2005-07"].notna().all()


def test_record_ending_in_midyear():
    s = et.indices.compute_scpdsi(P[:"2019-05"], E[:"2019-05"])
    assert s.index[-1] == pd.Timestamp("2019-05-01") and s.scpdsi.notna().all()
