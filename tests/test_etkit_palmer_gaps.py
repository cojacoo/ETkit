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


def test_wells_calibration_against_r_package():
    # reference: R package scPDSI 0.1.3 (Wells' own algorithm), every 24th month of P, E with AWC 100 mm
    from etkit.indices import drought as d
    ref = [-1.761, -0.490, 2.896, 4.956, -2.101, 0.177, 2.035, -0.295, -0.346, -0.124,
           1.887, 1.280, -0.104, -0.259, -0.597, -2.350, -2.250, -4.239, -2.273, -3.316]
    inch = d.MM_TO_INCHES
    p, e = P.to_numpy() * inch, E.to_numpy() * inch
    z = d._z_index(p, e, *d._water_balance(100 * inch, e, p), 1981, 1981, 2020)
    wet, dry = d._duration_factors(z, True), d._duration_factors(z, False)
    assert wet[0] / wet[1] == pytest.approx(0.165138753 / 3.44791817, rel=0.05)
    assert dry[0] / dry[1] == pytest.approx(0.146361179 / 5.07181594, rel=0.05)
    # the package picks its 2 % and 98 % values differently, hence its scaling is used here
    x, _, _ = d._spells(np.where(z >= 0, z * 0.797736486, z * 0.916959965), wet, dry)
    assert np.abs(x[23::24] - ref).max() < 0.15


def test_index_range_is_calibrated():
    s = et.indices.compute_scpdsi(P, E).scpdsi
    assert s.quantile(0.02) == pytest.approx(-4, abs=0.5) and s.quantile(0.98) == pytest.approx(4, abs=0.5)
