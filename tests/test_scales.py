"""Time-scale components, scale-resolved importance and interactions."""

import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit import inspection as ins

IDX = pd.date_range("2018-01-01", "2023-12-31")
RNG = np.random.default_rng(4)


def drivers():
    doy = IDX.dayofyear.values
    return pd.DataFrame(dict(a=np.sin(2 * np.pi * doy / 365) + RNG.normal(0, 0.5, len(IDX)),
                             b=RNG.normal(0, 1, len(IDX)), c=RNG.normal(0, 1, len(IDX))), index=IDX)


def test_components_add_up_and_cascade_sums_to_one():
    x = drivers().a
    comp = ins.scale_components(x)
    assert list(comp.columns) == ["day-to-day", "seasonal cycle", "anomalies"]
    assert np.allclose(comp.sum(axis=1), x)
    assert ins.variance_cascade(x).sum() == pytest.approx(1, abs=0.15)   # covariances small
    monthly = ins.scale_components(x.resample("MS").mean(), windows=())
    assert list(monthly.columns) == ["seasonal cycle", "anomalies"]


def test_scale_importance_finds_the_driver_and_interaction():
    X = drivers()
    imp = ins.scale_importance(lambda d: 2 * d.a + 0 * d.b, X, ["a", "b"])
    assert (imp.loc["a"] > 0.95).all() and (imp.loc["b"] < 1e-9).all()
    _, inter = ins.scale_importance(lambda d: d.b * d.c, X, ["b", "c"], interactions=True)
    assert inter["day-to-day"].loc["b", "c"] < 0                     # removing both is not additive here


def test_observed_importance_recovers_signal():
    pytest.importorskip("sklearn")
    X = drivers()
    y = 3 * X.b + 0.1 * RNG.normal(0, 1, len(IDX))
    res = ins.observed_importance(y, X, ["a", "b", "c"], interactions=False)
    assert res["r2"]["day-to-day"] > 0.8
    assert res["importance"]["day-to-day"].idxmax() == "b"


def test_seasonal_lags():
    doy = IDX.dayofyear.values
    X = pd.DataFrame(dict(sun=np.sin(2 * np.pi * (doy - 80) / 365)), index=IDX)
    y = pd.Series(np.sin(2 * np.pi * (doy - 100) / 365), index=IDX)    # y lags the driver by 20 d
    lag = ins.seasonal_lags(y, X, ["sun"]).loc["sun", "lag_days"]
    assert lag == pytest.approx(20, abs=2)


def test_downscale_conserves_daily_mean_and_follows_sun():
    d = pd.Series([3.0, 5.0], index=pd.date_range("2023-06-01", periods=2))
    for shape in ("cosz", "sine"):
        sub = et.downscale.to_subdaily(d, 51.0, 13.6, "1h", shape=shape, utc_offset=1, night_fraction=0.05)
        assert np.allclose(sub.resample("D").mean(), d)
        assert 11 <= sub.idxmax().hour <= 13 and sub.min() > 0          # night share > 0
    w = et.downscale.weights(d.index, 51.0, 13.6, "30min", utc_offset=1)
    assert np.allclose(w.groupby(w.index.normalize()).sum(), 1)
    assert (w.between_time("22:00", "02:00") == 0).all()                 # no sun at night in June


def test_downscale_vpd_shifts_peak_to_afternoon_and_conserves():
    d = pd.Series([3.0, 5.0], index=pd.date_range("2023-06-01", periods=2))
    idx = pd.date_range("2023-06-01", periods=48, freq="1h")
    h = idx.hour.to_numpy()
    vpd = pd.Series(np.clip(np.sin(np.pi * (h - 9) / 12), 0, None) * 2.0, index=idx)   # peaks 15:00
    sun = et.downscale.to_subdaily(d, 51.0, 13.6, "1h", utc_offset=1)
    mix = et.downscale.to_subdaily(d, 51.0, 13.6, "1h", utc_offset=1, vpd=vpd, rad_share=0.5)
    assert np.allclose(mix.resample("D").mean(), d)
    assert np.allclose(et.downscale.to_subdaily(d, 51.0, 13.6, "1h", utc_offset=1, vpd=vpd, rad_share=1.0), sun)
    centroid = lambda s: (s * (s.index.hour + 0.5)).groupby(s.index.normalize()).sum() / s.groupby(s.index.normalize()).sum()
    assert (centroid(mix) > centroid(sun) + 0.5).all()                  # afternoon shift
    assert (mix[sun == 0] == 0).all()                                    # no ET at night from VPD
    nan_day = et.downscale.to_subdaily(d, 51.0, 13.6, "1h", utc_offset=1, vpd=vpd.iloc[:24])
    assert np.allclose(nan_day.iloc[24:], sun.iloc[24:])                 # missing VPD → sun shape
