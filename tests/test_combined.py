"""Combined drought indicators, EDI, events and SPI/SPEI input handling."""
import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit import indices as ind

IDX = pd.date_range("1981-01-01", "2020-12-31")
RNG = np.random.default_rng(3)
P = pd.Series(RNG.gamma(0.6, 4.0, len(IDX)), index=IDX)
SWC = P.rolling(60, min_periods=1).mean() * 5 + 10
FAPAR = (SWC.rolling(30, min_periods=1).mean() / 100) + RNG.normal(0, 0.005, len(IDX))

# Cammalleri et al. (2021) Fig. 4: columns a-h, each with the sub-cases z in [-1, 0) and z >= 0.
# (dry precipitation, z_sm, z_fapar) -> stage after previous stage 0/4, 1, 2/5, 3/6
N, D, OK = -0.5, -1.5, 0.5
FIG4 = [((0, N, OK), (0, 4, 5, 4)), ((0, OK, OK), (0, 4, 4, 4)),      # a
        ((0, OK, N), (0, 4, 4, 6)), ((0, N, N), (0, 4, 5, 6)),
        ((1, N, OK), (1, 1, 5, 1)), ((1, OK, OK), (1, 1, 1, 1)),      # b
        ((1, OK, N), (1, 1, 1, 6)), ((1, N, N), (1, 1, 5, 6)),
        ((0, D, N), (0, 2, 2, 6)), ((0, D, OK), (0, 2, 2, 2)),        # c
        ((0, OK, D), (0, 3, 3, 3)), ((0, D, D), (0, 3, 3, 3)),        # d, e
        ((1, D, N), (2, 2, 2, 6)), ((1, D, OK), (2, 2, 2, 2)),        # f
        ((1, OK, D), (3, 3, 3, 3)), ((1, D, D), (3, 3, 3, 3))]        # g, h
PATH = {0: [], 1: [(1, OK, OK)], 2: [(1, D, OK)], 3: [(1, OK, D)], 4: [(1, OK, OK), (0, OK, OK)],
        5: [(1, D, OK), (0, N, OK)], 6: [(1, OK, D), (0, OK, N)]}     # shortest way into each stage


def run_cdi(steps, **kw):
    """One step per month (SPI is monthly), read at its first dekad."""
    m = pd.date_range("2000-01-01", periods=len(steps), freq="MS")
    dry, sm, fa = (pd.Series(v, index=m, dtype=float) for v in zip(*steps))
    return ind.cdi(dry * 0, np.where(dry, -1.5, 0) + dry * 0, sm, fa, version=2, **kw).astype(int).tolist()


@pytest.mark.parametrize("state, expected", FIG4)
def test_cdi_reproduces_figure_4(state, expected):
    for group, want in zip(((0, 4), (1,), (2, 5), (3, 6)), expected):
        for prev in group:
            got = run_cdi(PATH[prev] + [state])
            assert got[-1] == want and (not PATH[prev] or got[-2] == prev)


# CDI v4.1.1 factsheet, table 2a: (SPI-1, SPI-3, z_sm, z_fapar) -> stage after previous 0/4, 1, 2, 5, 3, 6
L, M, H = -0.7, -0.2, 0.5                                             # recovery steps of an anomaly
A, B, C, F = (0, 0.2), (0, -1.5), (0, 0.2), (0, -1.5)                 # normal or dry precipitation
WET = (0.7, 0.2)                                                      # SPI-1 > 0.5 and SPI-3 > 0
V4 = [((*A, L, H), (0, 4, 2, 4, 4, 4)), ((*A, M, H), (0, 4, 5, 4, 4, 4)), ((*A, H, H), (0, 4, 4, 4, 4, 4)),
      ((*A, H, L), (0, 4, 4, 4, 3, 4)), ((*A, H, M), (0, 4, 4, 4, 6, 4)),
      ((*B, L, H), (1, 1, 2, 1, 1, 1)), ((*B, M, H), (1, 1, 5, 1, 1, 1)), ((*B, H, H), (1, 1, 1, 1, 1, 1)),
      ((*B, H, L), (1, 1, 1, 1, 3, 1)), ((*B, H, M), (1, 1, 1, 1, 6, 1)),
      ((*WET, D, H), (0, 2, 2, 2, 2, 2)), ((*C, D, H), (2, 2, 2, 2, 2, 2)),
      ((*C, D, L), (2, 2, 2, 2, 3, 2)), ((*C, D, M), (2, 2, 2, 2, 6, 2)),
      ((*A, H, D), (0, 3, 3, 3, 3, 3)), ((*A, D, D), (3,) * 6),
      ((*F, D, H), (2,) * 6), ((*F, D, L), (2, 2, 2, 2, 3, 2)), ((*F, D, M), (2, 2, 2, 2, 6, 2)),
      ((*F, H, D), (3,) * 6), ((*F, D, D), (3,) * 6),
      ((1.2, 0.2, H, D), (0, 4, 4, 4, 4, 4))]                          # too wet: stressed vegetation is not drought
PATH4 = {0: [], 4: [(*B, H, H), (*A, H, H)], 1: [(*B, H, H)], 2: [(*B, D, H)], 5: [(*B, D, H), (*A, M, H)],
         3: [(*B, H, D)], 6: [(*B, H, D), (*A, H, M)]}


@pytest.mark.parametrize("state, expected", V4)
def test_cdi_v4_reproduces_the_factsheet(state, expected):
    for group, want in zip(((0, 4), (1,), (2,), (5,), (3,), (6,)), expected):
        for prev in group:
            steps = PATH4[prev] + [state]
            m = pd.date_range("2000-01-01", periods=len(steps), freq="MS")
            got = ind.cdi(*(pd.Series(v, index=m, dtype=float) for v in zip(*steps))).astype(int).tolist()
            assert got[-1] == want and (not PATH4[prev] or got[-2] == prev)


def test_cdi_recovery_limit_gap_and_lag():
    assert run_cdi([(1, D, OK)] + [(0, N, OK)] * 6) == [2, 5, 5, 5, 5, 4, 0]     # 4 dekads, then over
    assert run_cdi([(1, OK, D)] + [(0, D, N)] * 5) == [3, 6, 6, 6, 6, 2]
    m = pd.date_range("2000-01-01", periods=3, freq="MS")
    s = pd.Series([-1.5, 0, 0], index=m)
    z = pd.Series([0.5, np.nan, D], index=m)
    assert ind.cdi(s * 0, s, z, version=2).fillna(-9).tolist() == [1, -9, 2]               # the gap keeps the event alive
    lagged = ind.cdi(s * 0, s, z.fillna(0.5), spi_lag=1, version=2)
    assert np.isnan(lagged.iloc[0]) and lagged.iloc[1] == 1                     # SPI of January acts in February


def test_compute_cdi_and_dekads():
    d = ind.dekadal(P)
    assert set(d.index.day) == {1, 11, 21} and d.iloc[2] == pytest.approx(P["1981-01-21":"1981-01-31"].mean())
    out = ind.compute_cdi(P, SWC, FAPAR)
    assert {0, 1, 2, 3, 4} <= set(out.cdi.dropna()) <= set(range(7))
    v2 = ind.compute_cdi(P, SWC, FAPAR, version=2)
    assert (v2.cdi[v2.z_fapar < -1].dropna().isin([0, 3])).all()
    assert ((out.cdi != 3) | (out.z_fapar <= -0.5)).all()                       # alert needs stressed vegetation
    summer = pd.Series(IDX.month.isin(range(5, 10)), index=IDX)
    assert not ind.compute_cdi(P, SWC, FAPAR, off_season=~summer).cdi[lambda c: ~c.index.month.isin(range(5, 10))].eq(3).any()
    assert not ind.compute_cdi(P, SWC, FAPAR, snow=summer).cdi[lambda c: c.index.month.isin(range(5, 10))].isin([2, 3, 5, 6]).any()
    assert not ind.compute_cdi(P, SWC).cdi.isin([3, 6]).any()                   # no fAPAR, no alert
    assert ind.compute_cdi(P, SWC * 7 + 3).cdi.equals(ind.compute_cdi(P, SWC).cdi)  # any linear soil-water unit
    with pytest.warns(UserWarning, match="baseline"):
        ind.compute_cdi(P, SWC["2015":])
    assert "compute_cdi" == et.registry.get("cdi").func.__name__


def test_msdi_and_percentile_cdi():
    m = ind.msdi(P, SWC)
    marginal = pd.concat([ind.standardized(P), ind.standardized(SWC)], axis=1).min(axis=1)
    assert (m <= marginal + 1e-9).all() and m.mean() < 0                        # joint below either single index
    c = ind.percentile_cdi(P, SWC, -P, FAPAR)
    assert 0 < c.min() and c.max() == 1 and c.corr(ind.standardized(SWC)) > 0.5


def test_edi_by_hand():
    p = pd.Series(np.arange(1.0, 1101.0), index=pd.date_range("2001-01-01", periods=1100))
    short = ind.edi(p, duration=3)
    # EP = P1 (1 + 1/2 + 1/3) + P2 (1/2 + 1/3) + P3 / 3; one mm more on every day adds 3 mm
    assert short.iloc[:2].isna().all() and short.notna().iloc[2:].all()
    ep = p * 11 / 6 + p.shift(1) * 5 / 6 + p.shift(2) / 3
    july = ep[(ep.index.month == 7) & (ep.index.day == 15)]
    want = (july - july.mean()) / july.std(ddof=0)
    assert np.allclose(short[july.index], want)
    e = ind.edi(P)
    assert abs(e.mean()) < 0.01 and e.std() == pytest.approx(1, abs=0.03)


def test_events_mckee():
    x = pd.Series([0.2, -0.5, -1.2, -0.1, 0.3, -0.9, 0.1, -2.0, np.nan, -1.0], index=pd.date_range("2000-01-01", periods=10, freq="MS"))
    e = ind.events(x)
    assert e.duration.tolist() == [3, 1, 1] and e.severity.tolist() == pytest.approx([1.8, 2.0, 1.0])
    assert e.peak.tolist() == [-1.2, -2.0, -1.0] and ind.events(x.abs()).empty


def test_spei_loglogistic():
    pet = pd.Series(2 + 1.5 * np.sin(2 * np.pi * (IDX.dayofyear - 110) / 365), index=IDX)
    s = ind.compute_spei(P, pet, scale=3, distribution="log-logistic").dropna()
    assert abs(s.mean()) < 0.1 and abs(s.std() - 1) < 0.1
    assert s.corr(ind.compute_spei(P, pet, scale=3)) > 0.99


def test_spi_gap_is_missing_and_zero_rain_is_dry():
    gap = P.copy()
    gap["2010-06"] = np.nan
    s = ind.compute_spi(gap, scale=3)
    assert s["2010-06":"2010-08"].isna().all() and s["2010-09":].notna().all()
    zero = P.copy()
    zero["2010-06"] = 0.0
    assert ind.compute_spi(zero, scale=1)["2010-06-01"] < -1.5
