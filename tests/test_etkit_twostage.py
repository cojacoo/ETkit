"""Two-stage (Shokri & Or 2011) surface evaporation in Palmer's water balance."""

import numpy as np
import pandas as pd
import pytest

import etkit as et

idx = pd.date_range("1991-01-01", "2010-12-31", freq="D")
rng = np.random.default_rng(42)
P = pd.Series(rng.gamma(0.6, 3.5, len(idx)), index=idx)
E = pd.Series(np.clip(2 + 2 * np.sin(2 * np.pi * (idx.dayofyear - 110) / 365), 0.1, None), index=idx)


def test_default_path_unchanged():
    # values from the code before the option existed (commit 19b74ac)
    s = et.indices.compute_scpdsi(P, E, awc_mm=120)
    w = et.indices.palmer_water_balance(P, E, awc_mm=120)
    assert s.scpdsi.sum() == -136.6075747483235 and s.zindex.sum() == -57.758955108565736
    assert w.aet.sum() == 12336.714181113515 and w.storage.sum() == 16917.41456417816
    assert w.equals(et.indices.palmer_water_balance(P, E, awc_mm=120, evaporation="palmer"))


def test_shokri_or_e2_in_paper_range():
    # lab conditions of the 0.224 mm sand (Table 1): 25 °C, RH 20.6 %, φ = 0.41
    e2, xi = et.partition.shokri_or(25.0, 20.6, d=0.224, porosity=0.41, full=True)
    assert 3 <= xi <= 14                        # vaporization plane, Fig. 6b
    assert 0.5 <= e2 <= 2.5                     # range at the onset of stage 2 (abstract)
    # by hand: a = 0.0747 mm, Bo = 7.6e-4, ξ = 3.63·a·Bo^-0.48 = 8.52 mm,
    # C_sat = 23.0 g m-3, e2 = 0.41^1.5 · 2.5e-5 · 0.794·C_sat / ξ · 86400
    assert xi == pytest.approx(8.52, abs=0.01) and e2 == pytest.approx(1.217, abs=0.005)


@pytest.mark.parametrize("e2", [0.2, et.partition.shokri_or(pd.Series(12.0, idx), 75.0)])
def test_two_stage_closes_and_evaporates_less(e2):
    w0 = et.indices.palmer_water_balance(P, E, awc_mm=150)
    w = et.indices.palmer_water_balance(P, E, awc_mm=150, evaporation="two_stage", e2=e2)
    end = w.storage.iloc[-1] + w.recharge.iloc[-1] - w.loss.iloc[-1]
    assert w.precip.sum() - w.aet.sum() - w.runoff.sum() - (end - 150) == pytest.approx(0, abs=1e-6)
    assert w.storage.between(0, 150).all() and (w.aet <= w.pet + 1e-9).all()
    assert w.aet.sum() < w0.aet.sum()


def test_two_stage_one_dry_month_by_hand():
    awc, mm = 150 * 0.0393701, 0.0393701
    # one dry month from full: D = 60 mm, stage 1 = 9 mm, then e2 = 6 mm/month · (1 − 9/60)
    et_, *_ = et.indices.drought._water_balance(awc, np.array([60 * mm]), np.array([0.0]),
                                                "two_stage", 6 * mm, 9 * mm)
    ls = 9 + 6 * (1 - 9 / 60)
    lu = (60 - 25.4) * (150 - 25.4) / 150             # lower layer as in Palmer
    assert et_[0] / mm == pytest.approx(ls + lu, rel=1e-4)
    # a huge e2 gives Palmer back
    big, *_ = et.indices.drought._water_balance(awc, np.array([60 * mm]), np.array([0.0]), "two_stage", 1e3, 9 * mm)
    pal, *_ = et.indices.drought._water_balance(awc, np.array([60 * mm]), np.array([0.0]))
    assert big[0] == pytest.approx(pal[0])


def test_two_stage_scpdsi_runs():
    s = et.indices.compute_scpdsi(P, E, awc_mm=120, evaporation="two_stage", e2=0.3)
    assert s.scpdsi.notna().all() and not s.equals(et.indices.compute_scpdsi(P, E, awc_mm=120))
