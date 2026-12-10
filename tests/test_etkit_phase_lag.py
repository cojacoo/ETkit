import numpy as np
import pandas as pd
import pytest

import etkit as et

I = pd.date_range("2020-05-01", "2020-08-31 23:30", freq="30min")
H = I.hour + I.minute / 60
DAY = pd.Series(np.random.default_rng(0).uniform(0.5, 1, 200)[I.dayofyear - 100], I)     # cloudiness
SUN = (800 * DAY * np.cos(2 * np.pi * (H - 12.5) / 24)).clip(lower=0)


@pytest.mark.parametrize("shift", [-40, 0, 60])
def test_phase_lag_recovers_a_known_shift(shift):
    y = 50 * DAY + 300 * DAY * np.cos(2 * np.pi * (H - 12.5 - shift / 60) / 24)
    r = et.inspection.phase_lag(y.where(SUN > 100), SUN, n_boot=50)
    assert r.lag == pytest.approx(shift, abs=2) and r.lo - 1e-9 <= r.lag <= r.hi + 1e-9 and r.days > 100


def test_half_days_do_not_count():
    assert et.inspection.phase_lag(SUN.where((SUN > 100) & (H < 12)), SUN).days == 0
