import numpy as np
import pandas as pd

import etkit as et


def test_recovers_known_response_and_ignores_season():
    rng = np.random.default_rng(1)
    i = pd.date_range("2015-01-01", periods=3000)
    x = pd.DataFrame(rng.normal(size=(3000, 2)), index=i, columns=["a", "b"])
    season = 10 * np.sin(2 * np.pi * i.month / 12)
    r = et.inspection.control_response(20 + season + 2 * x.a + rng.normal(size=3000), x.add(season, axis=0), n_boot=50)
    assert abs(r.response.a - 10) < 1                       # 2 of 20 per unit (sd = 1)
    assert abs(r.response.b) < 1
    assert (r.lo <= r.response).all() and (r.response <= r.hi).all()
