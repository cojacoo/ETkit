import numpy as np
import pandas as pd
import pytest

from etkit.forcing import icos


def test_parquet_reads_like_csv(tmp_path):
    pytest.importorskip("pyarrow")
    raw = pd.DataFrame({"TIMESTAMP_START": [202001010000, 202001010030], "TA_F": [1.5, -9999.0],
                        "VPD_F": [1.0, 1.0], "LE_F_MDS": [10.0, 20.0], "WS_F": [2.0, 2.0], "P_F": [0.0, 0.1],
                        "UNUSED": [1.0, 2.0]})
    raw.to_csv(tmp_path / "a.csv", index=False)
    small = raw.replace(-9999, np.nan).astype({c: "float32" for c in raw if c != "TIMESTAMP_START"})
    small.to_parquet(tmp_path / "a.parquet", index=False)
    a, b = (icos.fluxnet_hh(tmp_path / f"a.{e}", 51, 13, 300) for e in ("csv", "parquet"))
    a.attrs = b.attrs = {}
    pd.testing.assert_frame_equal(a, b, rtol=1e-6)
