"""Mutual information: known values for normal variables, and the conditional form."""
import numpy as np
import pytest

from etkit.inspection import mutual_information


def test_mutual_information():
    rng = np.random.default_rng(1)
    z, a, b = rng.normal(size=(3, 3000))
    x, y = z + a, z + b                                  # r = 0.5, linked through z only
    assert mutual_information(x, y) == pytest.approx(25, abs=5)
    assert mutual_information(x, y, given=z) < 4
    assert mutual_information(x, 5 + np.exp(y)) == pytest.approx(mutual_information(x, y), abs=2)
    assert mutual_information(a, a ** 2) > 80            # invisible to a correlation
    assert mutual_information(a, b) < 4
    assert mutual_information(a, x, given=z) > 90        # x is z + a
