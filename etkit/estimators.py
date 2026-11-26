"""Scikit-style estimators on top of the functional API.

``X`` is a forcing DataFrame with the standard column names and site metadata
in ``X.attrs`` (see :mod:`etkit.forcing.standard`). ``y`` is observed ET.

>>> m = et.PET("priestley_taylor").fit(X, y_obs)   # calibrates alpha
>>> m.params_
>>> et.PET("priestley_taylor", alpha=1.26).predict(X)  # fixed, no calibration

Parameters passed to the constructor are fixed. :meth:`fit` calibrates the
remaining free parameters of the registry record by least squares. This makes
``GridSearchCV`` over a parameter, ``clone`` and ``permutation_importance``
work with scikit-learn installed (``pip install etkit[ml]``); without it the
classes work standalone.
"""

import numpy as np
import pandas as pd

from . import registry
from .forcing.standard import call

try:
    from sklearn.base import BaseEstimator as _Base
except ImportError:  # sklearn is optional
    _Base = object


class Estimator(_Base):
    kind = None

    def __init__(self, method, **params):
        rec = registry.get(method)
        if self.kind and rec.kind != self.kind:
            raise ValueError(f"{method} is a {rec.kind} method, not {self.kind}")
        self.method = method
        self.params = params

    # sklearn's BaseEstimator.get_params forbids **kwargs, so override both.
    def get_params(self, deep=True):
        return {"method": self.method, **self.params}

    def set_params(self, **params):
        if "method" in params:
            self.method = params.pop("method")
        self.params = {**self.params, **params}
        return self

    @property
    def record(self):
        return registry.get(self.method)

    def predict(self, X):
        kw = {**self.params, **getattr(self, "params_", {})}
        out = call(self.record.func, X, **kw)
        return out.to_numpy() if isinstance(out, pd.Series) else np.asarray(out)

    def fit(self, X, y, bounds=4.0):
        """Calibrate free parameters not fixed in the constructor.

        ``bounds``: either a factor f (each parameter p0 is searched in
        [p0/f, p0·f]) or a dict {name: (low, high)}.
        """
        free = [p for p in self.record.params if p not in self.params]
        self.params_ = {}
        if not free:
            return self
        from scipy.optimize import least_squares

        p0 = np.array([self.record.defaults[p] for p in free], float)
        if isinstance(bounds, dict):
            lo, hi = np.array([bounds[p] for p in free], float).T
        else:  # ponytail: multiplicative box around the default; pass a dict for physical bounds
            lo, hi = np.sort([p0 / bounds, p0 * bounds], axis=0)
        y = np.asarray(y, float)

        def resid(p):
            self.params_ = dict(zip(free, p))
            r = self.predict(X) - y
            return np.where(np.isfinite(r), r, 0.0)

        res = least_squares(resid, p0, bounds=(lo, hi))
        self.params_ = dict(zip(free, res.x))
        return self

    def score(self, X, y):
        """R² over time steps where prediction and observation are finite."""
        yhat, y = self.predict(X), np.asarray(y, float)
        ok = np.isfinite(yhat) & np.isfinite(y)
        return 1 - np.sum((y[ok] - yhat[ok]) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2)


class PET(Estimator):
    kind = "PET"


class AET(Estimator):
    kind = "AET"
