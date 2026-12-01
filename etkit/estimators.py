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

import warnings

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
        """Run the method on the forcing table X; returns a Series with X's index."""
        _check_timestep(self.record, X)
        kw = {**self.params, **getattr(self, "params_", {})}
        out = call(self.record.func, X, **kw)
        return pd.Series(np.asarray(out, float), index=X.index, name=self.method)

    def fit(self, X, y, bounds=None, factor=4.0):
        """Calibrate free parameters not fixed in the constructor.

        Search ranges, in order: ``bounds={name: (low, high)}``, the registry
        record's bounds, else [p0/factor, p0·factor] around the default p0.
        """
        free = [p for p in self.record.params if p not in self.params]
        self.params_ = {}
        if not free:
            return self
        from scipy.optimize import least_squares

        p0 = np.array([self.record.defaults[p] for p in free], float)
        known = {**(self.record.bounds or {}), **(bounds or {})}
        # ponytail: multiplicative box when nothing is known; physical bounds go in the registry
        box = np.sort([p0 / factor, p0 * factor], axis=0).T
        lo, hi = np.array([known.get(p, b) for p, b in zip(free, box)], float).T
        p0 = np.clip(p0, lo, hi)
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


def _check_timestep(rec, X):
    """Warn when the data's time step does not match the method's (registry ``timestep``)."""
    idx = getattr(X, "index", None)
    if not isinstance(idx, pd.DatetimeIndex) or len(idx) < 3:
        return
    step = pd.Series(idx).diff().median()
    ts = rec.timestep
    wrong = ((ts.startswith("monthly") and "daily" not in ts and step < pd.Timedelta("20D"))
             or (ts == "weekly" and step < pd.Timedelta("5D"))
             or (ts.startswith("half-hourly") and step >= pd.Timedelta("1D"))
             or (ts == "daily" and step >= pd.Timedelta("20D") and rec.kind == "AET"))
    if wrong:
        warnings.warn(f"{rec.name} is meant for {ts} data, got a time step of {step}.", stacklevel=3)


class PET(Estimator):
    kind = "PET"


class AET(Estimator):
    kind = "AET"


class Pipeline(Estimator):
    """PET step followed by an AET step: the PET output becomes column ``pet``.

    >>> pipe = et.Pipeline(et.PET("pm_fao56"), et.AET("evap_19", smax=150))
    >>> pipe.fit(X, y_aet)   # calibrates the AET step; the PET step is used as given

    Parameters are addressed as ``pet__name`` / ``aet__name`` (scikit-learn
    convention), e.g. in ``GridSearchCV``.
    """

    def __init__(self, pet, aet):
        self.pet, self.aet = pet, aet

    def get_params(self, deep=True):
        out = {"pet": self.pet, "aet": self.aet}
        if deep:
            for k in ("pet", "aet"):
                out.update({f"{k}__{n}": v for n, v in getattr(self, k).get_params().items()})
        return out

    def set_params(self, **params):
        for k in ("pet", "aet"):
            if k in params:
                setattr(self, k, params.pop(k))
        for name, v in params.items():
            step, n = name.split("__", 1)
            getattr(self, step).set_params(**{n: v})
        return self

    @property
    def record(self):
        return self.aet.record

    def _with_pet(self, X):
        X2 = X.copy()
        X2["pet"] = self.pet.predict(X)
        return X2

    def predict(self, X):
        return self.aet.predict(self._with_pet(X))

    def fit(self, X, y, **kw):
        self.aet.fit(self._with_pet(X), y, **kw)
        return self
