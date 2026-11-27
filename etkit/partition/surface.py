"""Soil evaporation after wetting, and snow sublimation."""

import numpy as np
import pandas as pd


def _series(x, like):
    return pd.Series(x, index=like.index) if isinstance(like, pd.Series) else x


def ritchie(ep, precip, u=9.0, alpha=3.5):
    """Two-stage soil evaporation of :cite:t:`ritchie_model_1972`.

    Stage 1 (energy-limited): E = Ep until U [mm] has evaporated since wetting.
    Stage 2 (soil-limited): E = α(√t − √(t−1)), t = days in stage 2,
    α [mm d-½] (Ritchie: 3.3–5.1 depending on soil).
    Rain first refills the stage-2 deficit, any excess the stage-1 store.

    ep: potential soil evaporation [mm d-1] (e.g. Ep e^(−0.4 LAI));
    precip: rain reaching the soil [mm d-1].
    """
    Ep, P = np.asarray(ep, float), np.asarray(precip, float)
    s1, s2, t = 0.0, 0.0, 0.0  # cumulative stage-1 / stage-2 E, days in stage 2
    out = np.zeros(len(Ep))
    for i in range(len(Ep)):
        if P[i] > 0:
            if s1 >= u:  # in stage 2
                s2 -= P[i]
                if s2 < 0:
                    s1, s2, t = max(u + s2, 0.0), 0.0, 0.0
                else:
                    t = (s2 / alpha) ** 2
            else:
                s1 = max(s1 - P[i], 0.0)
        if s1 < u:
            e = min(Ep[i], u - s1)
            s1 += e
        else:
            t += 1
            e = min(Ep[i], alpha * (np.sqrt(t) - np.sqrt(t - 1)))
            s2 += e
        out[i] = e
    return _series(out, ep)


def black(ep, precip, beta=3.5):
    """:cite:t:`black_prediction_1969`: ΣE = β√t from the day of wetting,
    i.e. :func:`ritchie` without stage 1 (U = 0)."""
    return ritchie(ep, precip, u=0.0, alpha=beta)


def boesten_stroosnijder(ep, precip, beta=3.5):
    """:cite:t:`boesten_simple_1986`: ΣE = ΣEp while ΣEp ≤ β², then
    ΣE = β√ΣEp. Rain reduces ΣE; ΣEp is recomputed from it (as in SWAP).

    β [mm½] is a soil parameter (SWAP default 3.5 mm½ ≈ 0.35 cm½)."""
    Ep, P = np.asarray(ep, float), np.asarray(precip, float)
    inv = lambda sa: sa if sa <= beta**2 else (sa / beta) ** 2
    sa = sp = 0.0
    out = np.zeros(len(Ep))
    for i in range(len(Ep)):
        sa = max(sa - P[i], 0.0)
        sp = inv(sa) + Ep[i]
        e = (sp if sp <= beta**2 else beta * np.sqrt(sp)) - sa
        out[i] = e = min(max(e, 0.0), Ep[i])
        sa += e
    return _series(out, ep)


def kuzmin(tmean, wind, ea, clip_zero=True):
    """Potential snow sublimation [mm d-1] after Kuzmin (1953), see :cite:t:`gerics_lexikon_2012`.

    E = (0.18 + 0.098 u) (e_s,ice(T_s) − e_a), e in hPa, with the snow surface
    temperature T_s = min(T_a, 0 °C) and Magnus saturation over ice.
    Only meaningful where snow lies. ``wind`` [m s-1]; ``ea`` [kPa].
    """
    ts = np.minimum(tmean, 0.0)
    es_ice = 6.112 * np.exp(22.46 * ts / (272.62 + ts))  # hPa
    e = (0.18 + 0.098 * wind) * (es_ice - 10 * ea)
    return np.maximum(e, 0) if clip_zero else e
