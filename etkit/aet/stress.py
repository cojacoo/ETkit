"""Water-stress reduction factors (0 … 1) that scale potential ET."""

import numpy as np


def fao56_ks(dr, taw, p=0.5):
    """FAO-56 water-stress coefficient Ks, eq. 84 :cite:p:`allen_crop_1998`.

    Ks = (TAW − Dr) / ((1 − p) TAW) for Dr > RAW = p·TAW, else 1.

    dr: root-zone depletion [mm]; taw: total available water [mm];
    p: depletion fraction without stress (FAO-56 Table 22; 0.5 is common).
    Equal to :func:`etkit.aet.bucket.evap_3` with S = TAW − Dr and p1 = 1 − p.
    """
    return np.clip((taw - dr) / ((1 - p) * taw), 0, 1)


def feddes(h, h1=-10.0, h2=-25.0, h3h=-200.0, h3l=-800.0, h4=-8000.0,
           tp=None, tph=5.0, tpl=1.0):
    """Root-water-uptake reduction α(h) after :cite:t:`feddes_simulation_1978`.

    Piecewise linear in pressure head h [cm] (negative = suction):
    0 above h1 (oxygen stress), rising to 1 at h2, 1 down to h3, falling to 0
    at h4 (wilting). h3 depends on the potential transpiration tp [mm d-1]:
    h3h for tp ≥ tph, h3l for tp ≤ tpl, linear in between (as in SWAP).
    Defaults are SWAP's grass values; without tp, h3 = h3h.
    """
    h = np.asarray(h, float)
    if tp is None:
        h3 = h3h
    else:
        w = np.clip((np.asarray(tp, float) - tpl) / (tph - tpl), 0, 1)
        h3 = h3l + w * (h3h - h3l)
    wet = np.clip((h1 - h) / (h1 - h2), 0, 1)   # 0 at h1 → 1 at h2
    dry = np.clip((h - h4) / (h3 - h4), 0, 1)   # 1 at h3 → 0 at h4
    return np.minimum(wet, dry)
