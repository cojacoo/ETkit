"""Conceptual soil-moisture stress functions for actual ET (bucket models).

The flux functions ``evap_1`` … ``evap_23`` follow the numbering of the MARRMoT
toolbox :cite:p:`knoben_modular_2019,trotter_marrmot_2022`. They were written
independently from the published equations (MARRMoT is GPL-3; no code was
copied). All are vectorised and take

    S     storage [mm]            Smax  maximum storage [mm]
    Ep    potential ET [mm d-1]   dt    time step [d]
    p1…p3 flux parameters (meaning per function)

and return actual ET [mm d-1]. Multi-store fluxes (8, 9, 14, 15, 16) take the
storages S1, S2 explicitly.

:func:`bucket` runs a single-store daily water balance with any single-store
flux. The ready-made models in :data:`MODELS` (``et.aet.bucket.MODELS["evap_19"]``)
are what the registry and ``et.AET("evap_19")`` use. Burns et al. (2026)
:cite:p:`burns_systematic_2026` found ``evap_19`` best overall.
"""

import inspect

import numpy as np
import pandas as pd

mn, mx = np.minimum, np.maximum


def _min(*a):
    return mn.reduce(np.broadcast_arrays(*a)) if len(a) > 2 else mn(*a)


def evap_1(S, Smax, Ep, dt=1):
    """Evaporation at the potential rate, limited by storage."""
    return mn(S / dt, Ep)


def evap_2(S, Smax, Ep, dt=1, p1=5.0):
    """Plant-controlled rate p1 [mm d-1] scaled by relative storage."""
    return _min(p1 * S / Smax, Ep, S / dt)


def evap_3(S, Smax, Ep, dt=1, p1=0.5):
    """Linear below a threshold p1·Smax [-], potential above.

    With p1 = 1 − p this is the FAO-56 Ks (:func:`etkit.aet.stress.fao56_ks`)."""
    return _min(S / (p1 * Smax) * Ep, Ep, S / dt)


def evap_4(S, Smax, Ep, dt=1, p1=1.0, p2=0.1):
    """Scaled (p1) linear increase above a wilting point p2·Smax."""
    return mn(Ep * mx(0, p1 * (S - p2 * Smax) / (Smax - p2 * Smax)), S / dt)


def evap_5(S, Smax, Ep, dt=1, p1=0.5):
    """Bare-soil evaporation from the fraction (1 − p1), scaled by S/Smax."""
    return mx(mn((1 - p1) * S / Smax * Ep, S / dt), 0)


def evap_6(S, Smax, Ep, dt=1, p1=0.8, p2=0.5):
    """Transpiration from the vegetated fraction p1; potential above p2·Smax."""
    return _min(p1 * Ep, p1 * Ep * S / (p2 * Smax), S / dt)


def evap_7(S, Smax, Ep, dt=1):
    """Linear in relative storage."""
    return mn(S / Smax * Ep, S / dt)


def evap_8(S1, S2, Ep, dt=1, p1=0.8, p2=50.0):
    """Transpiration from S1 (vegetated fraction p1, wilting point p2 [mm]),
    weighted by S1's share of S1 + S2."""
    w = S1 / (S1 + S2)
    return mx(_min(w * p1 * Ep, w * S1 / p2 * p1 * Ep, S1 / dt), 0)


def evap_9(S1, S2, Smax, Ep, dt=1, p1=0.8):
    """Bare-soil evaporation (1 − p1) from S1, weighted by S1/(S1+S2) and
    S1/(Smax − S2)."""
    return mx(mn(S1 / (S1 + S2) * (1 - p1) * S1 / (Smax - S2) * Ep, S1 / dt), 0)


def evap_10(S, Smax, Ep, dt=1, p1=0.5):
    """Evaporation from the fraction p1, scaled by S/Smax."""
    return mx(mn(p1 * S / Smax * Ep, S / dt), 0)


def evap_11(S, Smax, Ep, dt=1):
    """Quadratic in relative storage: (2 S/Smax − (S/Smax)²) Ep."""
    r = S / Smax
    return mx(0, (2 * r - r**2) * Ep)


def evap_12(S, Smax, Ep, dt=1, p1=50.0):
    """Deficit store: exponential decline once S passes p1 [mm]."""
    return mn(1, np.exp(2 * (1 - S / p1))) * Ep


def evap_13(S, Smax, Ep, dt=1, p1=0.9, p2=1.0):
    """Constant fraction p1**p2 of Ep, limited by storage."""
    return mn(p1**p2 * Ep, S / dt)


def smooth_threshold(S, Smin, r=0.01, e=5.0):
    """Logistic switch, ≈1 for S < Smin and ≈0 above (MARRMoT smoothing)."""
    Smin = mx(Smin, 0)
    scale = np.where(r * Smin == 0, r, r * Smin)
    return 1 / (1 + np.exp((S - Smin + r * e * Smin) / scale))


def evap_14(S1, S2, S2min, Ep, dt=1, p1=0.9, p2=1.0):
    """evap_13 from S1, active only while S2 is below S2min."""
    return mn(p1**p2 * Ep, S1 / dt) * smooth_threshold(S2, S2min)


def evap_15(S1, S1max, S2, S2min, Ep, dt=1):
    """evap_7 from S1, active only while S2 is below S2min."""
    return mn(S1 / S1max * Ep * smooth_threshold(S2, S2min), S1 / dt)


def evap_16(S1, S2, S2min, Ep, dt=1, p1=1.0):
    """p1·Ep from S1, active only while S2 is below S2min."""
    return mn(p1 * Ep * smooth_threshold(S2, S2min), S1 / dt)


def evap_17(S, Smax, Ep, dt=1, p1=0.1):
    """Logistic in S for stores that can go negative; p1 [mm-1]."""
    return Ep / (1 + np.exp(-p1 * S))


def evap_18(S, Smax, Ep, dt=1, p1=1.0, p2=1.0, p3=100.0):
    """Deficit store: p1 exp(−p2 S/p3) Ep, p3 [mm]."""
    return p1 * np.exp(-p2 * S / p3) * Ep


def evap_19(S, Smax, Ep, dt=1, p1=1.0, p2=1.0):
    """Non-linear: p1 (S/Smax)**p2 Ep, limited by Ep and storage."""
    return _min(S / dt, Ep, p1 * mx(0, S / Smax) ** p2 * Ep)


def evap_20(S, Smax, Ep, dt=1, p1=5.0, p2=0.5):
    """Maximum rate p1 [mm d-1] reached at p2·Smax, linear below."""
    return _min(p1 * S / (p2 * Smax), Ep, S / dt)


def evap_21(S, Smax, Ep, dt=1, p1=100.0, p2=0.1):
    """Linear below p1 [mm], never below the fraction p2 of Ep."""
    return mn(mx(p2, mn(S / p1, 1)) * Ep, S / dt)


def evap_22(S, Smax, Ep, dt=1, p1=20.0, p2=100.0):
    """Zero below p1 [mm], potential above p2 [mm], linear in between.

    (MARRMoT documents p1 as wilting point and p2 as the lower threshold; the
    equation needs p1 < p2 for ET to increase with S.)"""
    return mn(S / dt, mx(0, mn((S - p1) / (p2 - p1) * Ep, Ep)))


def evap_23(S, Smax, Ep, dt=1, p1=0.8, p2=0.5):
    """evap_6 (vegetated fraction p1, field-capacity coefficient p2) plus
    evap_5-type bare-soil evaporation from the fraction 1 − p1."""
    soil = (1 - p1) * S / Smax * Ep
    return _min(p1 * Ep + soil, p1 * Ep * S / (p2 * Smax) + soil, S / dt)


# Single-store fluxes where S is storage content (0 … Smax). 12, 17 and 18 use
# deficit or signed stores, 8, 9, 14–16 need a second store.
SINGLE_STORE = (1, 2, 3, 4, 5, 6, 7, 10, 11, 13, 19, 20, 21, 22, 23)


def bucket(precip, pet, flux=evap_19, smax=150.0, s0=None, dt=1.0, full=False, **p):
    """Single-store daily water balance with a MARRMoT-type ET flux.

    Per step: S += P·dt; overflow Q = max(S − Smax, 0) leaves; then
    E = flux(S, Smax, Ep) is withdrawn. Explicit operator splitting, so the
    balance closes exactly: ΣP = ΣE + ΣQ + ΔS.

    Parameters
    ----------
    precip, pet: array-like or pandas.Series [mm d-1].
    flux: callable, one of the single-store ``evap_N``.
    smax: maximum storage [mm].
    s0: initial storage [mm]; default Smax (start wet, spin up as needed).
    full: if True, return a DataFrame with aet, storage, runoff.
    **p: flux parameters p1, p2, …

    Steps with non-finite P or Ep give NaN ET and leave the storage unchanged.
    """
    # ponytail: explicit split instead of MARRMoT's implicit Euler solver;
    # differs for fluxes that drain the store within a step.
    P, E = np.asarray(precip, float), np.asarray(pet, float)
    s = smax if s0 is None else float(s0)
    out = np.full((len(P), 3), np.nan)
    for t in range(len(P)):
        if not (np.isfinite(P[t]) and np.isfinite(E[t])):
            out[t, 1] = s
            continue
        s += P[t] * dt
        q = max(s - smax, 0.0)
        s -= q
        e = min(float(flux(s, smax, E[t], dt, **p)), s / dt)
        s -= e * dt
        out[t] = e, s, q / dt
    idx = precip.index if isinstance(precip, pd.Series) else None
    if full:
        return pd.DataFrame(out, columns=["aet", "storage", "runoff"], index=idx)
    return pd.Series(out[:, 0], index=idx, name="aet") if idx is not None else out[:, 0]


def _model(n):
    flux = globals()[f"evap_{n}"]
    fp = [q for q in inspect.signature(flux).parameters.values() if q.name.startswith("p")]

    def model(precip, pet, smax=150.0, s0=None, **p):
        return bucket(precip, pet, flux, smax, s0, **p)

    P = inspect.Parameter
    model.__signature__ = inspect.Signature(
        [P("precip", P.POSITIONAL_OR_KEYWORD), P("pet", P.POSITIONAL_OR_KEYWORD),
         P("smax", P.POSITIONAL_OR_KEYWORD, default=150.0),
         P("s0", P.POSITIONAL_OR_KEYWORD, default=None)] + fp)
    model.__name__ = f"bucket_evap_{n}"
    model.__doc__ = f"Single-store bucket with :func:`evap_{n}`.\n\n{flux.__doc__}"
    return model


MODELS = {f"evap_{n}": _model(n) for n in SINGLE_STORE}


# Names and sources of the 23 MARRMoT stress functions.
# description/features/rank: Burns et al. (2026), Table 2 and 3 (rank over GR4J, SIMHYD, VIC;
# 1 = best); models: their Table S2. The eight functions they did not test (5, 9, 10, 12, 14,
# 15, 17, 18) use the MARRMoT flux-file descriptions and the MARRMoT model files that call them.
# alias: an ETkit short name, after the characteristic source model where there is one.
CATALOGUE = {
    1: ("potential_rate", "Evaporation at the potential rate", "linear", 15,
        "SimHyd, Sacramento-SMA, NAM, PRMS, Penman, Tank, HYCYMODEL, Flex-I, … (21 models)"),
    2: ("simhyd", "Evaporation at a scaled, plant-controlled rate", "linear", 12, "SimHyd, MODHYDROLOG"),
    3: ("hbv", "Evaporation based on scaled current water storage and wilting point", "linear", 4,
        "HBV-96, TOPMODEL, Flex-I, Flex-IS, Flex-B, HYCYMODEL, Collie River v2/v3"),
    4: ("plateau", "Constrained, scaled evaporation if storage is above a wilting point",
        "non-linear, threshold", 5, "Plateau model"),
    5: ("newzealand_bare_soil", "Evaporation from bare soil scaled by relative storage", None, None,
        "New Zealand v1/v2, United States v1, Susannah Brook v1"),
    6: ("newzealand_wilting_point", "Transpiration from vegetation at the potential rate if storage is above "
        "a wilting point and scaled by relative storage if not", "linear", 7,
        "New Zealand v1/v2, Susannah Brook v1"),
    7: ("vic", "Evaporation scaled by relative storage", "linear", 9,
        "VIC, HyMOD, Sacramento-SMA, NAM, PRMS, Collie River, MOPEX-1…5, … (18 models)"),
    8: ("us1_transpiration", "Transpiration from vegetation at potential rate if soil moisture is above the "
        "wilting point and linearly decreasing if not; scaled by relative storage across all stores",
        "linear, threshold", 3, "United States model v1"),
    9: ("us1_bare_soil", "Evaporation from bare soil scaled by relative storage and by relative water "
        "availability across all stores", None, None, "United States model v1"),
    10: ("us1_evaporation", "Evaporation from bare soil scaled by relative storage", None, None,
         "United States model v1"),
    11: ("gr4j", "Evaporation quadratically related to current soil moisture", "quadratic", 11, "GR4J"),
    12: ("ihacres", "Evaporation from deficit store, with exponential decline as deficit goes below a "
         "threshold", None, None, "IHACRES"),
    13: ("smar", "Exponentially scaled evaporation", "exponential, non-linear", 9, "SMAR"),
    14: ("smar_threshold", "Exponentially scaled evaporation that only activates if another store goes "
         "below a threshold", None, None, "SMAR"),
    15: ("nam", "Scaled evaporation if another store is below a threshold", None, None, "NAM, PRMS"),
    16: ("thames", "Scaled evaporation if another store is below a threshold", "threshold", 11,
         "Penman, Thames Catchment Model"),
    17: ("mcrm", "Scaled evaporation from a store that allows negative values", None, None,
         "Midland Catchment Runoff Model"),
    18: ("classic", "Exponentially declining evaporation from deficit store", None, None, "CLASSIC"),
    19: ("lascam", "Non-linear scaled evaporation", "non-linear", 1, "LASCAM, GSM-SOCONT"),
    20: ("gsfb", "Evaporation limited by a maximum evaporation rate and scaled below a wilting point",
         "linear, threshold", 13, "GSFB"),
    21: ("xinanjiang", "Threshold-based evaporation with constant minimum rate", "threshold", 2, "Xinanjiang"),
    22: ("echo", "Threshold-based evaporation rate", "linear, threshold", 14, "ECHO"),
    23: ("ihm", "Transpiration from vegetation at the potential rate if storage is above field capacity and "
         "scaled by relative storage if not, plus bare-soil evaporation scaled by relative storage",
         "linear, threshold", 7, "Forellenbach model (IHM)"),
}
ALIASES = {v[0]: f"evap_{n}" for n, v in CATALOGUE.items()}


def catalogue():
    """Table of all 23 MARRMoT stress functions: ETkit alias, description, Burns et al.
    (2026) features and rank, source models, and whether ETkit runs it as a single-store model."""
    rows = [dict(function=f"evap_{n}", alias=a, description=d, features_burns2026=f, rank_burns2026=r,
                 models=m, single_store=n in SINGLE_STORE) for n, (a, d, f, r, m) in CATALOGUE.items()]
    return pd.DataFrame(rows).set_index("function")
