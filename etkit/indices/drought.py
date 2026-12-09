"""Drought indices: scPDSI, SPI and SPEI.

Ported unchanged from the course module ``et_drought.py``
(Climate-Data-A-hands-on-python-course, C. Jackisch, 2025-11-07, commit 491d9c8).
That code reimplements the algorithms of the ``climate_indices`` package
without numba:

- scPDSI: self-calibrating Palmer Drought Severity Index :cite:p:`wells_self-calibrating_2004`,
  based on :cite:t:`palmer_meteorological_1965`.
- SPI: :cite:t:`mckee_relationship_1993`.
- SPEI: :cite:t:`vicente-serrano_multiscalar_2010`, fitted with Pearson III
  (L-moments, default), gamma, or the log-logistic distribution of the original SPEI.

Requires scipy.
"""

import collections
import math
from math import exp, lgamma, pi, sqrt

import numpy as np
import scipy.special
import scipy.stats

_PDSI_MIN = -4.0
_PDSI_MAX = 4.0
MM_TO_INCHES = 0.0393701



def _check_monthly_totals(**series):
    """Warn when monthly input looks like mean rates [mm d-1] instead of monthly totals [mm]."""
    import warnings
    import pandas as pd
    for name, x in series.items():
        idx = getattr(x, "index", None)
        if not isinstance(idx, pd.DatetimeIndex) or len(idx) < 3:
            continue
        if pd.Series(idx).diff().median() >= pd.Timedelta("28D") and np.nanmax(np.asarray(x, float)) < 15:
            warnings.warn(f"{name}: monthly values below 15 mm look like mean rates [mm d-1]. "
                          "Pass monthly TOTALS [mm] (or daily data, which is summed).", stacklevel=3)


# ===========================================================================
# Utility: reshape 1D monthly array to 2D (years x 12)
# ===========================================================================

def _reshape_to_2d(values, ncols=12):
    """Reshape a 1-D array into 2-D (n_years x ncols), padding with NaN."""
    values = np.asarray(values, dtype=np.float64).flatten()
    remainder = values.shape[0] % ncols
    if remainder > 0:
        values = np.pad(values, (0, ncols - remainder),
                        mode="constant", constant_values=np.nan)
    return values.reshape(-1, ncols)


# ===========================================================================
# Palmer: Water Balance
# ===========================================================================

def _water_balance(awc, pet, precip, evaporation="palmer", e2=None, u=9 * MM_TO_INCHES):
    """Two-layer water balance accounting (Palmer, 1965; Alley, 1984).

    ``evaporation="palmer"`` (default): the surface layer (1 inch) loses water
    at the potential rate. ``"two_stage"``: only its top ``u`` [inches] does
    (stage 1, capillary supply, :cite:t:`ritchie_model_1972`'s U); the rest
    leaves at most at the stage-2 diffusion rate ``e2`` [inches per month,
    scalar or one per month], e.g. from :func:`etkit.partition.shokri_or`.

    Monthly integral of a dry month (P < PET, net demand D = PET − P spread
    evenly over the month; stage-1 water W1 = Ss − (1 inch − u), ≥ 0):
    stage 1 lasts the fraction f1 = W1/D of the month, stage 2 the rest, so

        Ls = D                                    if W1 ≥ D
        Ls = W1 + min(e2 (1 − f1), D − W1, Ss − W1)   otherwise.

    With e2 ≥ D/month this is Palmer's Ls again. The lower layer is left as in
    Palmer (its loss is computed from Palmer's surface loss): it stands for
    root uptake, which the vapour-diffusion limit of the topsoil does not
    restrict, and the unmet surface demand is not shifted to the roots. Hence
    ET(two_stage) ≤ ET(palmer) in every month for the same state. Rain within
    a dry month that restarts stage 1 is not resolved (a monthly model).
    """
    pet = pet.flatten()
    precip = precip.flatten()
    total_months = pet.shape[0]
    if evaporation not in ("palmer", "two_stage"):
        raise ValueError(f"evaporation must be 'palmer' or 'two_stage', not {evaporation!r}")
    if evaporation == "two_stage":
        if e2 is None:
            raise ValueError("two_stage needs the stage-2 rate e2, e.g. from etkit.partition.shokri_or")
        e2 = np.broadcast_to(np.asarray(e2, dtype=np.float64).flatten(), (total_months,))

    ET = np.zeros(total_months)
    PR = np.zeros(total_months)
    R = np.zeros(total_months)
    RO = np.zeros(total_months)
    PRO = np.zeros(total_months)
    L = np.zeros(total_months)
    PL = np.zeros(total_months)

    Ss_awc = min(1.0, awc)
    Su_awc = awc - Ss_awc

    S0 = awc
    Ss0 = Ss_awc
    Su0 = Su_awc

    for k in range(total_months):
        PR[k] = awc - S0
        PRO[k] = awc - PR[k]

        A = Ss0 - pet[k]
        B = precip[k] - pet[k]

        if A >= 0:
            pl_s = pet[k]
            pl_u = 0.0
        else:
            pl_s = Ss0
            pl_u = ((pet[k] - pl_s) * Su0) / awc if awc > 0 else 0.0
            if Su0 < pl_u:
                pl_u = Su0
        PL[k] = pl_s + pl_u

        if B >= 0:
            C = Ss_awc - Ss0
            if C >= B:
                Rs = B
                Ss = Ss0 + Rs
                Ru = 0.0
                Su = Su0
                ro = 0.0
            else:
                Rs = C
                Ss = Ss_awc
                D = B - Rs
                E = Su_awc - Su0
                if E > D:
                    Ru = D
                    ro = 0.0
                else:
                    Ru = E
                    ro = D - Ru
                Su = Su0 + Ru
            Ls = 0.0
            Lu = 0.0
            et = pet[k]
            ro_k = ro
        else:
            if Ss0 >= abs(B):
                Ls = abs(B)
                Ss = Ss0 - Ls
                Lu = 0.0
                Su = Su0
            else:
                Ls = Ss0
                Ss = 0.0
                Lu = min(((abs(B) - Ls) * Su0) / awc if awc > 0 else 0.0, Su0)
                Su = Su0 - Lu
            if evaporation == "two_stage":
                w1 = max(Ss0 - (Ss_awc - u), 0.0)        # stage-1 water left
                if w1 < abs(B):
                    Ls = w1 + min(e2[k] * (1 - w1 / abs(B)), abs(B) - w1, Ss0 - w1)
                    Ss = Ss0 - Ls
            Rs = 0.0
            Ru = 0.0
            ro_k = 0.0
            et = precip[k] + Ls + Lu

        R[k] = Rs + Ru
        L[k] = Ls + Lu
        ET[k] = et
        RO[k] = ro_k

        S0 = Ss + Su
        Ss0 = Ss
        Su0 = Su

    return ET, PR, R, RO, PRO, L, PL


# ===========================================================================
# Palmer: CAFEC coefficients
# ===========================================================================

def _cafec_coeff(actual, potential):
    if potential == 0:
        return 1.0 if actual == 0 else 0.0
    return actual / potential


def _cafec_coefficients(PET, ET, PR, R, RO, PRO, L, PL,
                        data_start_year, cal_start_year, cal_end_year):
    arrays = [PET, ET, PR, R, PRO, RO, PL, L]
    arrays_2d = [_reshape_to_2d(a) for a in arrays]

    idx_start = cal_start_year - data_start_year
    idx_end = cal_end_year - data_start_year + 1
    cal = [a[idx_start:idx_end, :] for a in arrays_2d]

    with np.errstate(invalid='ignore'):
        PET_bar = np.nanmean(cal[0], axis=0)
        ET_bar = np.nanmean(cal[1], axis=0)
        PR_bar = np.nanmean(cal[2], axis=0)
        R_bar = np.nanmean(cal[3], axis=0)
        PRO_bar = np.nanmean(cal[4], axis=0)
        RO_bar = np.nanmean(cal[5], axis=0)
        PL_bar = np.nanmean(cal[6], axis=0)
        L_bar = np.nanmean(cal[7], axis=0)

    alpha = np.array([_cafec_coeff(ET_bar[i], PET_bar[i]) for i in range(12)])
    beta = np.array([_cafec_coeff(R_bar[i], PR_bar[i]) for i in range(12)])
    gamma = np.array([_cafec_coeff(RO_bar[i], PRO_bar[i]) for i in range(12)])
    delta = np.array([_cafec_coeff(L_bar[i], PL_bar[i]) for i in range(12)])

    return alpha, beta, gamma, delta


# ===========================================================================
# Palmer: Z-Index
# ===========================================================================

def _z_index(P, PET, ET, PR, R, RO, PRO, L, PL,
             data_start_year, cal_start_year, cal_end_year):
    alpha, beta, gamma, delta = _cafec_coefficients(
        PET, ET, PR, R, RO, PRO, L, PL,
        data_start_year, cal_start_year, cal_end_year)

    P2 = _reshape_to_2d(P)
    PET2 = _reshape_to_2d(PET)
    PR2 = _reshape_to_2d(PR)
    PRO2 = _reshape_to_2d(PRO)
    PL2 = _reshape_to_2d(PL)
    R2 = _reshape_to_2d(R)
    RO2 = _reshape_to_2d(RO)
    L2 = _reshape_to_2d(L)

    cal_years = cal_end_year - cal_start_year + 1
    idx_s = cal_start_year - data_start_year
    idx_e = cal_end_year - data_start_year + 1

    P_cal = P2[idx_s:idx_e, :]
    PET_cal = PET2[idx_s:idx_e, :]
    PR_cal = PR2[idx_s:idx_e, :]
    PRO_cal = PRO2[idx_s:idx_e, :]
    PL_cal = PL2[idx_s:idx_e, :]
    R_cal = R2[idx_s:idx_e, :]
    RO_cal = RO2[idx_s:idx_e, :]
    L_cal = L2[idx_s:idx_e, :]

    d_hat = np.empty((cal_years, 12))
    for yr in range(cal_years):
        for m in range(12):
            cafec_hat = (alpha[m] * PET_cal[yr, m]
                         + beta[m] * PR_cal[yr, m]
                         + gamma[m] * PRO_cal[yr, m]
                         - delta[m] * PL_cal[yr, m])
            d_hat[yr, m] = P_cal[yr, m] - cafec_hat

    P_bar = np.nanmean(P_cal, axis=0)
    PET_bar = np.nanmean(PET_cal, axis=0)
    R_bar = np.nanmean(R_cal, axis=0)
    L_bar = np.nanmean(L_cal, axis=0)
    RO_bar = np.nanmean(RO_cal, axis=0)

    D_hat = np.nanmean(np.abs(d_hat), axis=0)
    K = np.empty(12)
    z_hat_sum = 0.0
    K_hat = np.empty(12)
    for m in range(12):
        T_hat = (PET_bar[m] + R_bar[m] + RO_bar[m]) / (P_bar[m] + L_bar[m])
        K_hat[m] = 1.5 * math.log10((T_hat + 2.8) / D_hat[m]) + 0.50
        z_hat_sum += D_hat[m] * K_hat[m]
    for m in range(12):
        K[m] = (17.67 * K_hat[m]) / z_hat_sum

    n_years = P2.shape[0]
    z = np.empty((n_years, 12))
    for yr in range(n_years):
        for m in range(12):
            cafec = (alpha[m] * PET2[yr, m]
                     + beta[m] * PR2[yr, m]
                     + gamma[m] * PRO2[yr, m]
                     - delta[m] * PL2[yr, m])
            z[yr, m] = K[m] * (P2[yr, m] - cafec)

    return z.flatten()


# ===========================================================================
# Palmer: PDSI from Z-Index (state machine)
# ===========================================================================

def _pmdi(probability, X1, X2, X3):
    if X3 == 0:
        return X2 if abs(X2) > abs(X1) else X1
    if 0 < probability < 100:
        PRO = probability / 100.0
        if X3 <= 0:
            return (1.0 - PRO) * X3 + PRO * X1
        else:
            return (1.0 - PRO) * X3 + PRO * X2
    return X3


def _find_previous_nonzero(backtrack, k_index):
    for c in range(k_index - 1, 0, -1):
        if backtrack[c] != 0:
            return c + 1
    return 0


def _assign_X_backtracking(X, BT, PX1, PX2, k, prev_nz):
    for i in range(k - 1, prev_nz - 1, -1):
        BT[i] = BT[i + 1]
        if BT[i] == 2:
            if PX2[i] == 0:
                X[i] = PX1[i]
                BT[i] = 1
            else:
                X[i] = PX2[i]
        elif BT[i] == 1:
            if PX1[i] == 0:
                X[i] = PX2[i]
                BT[i] = 2
            else:
                X[i] = PX1[i]


def _backtrack(k, PPe, PX1, PX2, PX3, X, BT):
    r = 0
    for c in range(k, 0, -1):
        if PPe[c] == 0:
            r = c
            break
    for count in range(k, r, -1):
        if (PPe[count] == 100) and (abs(PX3[count]) > 1):
            X[count] = PX3[count]
            if PX3[count] < 0:
                BT[count - 1] = 2
            else:
                BT[count - 1] = 1
        elif BT[count] == 2:
            if PX2[count] == 0:
                X[count] = PX1[count]
                BT[count] = 1
                BT[count - 1] = 1
            else:
                X[count] = PX2[count]
                BT[count - 1] = 2
        elif BT[count] == 1:
            if PX1[count] == 0:
                X[count] = PX2[count]
                BT[count] = 2
                BT[count - 1] = 2
            else:
                X[count] = PX1[count]
                BT[count - 1] = 1
    return X, BT


def _compute_X(Z, k, PPe, X1, X2, PX1, PX2, PX3, X, BT):
    PX1[k] = max(0.0, 0.897 * X1 + (Z[k] / 3))
    PX2[k] = min(0.0, 0.897 * X2 + (Z[k] / 3))
    if (PX1[k] >= 1) and (PX3[k] == 0):
        X[k] = PX1[k]
        PX3[k] = PX1[k]
        PX1[k] = 0
        BT[k] = 1
        X, BT = _backtrack(k, PPe, PX1, PX2, PX3, X, BT)
    elif (PX2[k] <= -1) and (PX3[k] == 0):
        X[k] = PX2[k]
        PX3[k] = PX2[k]
        PX2[k] = 0
        BT[k] = 2
        X, BT = _backtrack(k, PPe, PX1, PX2, PX3, X, BT)
    elif PX3[k] == 0:
        if PX1[k] == 0:
            X[k] = PX2[k]
            BT[k] = 2
            X, BT = _backtrack(k, PPe, PX1, PX2, PX3, X, BT)
        elif PX2[k] == 0:
            X[k] = PX1[k]
            BT[k] = 1
            X, BT = _backtrack(k, PPe, PX1, PX2, PX3, X, BT)
    else:
        X[k] = PX3[k]
    return PX1, PX2, PX3, X, BT


def _between_0s(k, Z, X3, PX1, PX2, PX3, PPe, BT, X):
    PV = 0
    PX1[k] = 0
    PX2[k] = 0
    PPe[k] = 0
    PX3[k] = 0.897 * X3 + (Z[k] / 3)
    X[k] = PX3[k]
    BT[k] = 3
    r = 0
    for count1 in range(k, 0, -1):
        if PPe[count1] == 0:
            r = count1
            break
    for count in range(k, r - 1, -1):
        if BT[count] == 3:
            X[count] = PX3[count]
            if count != r:
                BT[count - 1] = 3
    return PV, PX1, PX2, PX3, PPe, X, BT


def _dry_spell_abatement(k, Z, V, Pe, PPe, PX1, PX2, PX3, X1, X2, X3, X, BT):
    Uw = Z[k] + 0.15
    PV = Uw + max(V, 0)
    if PV <= 0:
        PV, PX1, PX2, PX3, PPe, X, BT = _between_0s(k, Z, X3, PX1, PX2, PX3, PPe, BT, X)
    else:
        Ze = (-2.691 * X3) - 1.5
        Q = Ze if Pe == 100 else Ze + V
        PPe[k] = (PV / Q) * 100
        if PPe[k] >= 100:
            PPe[k] = 100
            PX3[k] = 0
        else:
            PX3[k] = 0.897 * X3 + (Z[k] / 3)
        PX1, PX2, PX3, X, BT = _compute_X(Z, k, PPe, X1, X2, PX1, PX2, PX3, X, BT)
    return PV, PPe, PX1, PX2, PX3, X, BT


def _wet_spell_abatement(k, Z, V, Pe, PPe, PX1, PX2, PX3, X1, X2, X3, X, BT):
    Ud = Z[k] - 0.15
    PV = Ud + min(V, 0)
    if PV >= 0:
        PV, PX1, PX2, PX3, PPe, X, BT = _between_0s(k, Z, X3, PX1, PX2, PX3, PPe, BT, X)
    else:
        Ze = -2.691 * X3 + 1.5
        Q = Ze if Pe == 100 else Ze + V
        PPe[k] = (PV / Q) * 100
        if PPe[k] >= 100:
            PPe[k] = 100
            PX3[k] = 0
        else:
            PX3[k] = 0.897 * X3 + (Z[k] / 3)
        PX1, PX2, PX3, X, BT = _compute_X(Z, k, PPe, X1, X2, PX1, PX2, PX3, X, BT)
    return PV, PPe, PX1, PX2, PX3, X, BT


def _assign_X(k, n_months, BT, PX1, PX2, PX3, X):
    if k > 0:
        if (PX3[k - 1] == 0) and (BT[k - 1] == 0):
            prev_nz = _find_previous_nonzero(BT, k)
            _assign_X_backtracking(X, BT, PX1, PX2, k, prev_nz)
    if (k == (n_months - 1)) and (PX3[k] == 0) and (X[k] == 0):
        if abs(PX1[k]) > abs(PX2[k]):
            X[k] = PX1[k]
        else:
            X[k] = PX2[k]


def _pdsi_from_zindex(Z):
    n = Z.shape[0]
    V = 0.0
    Pe = 0.0
    X1 = 0.0
    X2 = 0.0
    X3 = 0.0

    BT = np.zeros(n, dtype=np.int8)
    PX1 = np.zeros(n)
    PX2 = np.zeros(n)
    PX3 = np.zeros(n)
    PPe = np.zeros(n)
    X = np.zeros(n)
    PMDI = np.zeros(n)

    for k in range(n):
        if (Pe == 100) or (Pe == 0):
            if abs(X3) <= 0.5:
                PV = 0
                PPe[k] = 0
                PX3[k] = 0
                PX1, PX2, PX3, X, BT = _compute_X(Z, k, PPe, X1, X2, PX1, PX2, PX3, X, BT)
            elif X3 > 0.5:
                if Z[k] >= 0.15:
                    PV, PX1, PX2, PX3, PPe, X, BT = \
                        _between_0s(k, Z, X3, PX1, PX2, PX3, PPe, BT, X)
                else:
                    PV, PPe, PX1, PX2, PX3, X, BT = \
                        _wet_spell_abatement(k, Z, V, Pe, PPe, PX1, PX2, PX3, X1, X2, X3, X, BT)
            elif X3 < -0.5:
                if Z[k] <= -0.15:
                    PV, PX1, PX2, PX3, PPe, X, BT = \
                        _between_0s(k, Z, X3, PX1, PX2, PX3, PPe, BT, X)
                else:
                    PV, PPe, PX1, PX2, PX3, X, BT = \
                        _dry_spell_abatement(k, Z, V, Pe, PPe, PX1, PX2, PX3, X1, X2, X3, X, BT)
        else:
            if X3 > 0:
                PV, PPe, PX1, PX2, PX3, X, BT = \
                    _wet_spell_abatement(k, Z, V, Pe, PPe, PX1, PX2, PX3, X1, X2, X3, X, BT)
            else:
                PV, PPe, PX1, PX2, PX3, X, BT = \
                    _dry_spell_abatement(k, Z, V, Pe, PPe, PX1, PX2, PX3, X1, X2, X3, X, BT)

        PMDI[k] = _pmdi(Pe, X1, X2, X3)
        V = PV
        Pe = PPe[k]
        X1 = PX1[k]
        X2 = PX2[k]
        X3 = PX3[k]
        PMDI[k] = _pmdi(Pe, X1, X2, X3)
        _assign_X(k, n, BT, PX1, PX2, PX3, X)

    PDSI = X
    PHDI = np.where(PX3 == 0, X, PX3)
    return PDSI, PHDI, PMDI


# ===========================================================================
# Self-calibration (Wells et al., 2004)
# ===========================================================================

def _pdsi_at_percentile(pdsi_values, percentile):
    pdsi_sorted = sorted(pdsi_values)
    idx = int(len(pdsi_values) * percentile)
    idx = min(idx, len(pdsi_sorted) - 1)
    return pdsi_sorted[idx]


def _highest_reasonable_value(summed_values):
    reasonable_pct_idx = int(len(summed_values) * 0.98)
    sv = sorted(summed_values)
    sum_at_pct = sv[min(reasonable_pct_idx, len(sv) - 1)]
    highest = 0.0
    for val in reversed(sv):
        if val > 0:
            if (val / sum_at_pct) < 1.25:
                if val > highest:
                    highest = val
    return highest


def _z_sum(interval, wet_or_dry, sczindex_values, periods_per_year,
           cal_start_year, cal_end_year, input_start_year):
    z_temp = collections.deque()
    for v in sczindex_values:
        if not np.isnan(v):
            z_temp.append(v)

    cal_initial_idx = (cal_start_year - input_start_year) * periods_per_year
    i = 0
    while (i < cal_initial_idx) and z_temp:
        z_temp.pop()
        i += 1

    remaining = (cal_end_year - cal_start_year + 1) * periods_per_year
    values_to_sum = collections.deque()
    sum_value = 0.0
    for i in range(interval):
        if z_temp:
            z = z_temp.pop()
            remaining -= 1
            sum_value += z
            values_to_sum.appendleft(z)

    if wet_or_dry == "WET":
        if values_to_sum:
            largest_sum = _highest_reasonable_value(list(values_to_sum))
        else:
            largest_sum = 0.0
    else:
        sign = -1
        largest_sum = sum_value
        while z_temp and (remaining > 0):
            z = z_temp.pop()
            remaining -= 1
            sum_value -= values_to_sum.pop()
            sum_value += z
            values_to_sum.append(z)
            if (sign * sum_value) > (sign * largest_sum):
                largest_sum = sum_value

    return largest_sum


def _least_squares(x, y, n, wet_or_dry):
    correlation = 0.0
    c_tol = 0.85
    max_diff = 0.0
    max_i = 0
    max_value = 0.0

    sumX = sumY = sumX2 = sumY2 = sumXY = 0.0
    for i in range(n):
        sumX += x[i]
        sumY += y[i]
        sumX2 += x[i] * x[i]
        sumY2 += y[i] * y[i]
        sumXY += x[i] * y[i]

    SSX = sumX2 - (sumX * sumX) / n
    SSY = sumY2 - (sumY * sumY) / n
    SSXY = sumXY - (sumX * sumY) / n
    if (SSX > 0) and (SSY > 0):
        correlation = SSXY / (math.sqrt(SSX) * math.sqrt(SSY))

    i = n - 1
    sign = 1 if wet_or_dry == "WET" else -1

    while ((sign * correlation) < c_tol) and (i > 3):
        this_x = x[i]
        this_y = y[i]
        sumX -= this_x
        sumY -= this_y
        sumX2 -= this_x * this_x
        sumY2 -= this_y * this_y
        sumXY -= this_x * this_y
        SSX = sumX2 - (sumX * sumX) / i
        SSY = sumY2 - (sumY * sumY) / i
        SSXY = sumXY - (sumX * sumY) / i
        if (SSX > 0) and (SSY > 0):
            correlation = SSXY / (math.sqrt(SSX) * math.sqrt(SSY))
        i -= 1

    slope = SSXY / SSX if SSX != 0 else 0.0
    for j in range(i + 1):
        if (sign * (y[j] - slope * x[j])) > (sign * max_diff):
            max_diff = y[j] - slope * x[j]
            max_i = j
            max_value = y[j]

    intercept = max_value - slope * x[max_i]
    return slope, intercept


def _duration_factors(zindex_values, cal_start_year, cal_end_year,
                      data_start_year, wet_or_dry):
    month_scales = [3, 6, 9, 12, 18, 24, 30, 36, 42, 48]
    z_sums = np.zeros(len(month_scales))
    for i, scale in enumerate(month_scales):
        z_sums[i] = _z_sum(scale, wet_or_dry, zindex_values, 12,
                           cal_start_year, cal_end_year, data_start_year)
    slope, intercept = _least_squares(month_scales, z_sums,
                                      len(month_scales), wet_or_dry)
    pdsi_limit = _PDSI_MAX if wet_or_dry == "WET" else _PDSI_MIN
    slope = slope / pdsi_limit
    intercept = intercept / pdsi_limit
    return slope, intercept


# ===========================================================================
# Self-calibrated PDSI (scPDSI state machine)
# ===========================================================================

def _backtrack_self_calibrated(pdsi_values, wet_deque, dry_deque,
                               tolerance, new_X, month_index):
    num1 = new_X
    while wet_deque and dry_deque:
        if num1 > 0:
            num1 = wet_deque.popleft()
            num2 = dry_deque.popleft()
        else:
            num1 = dry_deque.popleft()
            num2 = wet_deque.popleft()
        if (-1.0 * tolerance) <= num1 <= tolerance:
            num1 = num2
        pdsi_values[month_index] = num1


def _choose_X(pdsi_values, established, wet_idx, dry_idx,
              sczindex, wet_deque, dry_deque,
              wet_M, wet_B, dry_M, dry_B,
              new_X3, period, prev_key, tolerance=0.0):
    prev_wet_X1 = 0
    prev_dry_X2 = 0
    if (prev_key >= 0) and not np.isnan(established[prev_key]):
        prev_wet_X1 = wet_idx[prev_key]
        prev_dry_X2 = dry_idx[prev_key]

    wetc = 1 - (wet_M / (wet_M + wet_B))
    dryc = 1 - (dry_M / (dry_M + dry_B))
    z = sczindex[period]

    new_X1 = wetc * prev_wet_X1 + z / (wet_M + wet_B)
    if new_X1 < 0:
        new_X1 = 0.0
    new_X2 = dryc * prev_dry_X2 + z / (dry_M + dry_B)
    if new_X2 > 0:
        new_X2 = 0.0

    if (new_X1 >= 0.5) and (new_X3 == 0):
        _backtrack_self_calibrated(pdsi_values, wet_deque, dry_deque,
                                   tolerance, new_X1, period)
        new_X = new_X1
        new_X3 = new_X1
        new_X1 = 0.0
    elif (new_X2 <= -0.5) and (new_X3 == 0):
        _backtrack_self_calibrated(pdsi_values, wet_deque, dry_deque,
                                   tolerance, new_X2, period)
        new_X = new_X2
        new_X3 = new_X2
        new_X2 = 0.0
    elif new_X3 == 0:
        if new_X1 == 0:
            _backtrack_self_calibrated(pdsi_values, wet_deque, dry_deque,
                                       tolerance, new_X2, period)
            new_X = new_X2
        elif new_X2 == 0:
            _backtrack_self_calibrated(pdsi_values, wet_deque, dry_deque,
                                       tolerance, new_X1, period)
            new_X = new_X1
        else:
            wet_deque.appendleft(new_X1)
            dry_deque.appendleft(new_X2)
            new_X = new_X3
    else:
        wet_deque.appendleft(new_X1)
        dry_deque.appendleft(new_X2)
        new_X = new_X3

    return new_X, new_X1, new_X2, new_X3


def _compute_scpdsi_inner(established, sczindex, scpdsi_values, pdsi_values,
                          wet_idx, dry_idx,
                          wet_M, wet_B, dry_M, dry_B,
                          calibration_complete, tolerance=0.0):
    wet_deque = collections.deque()
    dry_deque = collections.deque()
    V = 0.0
    prev_key = -1

    for period in range(established.size):
        prev_X3 = 0
        if (prev_key >= 0) and not np.isnan(established[prev_key]):
            prev_X3 = established[prev_key]

        m = wet_M if prev_X3 >= 0 else dry_M
        b = wet_B if prev_X3 >= 0 else dry_B

        if not np.isnan(sczindex[period]) and ((m + b) != 0):
            c = 1 - (m / (m + b))
            wd = 1 if prev_X3 >= 0 else -1

            if prev_X3 == 0:
                new_X3 = 0
                new_V = 0
                new_X, new_X1, new_X2, new_X3 = _choose_X(
                    pdsi_values, established, wet_idx, dry_idx,
                    sczindex, wet_deque, dry_deque,
                    wet_M, wet_B, dry_M, dry_B,
                    new_X3, period, prev_key)
            else:
                new_X3 = c * prev_X3 + sczindex[period] / (m + b)
                ZE = (m + b) * (wd * 0.5 - c * prev_X3)
                Q = ZE + V
                new_V = (sczindex[period] - wd * (m * 0.5)
                         + wd * min(wd * V + tolerance, 0))

                if (wd * new_V) > 0:
                    new_V = 0
                    new_X1 = 0
                    new_X2 = 0
                    new_X = new_X3
                    wet_deque.clear()
                    dry_deque.clear()
                else:
                    new_prob = (new_V / Q) * 100
                    if new_prob >= (100 - tolerance):
                        new_X3 = 0
                        new_V = 0
                    new_X, new_X1, new_X2, new_X3 = _choose_X(
                        pdsi_values, established, wet_idx, dry_idx,
                        sczindex, wet_deque, dry_deque,
                        wet_M, wet_B, dry_M, dry_B,
                        new_X3, period, prev_key)

            wet_idx[period] = new_X1
            dry_idx[period] = new_X2
            established[period] = new_X3

            if calibration_complete:
                scpdsi_values[period] = new_X
            else:
                pdsi_values[period] = new_X

            V = new_V
        else:
            pdsi_values[period] = np.nan
            wet_idx[period] = np.nan
            dry_idx[period] = np.nan
            established[period] = np.nan
            if calibration_complete:
                scpdsi_values[period] = np.nan
            else:
                pdsi_values[period] = np.nan

        prev_key = period

    return pdsi_values, scpdsi_values, wet_idx, dry_idx, established


def _self_calibrate(pdsi_values, sczindex_values,
                    cal_start_year, cal_end_year, input_start_year):
    dry_extreme = _pdsi_at_percentile(pdsi_values, 0.02)
    dry_ratio = _PDSI_MIN / dry_extreme if dry_extreme != 0.0 else 1.0
    wet_extreme = _pdsi_at_percentile(pdsi_values, 0.98)
    wet_ratio = _PDSI_MAX / wet_extreme if wet_extreme != 0.0 else 1.0

    for i in range(len(sczindex_values)):
        if not np.isnan(sczindex_values[i]):
            factor = wet_ratio if sczindex_values[i] >= 0 else dry_ratio
            sczindex_values[i] *= factor

    n = pdsi_values.shape[0]
    established = np.full(n, np.nan)
    scpdsi_vals = np.full(n, np.nan)
    wet_idx = np.full(n, np.nan)
    dry_idx = np.full(n, np.nan)

    wet_m, wet_b = _duration_factors(sczindex_values, cal_start_year,
                                      cal_end_year, input_start_year, "WET")
    dry_m, dry_b = _duration_factors(sczindex_values, cal_start_year,
                                      cal_end_year, input_start_year, "DRY")

    pdsi_values, scpdsi_vals, wet_idx, dry_idx, established = \
        _compute_scpdsi_inner(established, sczindex_values, scpdsi_vals,
                              pdsi_values, wet_idx, dry_idx,
                              wet_m, wet_b, dry_m, dry_b, False)

    return sczindex_values, pdsi_values, scpdsi_vals


# ===========================================================================
# Public API: scPDSI
# ===========================================================================

def scpdsi(precip_time_series, pet_time_series, awc,
           data_start_year, calibration_start_year, calibration_end_year,
           evaporation="palmer", e2=None, u=9 * MM_TO_INCHES):
    """
    Compute scPDSI and related indices. All inputs in **inches**.

    ``evaporation``, ``e2`` [inches per month] and ``u`` [inches]: surface-layer
    evaporation scheme of the water balance, see :func:`_water_balance`.

    :param precip_time_series: 1-D monthly precipitation [inches]
    :param pet_time_series: 1-D monthly PET [inches]
    :param awc: available water capacity [inches]
    :param data_start_year: first year of input data
    :param calibration_start_year: start of calibration period
    :param calibration_end_year: end of calibration period
    :return: (scpdsi, pdsi, phdi, pmdi, zindex) -- five 1-D numpy arrays
    """
    precip_time_series = np.asarray(precip_time_series, dtype=np.float64)
    pet_time_series = np.asarray(pet_time_series, dtype=np.float64)

    if np.all(np.isnan(precip_time_series)):
        empty = precip_time_series.copy()
        return empty, empty, empty, empty, empty

    if precip_time_series.size != pet_time_series.size:
        raise ValueError("Precipitation and PET arrays must have the same size")

    if isinstance(awc, np.ndarray) and awc.size >= 1:
        awc = float(awc.flat[0])

    ET, PR, R, RO, PRO, L, PL = _water_balance(awc, pet_time_series, precip_time_series,
                                                evaporation, e2, u)

    original_length = precip_time_series.size
    pad_months = (12 - (precip_time_series.size % 12)) % 12
    if pad_months > 0:
        pad = lambda a: np.pad(a, (0, pad_months), constant_values=np.nan)
        precip_time_series = pad(precip_time_series)
        pet_time_series = pad(pet_time_series)
        ET = pad(ET)
        PR = pad(PR)
        R = pad(R)
        RO = pad(RO)
        PRO = pad(PRO)
        L = pad(L)
        PL = pad(PL)

    zindex = _z_index(precip_time_series, pet_time_series,
                      ET, PR, R, RO, PRO, L, PL,
                      data_start_year, calibration_start_year, calibration_end_year)

    if pad_months > 0:
        zindex = zindex[:original_length]

    pdsi, phdi, pmdi = _pdsi_from_zindex(zindex)
    final_pdsi = np.array(pdsi)

    zindex_adj, pdsi_sc, sc_pdsi_vals = _self_calibrate(
        pdsi, zindex, calibration_start_year,
        calibration_end_year, data_start_year)

    sc_pdsi_final, phdi, pmdi = _pdsi_from_zindex(zindex_adj)

    return sc_pdsi_final, final_pdsi, phdi, pmdi, zindex_adj


def scpdsi_from_mm(precip_mm, pet_mm, awc_mm,
                   data_start_year, calibration_start_year, calibration_end_year,
                   evaporation="palmer", e2_mm=None, u_mm=9.0):
    """Convenience wrapper: compute scPDSI from data in millimeters
    (``e2_mm``: stage-2 evaporation [mm per month], ``u_mm``: stage-1 capacity [mm])."""
    return scpdsi(
        np.asarray(precip_mm) * MM_TO_INCHES,
        np.asarray(pet_mm) * MM_TO_INCHES,
        awc_mm * MM_TO_INCHES,
        data_start_year,
        calibration_start_year,
        calibration_end_year,
        evaporation,
        None if e2_mm is None else np.asarray(e2_mm, dtype=np.float64) * MM_TO_INCHES,
        u_mm * MM_TO_INCHES,
    )


def _monthly_e2(e2, index):
    """Stage-2 rate [mm/d, number or Series] -> mm per month on ``index`` (month starts)."""
    import pandas as pd
    if e2 is None:
        return None
    if isinstance(e2, pd.Series):
        months = index.to_period("M")
        e2 = e2.groupby(e2.index.to_period("M")).mean().reindex(months)
        e2 = e2.fillna(e2.groupby(months.month).transform("mean")).to_numpy()
    return np.asarray(e2, dtype=np.float64) * index.days_in_month.to_numpy()


def _bridge_gaps(p):
    """Monthly precipitation with gaps set to the calendar month's mean, and the mask of the gaps.

    The soil-water state needs a value in every month. A zero would invent a drought; the mean says
    "nothing unusual". The caller sets its results for the gap months to NaN.
    """
    import warnings
    gap = p.isna()
    if gap.any():
        warnings.warn(f"{int(gap.sum())} month(s) without precipitation: taken as average for the soil-water state, "
                      "NaN in the result. The following months (up to about a year) are less certain.", stacklevel=3)
    return p.fillna(p.groupby(p.index.month).transform("mean")), gap


def compute_scpdsi(prcp, pet, awc_mm=100, freq='MS',
                   calibration_start_year=None,
                   calibration_end_year=None,
                   evaporation="palmer", e2=None, u_mm=9.0):
    """
    Compute scPDSI from precipitation and PET pandas Series or DataFrame.

    Supports ensemble computation: if pet is a DataFrame, each column is
    treated as a separate ET method and scPDSI is computed for each,
    returning ensemble statistics.

    :param prcp: pandas Series of precipitation [mm] with DatetimeIndex.
    :param pet: pandas Series or DataFrame of PET/ETo [mm].
        Series -> single scPDSI computation.
        DataFrame -> one scPDSI per column + ensemble statistics.
    :param awc_mm: Available water capacity [mm]. Default 100.
    :param freq: Resampling frequency. Default 'MS'.
    :param calibration_start_year: Start of calibration. Default: auto.
    :param calibration_end_year: End of calibration. Default: auto.
    :param evaporation: 'palmer' (default) or 'two_stage' surface-layer
        evaporation, see :func:`palmer_water_balance`.
    :param e2: stage-2 evaporation rate [mm/d] for 'two_stage': a number or a
        daily/monthly Series, e.g. ``etkit.partition.shokri_or(tmean, rh)``.
    :param u_mm: stage-1 capacity [mm]. Default 9 (Ritchie 1972).
    Months without precipitation are NaN in the result (see :func:`palmer_water_balance`).

    .. warning:: The duration factors are Palmer's fixed ones (0.897, 1/3). Only the Z-index is rescaled so
       that the 2nd and 98th percentiles come to -4 and +4. Wells et al. (2004) also calibrate the
       duration factors, so this is not the full scPDSI.

    :return: pandas DataFrame.
        Single method: columns scpdsi, pdsi, phdi, pmdi, zindex
        Ensemble: columns scpdsi_<method>, pdsi_<method>, ... for each,
            plus scpdsi_mean, scpdsi_std, scpdsi_min, scpdsi_max
    """
    _check_monthly_totals(prcp=prcp, pet=pet)
    import pandas as pd

    prcp = pd.Series(prcp, dtype=float).copy()

    # Check if pet is a DataFrame (ensemble mode)
    if isinstance(pet, pd.DataFrame):
        return _compute_scpdsi_ensemble(prcp, pet, awc_mm, freq,
                                        calibration_start_year,
                                        calibration_end_year,
                                        evaporation, e2, u_mm)

    # Single-method mode (backward compatible)
    pet = pd.Series(pet, dtype=float).copy()

    prcp_m = prcp.resample(freq).sum()
    pet_m = pet.resample(freq).sum()

    prcp_count = prcp.resample(freq).count()
    pet_count = pet.resample(freq).count()
    prcp_m[prcp_count == 0] = np.nan
    pet_m[pet_count == 0] = np.nan

    first_jan = prcp_m.index[prcp_m.index.month == 1]
    last_dec = prcp_m.index[prcp_m.index.month == 12]
    if len(first_jan) == 0 or len(last_dec) == 0:
        raise ValueError("Need at least one full calendar year of data")
    start = first_jan[0]
    # keep the months after the last December, calibrate on complete years only
    prcp_m = prcp_m[start:].reindex(pd.date_range(start, prcp_m.index[-1], freq="MS"))
    pet_m = pet_m.reindex(prcp_m.index)

    prcp_m, gap = _bridge_gaps(prcp_m)
    pet_m = pet_m.fillna(pet_m.groupby(pet_m.index.month).transform('mean'))

    data_start_year = start.year
    data_end_year = last_dec[-1].year
    if calibration_start_year is None:
        calibration_start_year = data_start_year
    if calibration_end_year is None:
        calibration_end_year = data_end_year

    sc, pdsi_v, phdi, pmdi, zindex = scpdsi_from_mm(
        prcp_m.values, pet_m.values, awc_mm,
        data_start_year, calibration_start_year, calibration_end_year,
        evaporation, _monthly_e2(e2, prcp_m.index), u_mm
    )

    return pd.DataFrame({
        'scpdsi': sc, 'pdsi': pdsi_v, 'phdi': phdi,
        'pmdi': pmdi, 'zindex': zindex
    }, index=prcp_m.index).mask(gap)


def _compute_scpdsi_ensemble(prcp, pet_df, awc_mm, freq,
                             calibration_start_year, calibration_end_year,
                             evaporation="palmer", e2=None, u_mm=9.0):
    """Compute scPDSI for each ET column in pet_df and return ensemble."""
    import pandas as pd

    frames = {}
    for col in pet_df.columns:
        result = compute_scpdsi(prcp, pet_df[col], awc_mm=awc_mm, freq=freq,
                                calibration_start_year=calibration_start_year,
                                calibration_end_year=calibration_end_year,
                                evaporation=evaporation, e2=e2, u_mm=u_mm)
        # Extract short suffix from column name
        suffix = col.replace('ETo_', '').replace('ETo', '')
        if not suffix:
            suffix = col
        renamed = result.rename(columns={c: f"{c}_{suffix}" for c in result.columns})
        frames[suffix] = renamed

    combined = pd.concat(frames.values(), axis=1)

    # Ensemble statistics across scpdsi columns
    sc_cols = [c for c in combined.columns if c.startswith('scpdsi_')]
    if len(sc_cols) > 1:
        combined['scpdsi_mean'] = combined[sc_cols].mean(axis=1)
        combined['scpdsi_std'] = combined[sc_cols].std(axis=1)
        combined['scpdsi_min'] = combined[sc_cols].min(axis=1)
        combined['scpdsi_max'] = combined[sc_cols].max(axis=1)

    return combined


# ===========================================================================
# SPI / SPEI  (Standardized Precipitation Index & Standardized
#              Precipitation-Evapotranspiration Index)
# ===========================================================================
# Self-contained reimplementation of the algorithms found in the
# ``climate_indices`` package (McKee et al. 1993; Vicente-Serrano et al. 2010)
# without requiring numba or the climate_indices dependency.
#
# Only ``scipy.stats`` is needed (gamma, pearson3, norm distributions).
# ===========================================================================


_SPI_VALID_MIN = -3.09
_SPI_VALID_MAX = 3.09


# ---------------------------------------------------------------------------
# Helper: sliding-sum at a given time-scale
# ---------------------------------------------------------------------------

def _sum_to_scale(values, scale):
    """Compute a sliding sum over *scale* consecutive elements.

    The first ``(scale - 1)`` elements are set to NaN because a full
    window is not yet available.  Mirrors ``climate_indices.compute.sum_to_scale``.

    Parameters
    ----------
    values : 1-D array-like
    scale  : int  (e.g. 3 for SPI-3)

    Returns
    -------
    numpy.ndarray of same length as *values*.
    """
    values = np.asarray(values, dtype=float)
    if scale == 1:
        return values.copy()
    sliding = np.convolve(values, np.ones(scale), mode='valid')
    return np.concatenate([np.full(scale - 1, np.nan), sliding])


# ---------------------------------------------------------------------------
# Helper: sample L-moments estimation  (Hosking 1996)
# ---------------------------------------------------------------------------

def _estimate_lmoments(values):
    """Estimate the first three sample L-moments.

    Reimplementation of ``climate_indices.lmoments._estimate_lmoments``.

    Parameters
    ----------
    values : 1-D array of floats (NaNs are stripped internally)

    Returns
    -------
    numpy.ndarray of shape (3,) — [lambda-1, lambda-2, tau-3]

    Raises
    ------
    ValueError
        If fewer than 4 non-NaN values are available.
    """
    vals = np.sort(values[~np.isnan(values)])
    n = len(vals)
    if n < 4:
        raise ValueError("Need >= 4 non-NaN values for L-moments estimation")

    sums = np.zeros(3)
    for i in range(1, n + 1):
        z = float(i)
        term = vals[i - 1]
        sums[0] += term
        for j in range(1, 3):
            z -= 1.0
            term *= z
            sums[j] += term

    y = float(n)
    z = float(n)
    sums[0] /= z
    for j in range(1, 3):
        y -= 1.0
        z *= y
        sums[j] /= z

    k = 3
    p0 = -1.0
    for _ in range(2):
        ak = float(k)
        p0 = -p0
        p = p0
        temp = p * sums[0]
        for i in range(1, k):
            ai = float(i)
            p = -p * (ak + ai - 1.0) * (ak - ai) / (ai * ai)
            temp += p * sums[i]
        sums[k - 1] = temp
        k -= 1

    lmom = np.zeros(3)
    if sums[1] != 0:
        lmom[0] = sums[0]
        lmom[1] = sums[1]
        lmom[2] = sums[2] / sums[1]
    return lmom


# ---------------------------------------------------------------------------
# Helper: Pearson Type III parameters from L-moments
# ---------------------------------------------------------------------------

def _pearson3_params_from_lmoments(lmom):
    """Estimate Pearson Type III (loc, scale, skew) from L-moments.

    Reimplementation of ``climate_indices.lmoments._estimate_pearson3_parameters``.

    Parameters
    ----------
    lmom : array-like of length 3 — [lambda-1, lambda-2, tau-3]

    Returns
    -------
    (loc, scale, skew) tuple of floats
    """
    c1, c2, c3 = 0.2906, 0.1882, 0.0442
    d1, d2, d3 = 0.36067, -0.59567, 0.25361
    d4, d5, d6 = -2.78861, 2.56096, -0.77045

    t3 = abs(lmom[2])

    if lmom[1] <= 0 or t3 >= 1.0:
        raise ValueError("Invalid L-moments for Pearson III fitting")

    loc = lmom[0]

    if t3 <= 1e-6:
        scale = lmom[1] * sqrt(pi)
        skew = 0.0
    else:
        if t3 < 1.0 / 3.0:
            t = pi * 3.0 * t3 * t3
            alpha = (1.0 + c1 * t) / (t * (1.0 + t * (c2 + t * c3)))
        else:
            t = 1.0 - t3
            alpha = t * (d1 + t * (d2 + t * d3)) / (1.0 + t * (d4 + t * (d5 + t * d6)))

        alpha_root = sqrt(alpha)
        beta = sqrt(pi) * lmom[1] * exp(lgamma(alpha) - lgamma(alpha + 0.5))
        scale = beta * alpha_root
        skew = -2.0 / alpha_root if lmom[2] < 0 else 2.0 / alpha_root

    return loc, scale, skew


# ---------------------------------------------------------------------------
# Core: per-calendar-month gamma parameter fitting
# ---------------------------------------------------------------------------

def _fit_gamma(values_2d, data_start_year, cal_start, cal_end):
    """Fit gamma distribution parameters (alpha, beta) per calendar month.

    Parameters
    ----------
    values_2d      : ndarray of shape (years, 12)
    data_start_year: int
    cal_start, cal_end : int — calibration period (inclusive)

    Returns
    -------
    (alphas, betas) each of shape (12,)
    """
    data_end_year = data_start_year + values_2d.shape[0]
    if cal_start < data_start_year or cal_end > data_end_year:
        cal_start = data_start_year
        cal_end = data_end_year

    i0 = cal_start - data_start_year
    i1 = (cal_end - data_start_year) + 1
    cal = values_2d[i0:i1, :].copy()
    cal[cal == 0] = np.nan

    means = np.nanmean(cal, axis=0)
    log_means = np.log(means)
    mean_logs = np.nanmean(np.log(cal), axis=0)
    a = log_means - mean_logs
    alphas = (1.0 + np.sqrt(1.0 + 4.0 * a / 3.0)) / (4.0 * a)
    betas = means / alphas
    return alphas, betas


# ---------------------------------------------------------------------------
# Core: per-calendar-month Pearson III parameter fitting via L-moments
# ---------------------------------------------------------------------------

def _fit_pearson(values_2d, data_start_year, cal_start, cal_end):
    """Fit Pearson Type III parameters per calendar month via L-moments.

    Parameters
    ----------
    values_2d      : ndarray of shape (years, 12)
    data_start_year: int
    cal_start, cal_end : int — calibration period (inclusive)

    Returns
    -------
    (prob_zero, locs, scales, skews) each of shape (12,)
    """
    data_end_year = data_start_year + values_2d.shape[0]
    if cal_start < data_start_year or cal_end > data_end_year:
        cal_start = data_start_year
        cal_end = data_end_year

    i0 = cal_start - data_start_year
    i1 = (cal_end - data_start_year) + 1
    cal = values_2d[i0:i1, :]

    prob_zero = np.zeros(12)
    locs = np.zeros(12)
    scales = np.zeros(12)
    skews = np.zeros(12)

    for m in range(12):
        col = cal[:, m]
        valid = col[~np.isnan(col)]
        n_valid = len(valid)
        n_zeros = np.sum(valid == 0)

        if (n_valid - n_zeros) < 4:
            continue

        if n_zeros > 0:
            prob_zero[m] = n_zeros / n_valid

        try:
            lmom = _estimate_lmoments(col)
            if lmom[1] <= 0 or abs(lmom[2]) >= 1.0:
                continue
            loc, scale, skew = _pearson3_params_from_lmoments(lmom)
            locs[m] = loc
            scales[m] = scale
            skews[m] = skew
        except ValueError:
            continue

    return prob_zero, locs, scales, skews


# ---------------------------------------------------------------------------
# Core: gamma CDF -> probability-of-zero adjustment -> normal PPF
# ---------------------------------------------------------------------------

def _transform_gamma(values_2d, data_start_year, cal_start, cal_end):
    """Transform values via gamma CDF to standard normal deviates.

    Parameters
    ----------
    values_2d      : ndarray of shape (years, 12)
    data_start_year: int
    cal_start, cal_end : int

    Returns
    -------
    ndarray of shape (years, 12) — normalised SPI/SPEI values
    """
    if np.all(np.isnan(values_2d)):
        return values_2d

    # probability of zero per month
    prob_zero = (values_2d == 0).sum(axis=0) / values_2d.shape[0]

    # replace zeros with NaN before fitting
    v = values_2d.copy()
    v[v == 0] = np.nan

    alphas, betas = _fit_gamma(v, data_start_year, cal_start, cal_end)

    gamma_cdf = scipy.stats.gamma.cdf(v, a=alphas, scale=betas)
    probs = prob_zero + (1.0 - prob_zero) * gamma_cdf
    probs = np.where(values_2d == 0, prob_zero, probs)   # a dry month is the driest case, not missing

    return scipy.stats.norm.ppf(probs)


# ---------------------------------------------------------------------------
# Core: Pearson III CDF -> probability-of-zero adjustment -> normal PPF
# ---------------------------------------------------------------------------

def _transform_pearson(values_2d, data_start_year, cal_start, cal_end):
    """Transform values via Pearson Type III CDF to standard normal deviates.

    Parameters
    ----------
    values_2d      : ndarray of shape (years, 12)
    data_start_year: int
    cal_start, cal_end : int

    Returns
    -------
    ndarray of shape (years, 12) — normalised SPI/SPEI values
    """
    if np.all(np.isnan(values_2d)):
        return values_2d

    prob_zero_arr, locs, scales, skews = _fit_pearson(
        values_2d, data_start_year, cal_start, cal_end,
    )

    result = np.full_like(values_2d, np.nan)

    for m in range(12):
        col = values_2d[:, m]
        if np.all(np.isnan(col)):
            continue
        sk, loc, sc = skews[m], locs[m], scales[m]
        pz = prob_zero_arr[m]
        if sc == 0 and loc == 0 and sk == 0:
            continue

        # Pearson III minimum/maximum possible value
        alpha = 4.0 / (sk * sk) if sk != 0 else np.inf
        min_possible = loc - (alpha * sc * sk) / 2.0 if sk != 0 else -np.inf

        cdf_vals = scipy.stats.pearson3.cdf(col, sk, loc, sc)

        # handle boundary cases
        if sk >= 0:
            cdf_vals[col <= min_possible] = 0.0005
        else:
            cdf_vals[col >= min_possible] = 0.9995

        # zero and trace handling
        zero_mask = (col < 0.0005) & (pz > 0)
        trace_mask = (col < 0.0005) & (pz <= 0)
        cdf_vals[zero_mask] = 0.0
        cdf_vals[trace_mask] = 0.0005

        probs = np.clip(pz + (1.0 - pz) * cdf_vals, 0.0, 1.0)
        result[:, m] = scipy.stats.norm.ppf(probs)

    return result


def _transform_loglogistic(values_2d, data_start_year, cal_start, cal_end):
    """Log-logistic fit per calendar month from unbiased L-moments (Beguería et al. 2014,
    10.1002/joc.3887), written as generalised logistic; returns standard-normal scores."""
    out = np.full(values_2d.shape, np.nan)
    for m in range(values_2d.shape[1]):
        l1, l2, t3 = _estimate_lmoments(values_2d[cal_start - data_start_year:cal_end - data_start_year + 1, m])
        k = -t3 if abs(t3) > 1e-6 else 1e-6
        alpha = l2 * math.sin(k * pi) / (k * pi)
        xi = l1 - alpha * (1 / k - pi / math.sin(k * pi))
        y = -np.log(np.maximum(1 - k * (values_2d[:, m] - xi) / alpha, 1e-300)) / k
        out[:, m] = scipy.stats.norm.ppf(scipy.special.expit(y))
    return out


# ---------------------------------------------------------------------------
# Public: low-level SPI on 1-D monthly arrays
# ---------------------------------------------------------------------------

def spi(precip, scale, data_start_year, cal_start, cal_end,
        distribution='gamma'):
    """Compute SPI (Standardized Precipitation Index).

    Parameters
    ----------
    precip           : 1-D array of monthly precipitation [mm].
                       Length must be a multiple of 12.
    scale            : int — accumulation window (e.g. 3 for SPI-3).
    data_start_year  : int — calendar year of the first value (January).
    cal_start, cal_end : int — calibration period (inclusive years).
    distribution     : 'gamma' (default) or 'pearson'.

    Returns
    -------
    1-D numpy.ndarray of SPI values clipped to [-3.09, 3.09].
    """
    precip = np.asarray(precip, dtype=float).ravel()
    original_length = len(precip)

    # clip negatives
    precip = np.clip(precip, 0.0, None)

    # sliding sum
    scaled = _sum_to_scale(precip, scale)

    # reshape to (years, 12)
    n = len(scaled)
    pad_needed = (12 - n % 12) % 12
    if pad_needed:
        scaled = np.concatenate([scaled, np.full(pad_needed, np.nan)])
    values_2d = scaled.reshape(-1, 12)

    if distribution == 'gamma':
        fitted = _transform_gamma(values_2d, data_start_year, cal_start, cal_end)
    elif distribution == 'pearson':
        fitted = _transform_pearson(values_2d, data_start_year, cal_start, cal_end)
    else:
        raise ValueError(f"Unsupported distribution: {distribution}")

    result = np.clip(fitted.ravel(), _SPI_VALID_MIN, _SPI_VALID_MAX)
    return result[:original_length]


# ---------------------------------------------------------------------------
# Public: low-level SPEI on 1-D monthly arrays
# ---------------------------------------------------------------------------

def spei(precip, pet, scale, data_start_year, cal_start, cal_end,
         distribution='pearson'):
    """Compute SPEI (Standardized Precipitation-Evapotranspiration Index).

    Parameters
    ----------
    precip           : 1-D array of monthly precipitation [mm].
    pet              : 1-D array of monthly PET [mm], same length.
    scale            : int — accumulation window.
    data_start_year  : int — calendar year of the first value (January).
    cal_start, cal_end : int — calibration period (inclusive years).
    distribution     : 'pearson' (default), 'gamma' or 'log-logistic'.

    Returns
    -------
    1-D numpy.ndarray of SPEI values clipped to [-3.09, 3.09].
    """
    precip = np.asarray(precip, dtype=float).ravel()
    pet = np.asarray(pet, dtype=float).ravel()
    if precip.size != pet.size:
        raise ValueError("precip and pet must have the same length")

    p_minus_pet = precip - pet
    original_length = len(p_minus_pet)

    # Offset so all values are positive, for both distributions, as in
    # climate_indices. Without it the Pearson III zero/trace handling (meant
    # for precipitation) maps every negative P - PET to the lowest class.
    # Fixed in ETkit; the course et_drought.py applied it to gamma only.
    p_minus_pet = p_minus_pet + 1000.0

    scaled = _sum_to_scale(p_minus_pet, scale)

    n = len(scaled)
    pad_needed = (12 - n % 12) % 12
    if pad_needed:
        scaled = np.concatenate([scaled, np.full(pad_needed, np.nan)])
    values_2d = scaled.reshape(-1, 12)

    if distribution == 'gamma':
        fitted = _transform_gamma(values_2d, data_start_year, cal_start, cal_end)
    elif distribution == 'pearson':
        fitted = _transform_pearson(values_2d, data_start_year, cal_start, cal_end)
    elif distribution == 'log-logistic':
        fitted = _transform_loglogistic(values_2d, data_start_year, cal_start, cal_end)
    else:
        raise ValueError(f"Unsupported distribution: {distribution}")

    result = np.clip(fitted.ravel(), _SPI_VALID_MIN, _SPI_VALID_MAX)
    return result[:original_length]


# ---------------------------------------------------------------------------
# Public: high-level pandas wrapper for SPI
# ---------------------------------------------------------------------------

def compute_spi(prcp, scale=3, distribution='gamma',
                calibration_start_year=None, calibration_end_year=None):
    """Compute SPI from a precipitation pandas Series.

    Parameters
    ----------
    prcp : pandas Series with DatetimeIndex — precipitation [mm].
           If daily, resampled to monthly totals internally.
    scale : int — accumulation months (default 3).
    distribution : 'gamma' (default) or 'pearson'.
    calibration_start_year, calibration_end_year : int or None.
        Defaults to the full record.

    Returns
    -------
    pandas Series of SPI values indexed by month.
    """
    _check_monthly_totals(prcp=prcp)
    import pandas as pd

    prcp = pd.Series(prcp, dtype=float).copy()

    # resample to monthly if needed
    freq = pd.infer_freq(prcp.index)
    if freq is None or not freq.startswith('M'):
        prcp_m = prcp.resample('MS').sum()
        prcp_count = prcp.resample('MS').count()
        prcp_m[prcp_count == 0] = np.nan
    else:
        prcp_m = prcp.copy()

    # trim to full calendar years
    first_jan = prcp_m.index[prcp_m.index.month == 1]
    last_dec = prcp_m.index[prcp_m.index.month == 12]
    if len(first_jan) == 0 or len(last_dec) == 0:
        raise ValueError("Need at least one full calendar year of data")
    start = first_jan[0]
    # keep the months after the last December: pad to a full year, calibrate on
    # complete years only, and cut the padding off again at the end
    end = prcp_m.index[-1]
    prcp_m = prcp_m[start:].reindex(pd.date_range(start, f"{end.year}-12-01", freq="MS"))

    data_start_year = start.year
    data_end_year = last_dec[-1].year
    if calibration_start_year is None:
        calibration_start_year = data_start_year
    if calibration_end_year is None:
        calibration_end_year = data_end_year

    result = spi(
        prcp_m.values, scale, data_start_year,
        calibration_start_year, calibration_end_year,
        distribution=distribution,
    )

    return pd.Series(result, index=prcp_m.index, name=f'SPI-{scale}').loc[:end]


# ---------------------------------------------------------------------------
# Public: high-level pandas wrapper for SPEI
# ---------------------------------------------------------------------------

def compute_spei(prcp, pet, scale=3, distribution='pearson',
                 calibration_start_year=None, calibration_end_year=None):
    """Compute SPEI from precipitation and PET pandas Series.

    Supports ensemble computation: if *pet* is a DataFrame (e.g. from
    ``compute_eto(..., method='all')``), computes SPEI for each column
    and adds ensemble statistics (mean, std, min, max).

    Parameters
    ----------
    prcp : pandas Series with DatetimeIndex — precipitation [mm].
    pet  : pandas Series or DataFrame of PET [mm].
    scale : int — accumulation months (default 3).
    distribution : 'pearson' (default), 'gamma' or 'log-logistic'.
    calibration_start_year, calibration_end_year : int or None.

    Returns
    -------
    pandas Series (single PET) or DataFrame (ensemble).
    """
    _check_monthly_totals(prcp=prcp, pet=pet)
    import pandas as pd

    prcp = pd.Series(prcp, dtype=float).copy()

    if isinstance(pet, pd.DataFrame):
        return _compute_spei_ensemble(prcp, pet, scale, distribution,
                                      calibration_start_year,
                                      calibration_end_year)

    pet = pd.Series(pet, dtype=float).copy()

    # resample to monthly if needed
    freq = pd.infer_freq(prcp.index)
    if freq is None or not freq.startswith('M'):
        prcp_m = prcp.resample('MS').sum()
        pet_m = pet.resample('MS').sum()
        prcp_count = prcp.resample('MS').count()
        pet_count = pet.resample('MS').count()
        prcp_m[prcp_count == 0] = np.nan
        pet_m[pet_count == 0] = np.nan
    else:
        prcp_m = prcp.copy()
        pet_m = pet.copy()

    # trim to full calendar years
    first_jan = prcp_m.index[prcp_m.index.month == 1]
    last_dec = prcp_m.index[prcp_m.index.month == 12]
    if len(first_jan) == 0 or len(last_dec) == 0:
        raise ValueError("Need at least one full calendar year of data")
    start = first_jan[0]
    # keep the months after the last December: pad to a full year, calibrate on
    # complete years only, and cut the padding off again at the end
    end = prcp_m.index[-1]
    prcp_m = prcp_m[start:].reindex(pd.date_range(start, f"{end.year}-12-01", freq="MS"))
    pet_m = pet_m.reindex(prcp_m.index)
    pet_m = pet_m.fillna(pet_m.groupby(pet_m.index.month).transform('mean'))

    data_start_year = start.year
    data_end_year = last_dec[-1].year
    if calibration_start_year is None:
        calibration_start_year = data_start_year
    if calibration_end_year is None:
        calibration_end_year = data_end_year

    result = spei(
        prcp_m.values, pet_m.values, scale, data_start_year,
        calibration_start_year, calibration_end_year,
        distribution=distribution,
    )

    return pd.Series(result, index=prcp_m.index, name=f'SPEI-{scale}').loc[:end]


def _compute_spei_ensemble(prcp, pet_df, scale, distribution,
                            calibration_start_year, calibration_end_year):
    """Compute SPEI for each ET column in *pet_df* and return ensemble."""
    import pandas as pd

    frames = {}
    for col in pet_df.columns:
        result = compute_spei(prcp, pet_df[col], scale=scale,
                              distribution=distribution,
                              calibration_start_year=calibration_start_year,
                              calibration_end_year=calibration_end_year)
        suffix = col.replace('ETo_', '').replace('ETo', '')
        if not suffix:
            suffix = col
        frames[suffix] = result.rename(f'spei_{suffix}')

    combined = pd.concat(frames.values(), axis=1)

    spei_cols = [c for c in combined.columns if c.startswith('spei_')]
    if len(spei_cols) > 1:
        combined['spei_mean'] = combined[spei_cols].mean(axis=1)
        combined['spei_std'] = combined[spei_cols].std(axis=1)
        combined['spei_min'] = combined[spei_cols].min(axis=1)
        combined['spei_max'] = combined[spei_cols].max(axis=1)

    return combined


def palmer_water_balance(prcp, pet, awc_mm=100, evaporation="palmer", e2=None, u_mm=9.0):
    """The monthly two-layer water balance inside PDSI/scPDSI, in mm.

    Palmer (1965) as in :func:`compute_scpdsi`: a surface layer of 1 inch
    (25.4 mm) and an underlying layer holding the rest of ``awc_mm``; the
    surface layer loses water at the potential rate, the lower layer in
    proportion to its relative storage. Daily input is summed to calendar
    months.

    Returns a DataFrame [mm per month]: precip, pet, aet (Palmer's actual ET),
    recharge, runoff, loss, and storage (soil water at the start of the month,
    0 … awc_mm). Months without precipitation count as average for the state and are NaN in the
    result. Palmer's AET can be compared with any ETkit AET method, and
    the storage with observed soil moisture.

    ``evaporation="two_stage"`` limits the surface layer after its top
    ``u_mm`` [mm] (stage 1, default 9 mm, Ritchie 1972) to the stage-2 rate
    ``e2`` [mm/d, number or daily/monthly Series], e.g.
    ``etkit.partition.shokri_or(tmean, rh)`` (Shokri & Or 2011). The lower
    layer is unchanged. Monthly integration: see ``_water_balance``.
    """
    _check_monthly_totals(prcp=prcp, pet=pet)
    import pandas as pd
    p, e = pd.Series(prcp, dtype=float), pd.Series(pet, dtype=float)
    freq = pd.infer_freq(p.index[:5]) if len(p) > 4 else None
    if not (freq or "").startswith("M"):
        p, e = p.resample("MS").sum(min_count=1), e.resample("MS").sum(min_count=1)
    (p, gap), e = _bridge_gaps(p.asfreq("MS")), e.asfreq("MS")
    e = e.fillna(e.groupby(e.index.month).transform("mean"))
    et_, pr, r, ro, pro, loss, pl = _water_balance(awc_mm * MM_TO_INCHES, e.to_numpy() * MM_TO_INCHES,
                                                   p.to_numpy() * MM_TO_INCHES, evaporation,
                                                   None if e2 is None else _monthly_e2(e2, p.index) * MM_TO_INCHES,
                                                   u_mm * MM_TO_INCHES)
    mm = 1 / MM_TO_INCHES
    return pd.DataFrame({"precip": p, "pet": e, "aet": et_ * mm, "recharge": r * mm, "runoff": ro * mm,
                         "loss": loss * mm, "storage": pro * mm}, index=p.index).mask(gap)
