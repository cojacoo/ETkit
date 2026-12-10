# Science notes

Running record of the science behind ETkit: which sources each module draws on, which
choices we made, and what was checked against what. BibTeX entries live in
`docs/etkit_references.bib`. Keys are given in [brackets].


> **How to read this file.** This is the chronological scientific log of ETkit: sources, checks,
> decisions and bugs, in the order they happened. Later sections can supersede earlier numbers.
> Current reference values (2026-12-01):
>
> | quantity | current value | superseded values in this log |
> |:--|:--|:--|
> | DE-Tha tower ET, energy-balance corrected, 2021–2026-08, months with data | 460–473 mm a-1 (calendar years 391–468) | 569 and 611 mm a-1 (daily closure ratio dropped winter; fixed 2026-11-27) |
> | DE-Tha uncalibrated weekly KGE (notebook 13) | see the notebook 13 evaluation table | KGE values logged before 2026-12-01 swapped sim/obs; correlations and biases are unaffected |
> | Haude PET | use `haude_daily` (factors fitted to DWD VPGH) | `haude` on daily means (−35 %) |
> | DE-RuS coordinates | 50.865906 N, 6.4471445 E, 106 m (ICOS metadata) | 103 m |
>
> User-facing guidance: README, [methods](methods.md), [data](data.md); `et.info(name)` gives each
> method's inputs, time step and caveats.

## Sources surveyed (2026-11-27)

- **pyet 1.5.0** [vremec_pyet_2024]: 21 PET methods (combination, radiation, temperature); the fork base.
- **PyETo** (woodcrafty/PyETo): FAO-56 PM, Hargreaves, Thornthwaite. Only Thornthwaite is missing from pyet.
- **MARRMoT flux files** [knoben_modular_2019, trotter_marrmot_2022]: 23 conceptual soil-moisture stress
  functions `evap_1..23` for actual ET.
- **Burns et al. 2026** (HESS 30, 4509–4528, doi:10.5194/hess-30-4509-2026): 15 of the 23 MARRMoT AET
  functions tested in GR4J, SIMHYD and VIC at 7 OzFlux catchments. `evap_19` performs best overall.
  Their taxonomy: linear / threshold / non-linear / multi-component / rate-limited.
- **GERICS "Vergleichendes Lexikon Verdunstung"** (Climate Service Center Germany, as of 31.07.2012):
  descriptions, validity notes and coefficient tables for PET, special cases, ETact and soil
  evaporation. The formulas on the site are images, so implementations follow the original papers.

## Phase 1: course code merged (2026-11-27)

Source: course modules `et_drought.py` and `dwd.py`
(Climate-Data-A-hands-on-python-course, commit 491d9c8, 2025-11-07). The course files are unchanged.

### Deduplicated against pyet (checked on 3 synthetic years, 50.9° N, 400 m)
- **FAO-56 Penman-Monteith:** course and `et.pm_fao56` agree (max |Δ| 0.001 mm d-1). Course copy dropped.
- **Hargreaves:** mean difference +0.8 %. The course uses a constant λ (0.408 = 1/2.45);
  pyet uses a temperature-dependent λ [allen_crop_1998]. Kept pyet's version.

### Added methods
- **`et.thornthwaite`** [thornthwaite_approach_1948]. Decisions:
  - The heat index I comes from the monthly climatology of the whole record, the
    "normal" temperatures of the original method. The course and PyETo compute I
    for each year separately, which gives annual sums within ±1 % on the test data.
    A fixed I can be passed.
  - For T ≥ 26.5 °C the method uses Willmott et al. (1985) [willmott_climatology_1985],
    as in the R package SPEI.
  - The monthly total is spread evenly over the days of the month.
- **`et.szilagyi_jozsa`** (complementary relationship) [szilagyi_new_2008, bouchet_evapotranspiration_1963]:
  ET = 2 E_PT(T_ws) − E_Pen, with α = 1.31. The wind function is Penman (1948) in SI,
  f(u) = 2.626 + 1.381 u mm d-1 kPa-1 [shuttleworth_evaporation_1993]. Without wind,
  E_Pen follows Valiantzas (2006).
  - **Bug fixed relative to the course:** the course iterated T_new = (T_a + β/γ)(e*(T) − e_a).
    The Bowen-ratio relation of SJ2008 is T_ws = T_a + (β/γ)(e*(T_ws) − e_a). The course result
    averaged 0.10 mm d-1 against 1.85 mm d-1 after the fix. Its convergence test also used
    `max` instead of `nanmax`, so a single NaN stopped the iteration.
  - T_ws is solved by bisection between the dew point and T_a, which is robust where
    fixed-point iteration diverges.
  - T_ws is capped at T_a, following Szilagyi (2021) [szilagyi_thermodynamic_2021]: E_w should be
    evaluated at the wet-environment air temperature, which is always below T_a. T_ws only stands in for it.
  - Days with Rn ≤ 0.1 MJ m-2 d-1 or E_Pen ≤ 0 return NaN, as in the course.
  - Check: Chemnitz (DWD 853), 1991–2026: SJ 468 mm a-1, FAO-56 ETo 702 mm a-1, P 730 mm a-1.

### Drought indices (`etkit.indices`)
scPDSI [wells_self-calibrating_2004, palmer_meteorological_1965], SPI [mckee_relationship_1993]
and SPEI [vicente-serrano_multiscalar_2010] were ported verbatim (a reimplementation of
`climate_indices`). scPDSI reproduced the course exactly until 2026-12-10 (rewritten, see the end).
- **Bug fixed:** the course added the +1000 mm offset to P − PET only for the gamma fit.
  The Pearson III transform has a zero/trace branch for precipitation, which mapped every
  negative P − PET to the −3.09 floor. On 40 synthetic years SPEI-3 had mean −1.13 and
  std 1.75; after the fix it has mean 0.00 and std 0.99. A regression test covers this.
- **Open:**
  - The original SPEI uses the log-logistic distribution, which is not yet included.
  - Missing precipitation months are filled with 0 (dry bias) and missing PET with the
    monthly mean, as in the course.

### Forcing (`etkit.forcing`)
Standard schema: pyet argument names as columns (`tmean, tmax, tmin, rh, ea, wind, rs, n,
pressure, precip`) and site metadata in `attrs` (`lat` in rad, `lat_deg`, `elevation`, …).
`et.forcing.call(func, df)` passes the matching columns to any method.
- **DWD (`forcing.dwd.daily`):** daily `kl` plus daily `solar`. Changes from the course:
  - Wind `FM` is measured at the anemometer (DWD standard 10 m) and is now converted to 2 m
    with FAO-56 eq. 47 (factor 0.748). The course used it directly as u2, so wind was about 34 % too high.
  - Global radiation comes from the daily `solar` product. The course looked for `FG_STRAHL`
    in `kl`, which never contains it, so it always fell back to sunshine duration.
  - Historical and recent archives are merged; the course's daily `histo=True` replaced recent data.
  - Without `rs`, sunshine duration `n` goes to pyet's Ångström–Prescott (a = 0.25, b = 0.5),
    replacing the course's `sunshine_to_radiation`, which had an extra 0.85 Ra cap.
  - Downloads use only the standard library. Hourly DWD data is not yet ported.
- **Meteostat (`forcing.from_meteostat`):** converts units only. Missing wind stays NaN;
  the course filled it with 2 m s-1.

## Changes to pyet methods (2026-11-27)

### `et.penman`: default wind function corrected
pyet 1.5.0 defaulted to `aw=1, bw=0.537`. Penman (1948) in SI units is f(u) = 2.626 + 1.381 u
mm d-1 kPa-1 [mcmahon_estimating_2013], i.e. 2.626 (1 + 0.536 u): Penman's 0.35 mm d-1 mmHg-1
converted to kPa. Shuttleworth (1993) [shuttleworth_evaporation_1993] gives 6.43 (1 + 0.536 u)/λ,
about 2.62 + 1.41 u. The pyet default was missing the factor 2.626, so the aerodynamic term was
about 2.6× too small and PET 23 % too low on synthetic test data.
- **ETkit default:** `aw=2.626, bw=1.381`, the values pyet's own benchmark tests already passed explicitly.
- **Effect at Chemnitz:** Penman 842 mm a-1 (FAO-56 ETo 702).
- The change is marked in the code (signature comment and docstring note) and covered by a test.
- Still to report upstream (pyet-org/pyet).

## Complementary relationship, updated after Szilagyi (2021) (2026-11-27)

Source: Szilagyi (2021), "On the thermodynamic foundations of the complementary relationship of
evaporation" [szilagyi_thermodynamic_2021]. A corrigendum exists (J. Hydrol. 595, 126031) but has
not been checked yet.

The paper derives the CR from the isenthalps (slope −γ) of the air at measurement height and of the
surface in the e–T phase diagram. A linear CR follows from a constant relative speed along both
isenthalps; relaxing that assumption gives the nonlinear CR. Points relevant to the code:

1. **T_ws cap.** E_w performs better when T_ws is capped at T_a (Sect. 3). This is now the cited
   source for the cap in both CR functions.
2. **Calibration-free version (Conclusions):** the full-flux nonlinear CR with E_w at T_ws^SJ.
   `et.szilagyi` implements it [szilagyi_calibration-free_2017, brutsaert_generalized_2015]:
   - E_p: Penman (1948), Δ at T_a, wind function 0.26 (1 + 0.54 u) mm d-1 hPa-1.
   - E_w: α Δ(T_ws) Q_n / (Δ(T_ws) + γ), with T_ws from the SJ2008 Bowen ratio, capped at T_a.
   - E_p,dry: Penman with e_a = 0 at T_a,dry = T_a + e_a/γ (eq. 7), Δ at T_a,dry.
   - X = (E_p,dry − E_p)/(E_p,dry − E_w) · E_w/E_p and y = E/E_p = 2X² − X³ (eqs. 19, 26).
     `nonlinear=False` gives the linear CR y = X.
   - α = 1.15 [szilagyi_calibration-free_2017]. The paper calibrates 1.14 at seven Australian FLUXNET sites.
   - **ETkit decision:** X is clipped to [0, 1] so that 0 ≤ E ≤ E_p. This matters in near-saturated
     conditions where E_w > E_p.
   - **Not implemented:** the calibration-free estimate of α from wet-environment cells
     [szilagyi_calibration-free_2017]. Also the Bowen-ratio and hybrid variants (eqs. 21, 27, 28),
     T_PT^S (eq. 29) and T_ws^S (eq. 30).
3. **Time scale.** The paper advises against routine daily use of the CR, and near sudden wetness
   contrasts such as coasts. Its tests are monthly.
   - Chemnitz, 1991–2026, in mm a-1:

     | Variant | ET |
     |:--|--:|
     | nonlinear, monthly-mean forcing (rn from daily) | 424 |
     | nonlinear, daily | 370 |
     | linear, daily | 450 |
     | SJ2008, daily | 468 |
     | P | 730 |

     With monthly forcing, P − ET = 306 mm a-1, a plausible runoff for the region.
   - The daily nonlinear run is lower because the convex y(X) is applied to daily values.
4. **`et.szilagyi_jozsa` (2008, ET = 2E_w − E_p, α = 1.31)** is kept for reproducibility and
   comparison. Its docstring points to `et.szilagyi`.
5. **Earlier course bug.** The course's T_ws iteration (phase 1 notes) explains why its SJ output
   was unusable. It was a coding error, not a problem with the SJ2008 theory.

## Phase 2: registry and estimators (2026-11-27)

### Registry (`etkit.registry`)

- **Drivers come from the function signatures:** arguments without a default are required,
  and arguments named like a forcing column or site attribute are optional. That way the
  registry can't drift from the code.
  - Radiation (rn, rs or n) and humidity (rh, rhmax/rhmin, ea or tmin) are resolved inside
    pyet's `calc_rad_net` and `calc_ea`, so they appear as `any_of` groups.
  - Since 2026-12-10 the groups also hold what pyet checks only when it runs (pressure or elevation; latitude
    and elevation when net radiation is not given), so `query(needs=...)` no longer promises methods that then
    fail. A test runs each PET and AET method on the smallest input set the register names (`Method.simplest`).
- **Checked against pyet's `methods.xlsx`:** every driver ticked there is an argument of the
  function. The table is now redundant with the registry and was removed (2026-12-10).
- **Families:** combination, radiation (equilibrium and radiation-based), temperature,
  humidity and complementary, as in PLAN.md.
  - Oudin and Hargreaves are filed as temperature methods: they use only T plus
    extraterrestrial radiation.
- **Parents** (only edges between registered methods):
  - pm ← penman; pm_asce, pm_fao56 ← pm; kimberly_penman ← penman; thom_oliver ← penman, pm
  - priestley_taylor ← penman (equilibrium term; Slatyer-McIlroy is not registered);
    makkink ← penman; makkink_knmi, fao_24 ← makkink
  - oudin ← jensen_haise, mcguinness_bordne (same T + 5 form)
  - linacre ← penman (simplified Penman)
  - szilagyi_jozsa ← penman, priestley_taylor; szilagyi ← szilagyi_jozsa
  - Parents outside the package (Dalton, Bouchet, Slatyer-McIlroy) are added when those
    methods are.
- **Free parameters** are the empirical coefficients of each method (PT alpha, Makkink k,
  Hargreaves k, Oudin k1/k2, CR alpha, Penman aw/bw …). Constants such as the FAO-56
  Cn/Cd or albedo are not free.
- **`calibrated` (region/climate of the original calibration)** is filled from memory of
  the review literature (McMahon et al. 2013; Xu & Singh 2000/2001; Oudin et al. 2005).
  **Open:** verify each entry against the original paper.
- `fao_24` is dated 1977 (Doorenbos & Pruitt, FAO-24) but cites
  [jensen_evapotranspiration_1990], as in pyet. `pm_asce` is dated 2005 (ASCE-EWRI
  standardised equation).

### Estimators (`etkit.estimators`)

- `et.PET(name, **params)` and `et.AET(name, **params)` check the record's kind.
  - `predict(X)` calls the method via `forcing.call`, so the columns and `X.attrs` feed the
    arguments.
  - Constructor parameters (e.g. `lat`, `alpha`) are passed through and stay **fixed**.
- **`fit(X, y)`** calibrates the free parameters that were not fixed, with
  `scipy.optimize.least_squares`. Non-finite residuals count as 0.
  - **ETkit decision:** default bounds are [p0/4, 4·p0] around the published default;
    `bounds={name: (lo, hi)}` overrides them.
  - Fitted values go into `params_`; the constructor parameters are left unchanged
    (scikit-learn convention).
- **`score`:** R² over the steps where both prediction and observation are finite.
- **scikit-learn interop:** the classes subclass `BaseEstimator` when sklearn is
  installed, and override `get_params`/`set_params` because sklearn disallows `**kwargs`
  constructors. Tested:
  - `clone`
  - `GridSearchCV` with `TimeSeriesSplit`: recovers Makkink k = 0.6 on synthetic data.
  - `permutation_importance`: ranks rs first for Makkink, wind exactly 0.
  - Caveat from PLAN.md still applies: bucket AET models (phase 3) carry state, so use
    blocked permutation for them.
- **Not done:** `Pipeline` (PET → bucket AET) waits for phase 3. `inspection.elasticity`
  is phase 6.

## Phase 3: actual ET (2026-11-27)

### Bucket stress functions (`etkit.aet.bucket`)

- **Source:** `evap_1` … `evap_23` follow the MARRMoT numbering [knoben_modular_2019,
  trotter_marrmot_2022]. The equations were read from the MARRMoT flux files (GitHub,
  wknoben/MARRMoT).
  - **Licence:** MARRMoT is GPL-3 and ETkit is MIT. The functions were written fresh from
    the equations, with no MARRMoT code or comments copied. MARRMoT is cited in the module
    docstring.
- **Uniform signature** `(S, Smax, Ep, dt, p1, …)`. Multi-store fluxes (8, 9, 14, 15, 16)
  take S1/S2 explicitly. The logistic switch is MARRMoT's `smoothThreshold_storage_logistic`
  (r = 0.01, e = 5).
- **Inconsistencies found in the MARRMoT documentation:**
  - `evap_5` documents p1 as the bare-soil fraction, but the equation scales by (1 − p1).
    Implemented as the equation; the docstring says so.
  - `evap_22` documents p2 as the "lower" threshold, but ET only increases with S if
    p1 < p2. Defaults are p1 = 20 mm and p2 = 100 mm.
  - `evap_12`'s file header says `evap_11`. This is cosmetic.
- **`bucket()`:** single-store daily balance, with the order P in → overflow
  Q = max(S − Smax, 0) → E = flux(S) out.
  - **ETkit decision:** explicit operator splitting. MARRMoT instead solves the store ODEs
    implicitly, so results differ for fluxes that empty the store within a step.
  - The balance closes exactly (test). S0 defaults to Smax; spin up as needed.
- **Models:** the 15 single-store fluxes where S is storage content (1–7, 10, 11, 13,
  19–23) are registered as AET methods `evap_N`, with free parameters smax, p1, p2.
  - 12, 17 and 18 use deficit or signed stores, and 8, 9 and 14–16 need two stores. They
    are flux functions only, for use in multi-store models later.
  - Burns et al. (2026) also tested 15 MARRMoT AET functions; names and ranks are in
    `et.aet.bucket.catalogue()`.
- **Parameter bounds** (registry `bounds`, ETkit choice; MARRMoT gives ranges per model,
  not per flux):
  - fractions in [0, 1]
  - rates in [0, 20] mm d-1
  - thresholds in mm in [0, 1000]
  - exponent p2 of `evap_19` in [0.01, 10]
  - Smax in [10, 1000] mm
- **Test:** `fit` recovers Smax = 180 mm and p2 = 1.7 of `evap_19` from synthetic output.

### Stress factors (`etkit.aet.stress`)

- `fao56_ks`: FAO-56 eq. 84 [allen_crop_1998].
  - It is identical to `evap_3` with S = TAW − Dr and p1 = 1 − p (test).
- `feddes`: α(h) after [feddes_simulation_1978]. h3 is interpolated between h3h (Tp ≥ 5 mm
  d-1) and h3l (Tp ≤ 1 mm d-1), as in SWAP.
  - Defaults: h1 = −10, h2 = −25, h3h = −200, h3l = −800, h4 = −8000 cm, i.e. SWAP's grass
    values from memory. **Open:** verify against the SWAP manual or Feddes et al. (1978).

### Budyko curves (`etkit.aet.budyko`)

- `budyko` [budyko_climate_1974]
- `fu`, ω = 2.6 [fu_calculation_1981, zhang_rational_2004]
- `choudhury_yang`, n = 1.8 [choudhury_evaluation_1999, yang_new_2008]
- `turc_pike`, ν = 2 [turc_bilan_1954, pike_estimation_1964]
- `zhang`, w = 1 [zhang_response_2001]

Notes:
- **Turc-Pike and Choudhury-Yang are the same equation** (E/P = φ/(1 + φ^n)^(1/n)); only the
  default exponent differs. `turc_pike` calls `choudhury_yang`.
  - Yang et al. (2008): n ≈ ω − 0.72 relative to Fu.
- All curves have the energy and water limits (test) and match hand values at φ = 1.

### Complementary relationship: AA and Granger-Gray

- `brutsaert_stricker` [brutsaert_advection-aridity_1979]: ET = 2 E_w − E_p, with E_w = PT
  (α = 1.26) at T_a and E_p = Penman (1948).
  - It matches `2 · et.priestley_taylor − et.penman` to 1e-6 (test). This also cross-checks
    `_cr_terms` against pyet's own Penman and PT.
- `granger_gray` [granger_evaporation_1989]: generalised Penman with relative evaporation
  G = 1/(0.793 + 0.20 e^{4.902 D}) + 0.006 D and relative drying power D = E_a/(E_a + Q_n).
  - Constants are the 1989 fit, from memory; **Open:** verify against the paper. Granger &
    Pomeroy (1997) revised G; not implemented.
- **Not done:** Morton CRAE/WREVAP. It is iterative with many empirical constants and
  needs the original report (Morton 1983); moved to phase 5 together with CRWE/WEE.

### Chemnitz check (DWD, 1991–2026, mm a-1)

Inputs: P = 730, FAO-56 ETo = 735, φ = 1.01.

| Method | ET (mm a-1) |
|:--|--:|
| `szilagyi`, monthly / daily forcing | 415 / 386 |
| `brutsaert_stricker`, monthly / daily | 477 / 452 |
| `granger_gray`, monthly / daily | 489 / 459 |
| `szilagyi_jozsa`, monthly / daily | 517 / 488 |
| Budyko: `budyko` | 508 |
| Budyko: `fu` (ω = 2.6) | 509 |
| Budyko: `choudhury_yang` (n = 1.8) | 498 |
| Budyko: `zhang` (w = 1) | 488 |
| bucket, default parameters, PET = ETo: `evap_3` | 590 |
| bucket: `evap_11` | 571 |
| bucket: `evap_7` / `evap_19` | 530 |

- The Budyko curves and the CR methods (monthly) agree within about 100 mm a-1.
- The uncalibrated buckets are higher; they need Smax and p fitted to discharge or flux data.
- `szilagyi` monthly is now 415 (424 in the earlier note): the new run requires 12 valid
  months per year.
- `evap_7` = `evap_19` at p1 = p2 = 1 by construction.

## Phase 4: partitioning, more indices, inspection (2026-11-27)

### Partitioning (`etkit.partition`)

- **`fao56_dual_kc`:** FAO-56 eqs. 69–77 (surface layer) and 84–86 (root zone)
  [allen_crop_1998].
  - Simplifications: no runoff, irrigation, capillary rise or T_ew.
  - Kr and Ks use the depletions from the previous day; rain first reduces De (DPe).
  - Test: day-1 Ke = min(Kcmax − Kcb, few·Kcmax) by hand; De → TEW and stress once Dr > p·TAW.
- **`shuttleworth_wallace`:** SW85 eqs. 11–16 [shuttleworth_evaporation_1985].
  - E and T come from the vapour pressure deficit at the source height D0.
  - **Tests:** E + T = ET to 1e-9. With LAI → ∞ and r_s^s → ∞ it reduces to PM with
    r_a = r_a^a + r_a^c and r_s = r_s^c.
  - **ETkit simplification:** r_a^a comes from the FAO log profile, r_a^s = r_a^a,
    r_a^c = r_b/(2 LAI) with r_b = 25 s m-1, and r_s^c = r_l/(0.5 LAI) as in FAO-56.
    **Open:** Shuttleworth & Gurney (1990) eddy-diffusivity resistances.
- **Soil evaporation:**
  - `ritchie` [ritchie_model_1972]: two stages, with U and α; rain refills the stage-2
    deficit first.
  - `black` [black_prediction_1969] is Ritchie with U = 0 (ΣE = β√t).
  - `boesten_stroosnijder` [boesten_simple_1986]: ΣE = β√ΣEp after ΣEp > β². After rain,
    ΣEp is recomputed from ΣE, as in SWAP (from memory, **Open:** check the SWAP manual).
  - The tests check each cumulative law exactly.
  - **Not done:** Belmans et al. (1983); I could not pin down its formulation.
- **Interception:**
  - `gash`: revised analytical model [gash_analytical_1979, gash_estimating_1995], one storm
    per rain day, trunk storage ignored.
  - `rutter`: running balance with exponential drainage D = D_s e^{b(C−S)}
    [rutter_predictive_1971], D_s = 0.002 mm min-1 and b = 3.7 mm-1. Meant for hourly steps;
    the test checks mass balance.
- **`kuzmin`:** sublimation E = (0.18 + 0.098 u)(e_s,ice − e_a) [hPa], T_s = min(T_a, 0).
  - Coefficients from memory via the GERICS lexicon. **Open:** check whether Kuzmin's u is
    at 2 m or 10 m.

### Indices

- The drought indices were already in `etkit.indices` (phase 1) but needed scipy as an
  extra. **ETkit decision:** scipy is now a core dependency (it is also needed for `fit`),
  so `et.indices` is always importable. All indices are registered (kind `index`).
- New indices:
  - `rdi` [tsakiris_establishing_2005]: log-normal standardisation.
  - `eddi` [hobbins_evaporative_2016]: Tukey plotting position (i − 0.33)/(n + 0.33) and an
    exact inverse normal instead of the paper's polynomial.
  - `esi` [anderson_evaluation_2011]: standardised anomaly of AET/PET.
  - `aridity_index` [middleton_world_1992].
  - All accept daily input (summed to months).
- `pandas < 3` pin removed: the full suite passes with pandas 3.0.6.

### Inspection (`etkit.inspection`)

- `metrics`: KGE [gupta_decomposition_2009], NSE, r, RMSE, bias and pbias on finite pairs.
- `evaluate`: optional train/test split. It fits on train (y masked outside) and scores the
  rest.
- `elasticity`: central differences, (ΔET/ET)/(ΔX/X) with δ = 1 %.
  - **ETkit decision:** temperatures (no meaningful ratio in °C) are shifted together by
    ±1 K, and the result is ΔET/ET per K.
- `permutation_importance`: shuffles whole blocks (years by default), keeping the
  within-block order, so bucket models see realistic sequences. KGE drop by default.

### Data

- **`forcing.dwd.ambav`:** DWD CDC `derived_germany/soil/daily` (AMBAV, Löpmeier 1994).
  Columns used: VPGFAO (FAO-56 ETo), VPGH (Haude) and VR**_AG (actual ET for grass, wheat
  and maize on sand/loam). It is a model, not an observation.
- **`forcing.icos.fluxnet`:** FLUXNET DD reader. ET = LE·86400/λ, λ = 2.45 MJ kg-1; ea from
  TA_F and VPD_F; QC fraction kept.
  - ICOS downloads need licence acceptance on data.icos-cp.eu, so the user downloads the
    file. DE-Tha archive: `ICOS_DE-Tha_FLUXNET_1996-2026_v1.3_r1.zip`.
  - **Not tested on a real file yet.**

### Demo notebook 11 (Chemnitz, DWD, 2015–2025)

- **`pm_fao56` vs DWD's own VPGFAO:** KGE 0.99, RMSE 0.09 mm d-1, bias −0.5 %. This
  independently confirms the forcing chain: wind conversion to 2 m, rs from DWD solar
  (gaps filled from sunshine via Angström) and pyet's FAO-56.
- **Spread of PET methods:** 490 (Haude) to 959 (Romanenko) mm a-1.
  - Temperature- and humidity-only methods are worst against FAO-56. Calibrating one
    coefficient on 2015–2020 lifts most to KGE ≈ 0.9 on 2021–2025.
  - Penman's +19 % bias disappears with calibration, i.e. it is a wind-function scale issue.
- **AET vs AMBAV grass/loam (482 mm a-1):**
  - Calibrated `evap_19` (Smax 175 mm, p1 0.67, p2 0.1) reaches KGE 0.90 daily.
  - Linear stress functions (evap_3/7/23 converge to the same solution) reach 0.79.
  - Monthly CR methods reach KGE 0.65–0.80; `szilagyi` is best.
- **Elasticities:**
  - The PM family: rh ≈ −1.15, rs ≈ 0.42, wind ≈ 0.20, T ≈ 3 % K-1.
  - `szilagyi` responds *positively* to rh (+1.65), the CR signature. The bucket adds a
    precipitation elasticity of 0.14.
- **Indices:** SPI-3, SPEI-3 and RDI-3 correlate at r ≥ 0.93. EDDI-1 and ESI-1 carry
  different information (r ≤ 0.44). 2018–2020 and 2022 stand out as droughts.
- **Gash with illustrative spruce parameters** gives 44 % of P. That is high, because
  every drizzle day counts as an unsaturated storm (Ei = cP).

## Phase 5: Morton, Turc-Wendling, open water, McNaughton-Black (2026-11-27)

### Sources

- **McMahon et al. (2013), HESS 17, 1331, Supplement** [mcmahon_estimating_2013]: S4 (Penman
  open water), S7 (Morton models), S20 (WREVAP Fortran 90 listing), S21 (worked examples).
  The text was extracted locally with pdftotext.
- Turc-Wendling, two sources that disagree:
  - Ruhr-Uni Bochum, Formelsammlung Hydrologie und Wasserwirtschaft (2022): c = 162,
    (1 + 0.0003 H), H = 0 below 200 m and capped at 600 m, fk = 0.6 within 50 km of the coast,
    R_G in J cm-2 d-1.
  - LANUV NRW Klimaatlas, Methodik Klimatische Wasserbilanz, after Wendling (1995)
    [wendling_berechnung_1995]: c = 165, (1 + 0.00019 h), h capped at 600 m, k = 0.5 at the
    coast. It labels R_G as "W/m²", which must be a typo: the result is only plausible
    with J cm-2 d-1.
- **Not found:** DVWK-M 238 (1996) itself (the DWA shop link is dead). Turc-Ivanov, Richter
  (open water), the monthly Haude factor table and Ernstberger forest factors therefore
  remain **open**; they need DVWK-M 238 / DWA-M 504.
- Flint & Childs (1991) PT α(θ): only the abstract was available (α ≈ 0.9 near field
  capacity, limitation below θ ≈ 0.14), so it is **not implemented**.

### Morton CRAE / CRWE (`etkit.aet.morton`)

- Vectorised port of WREVAP, Morton (1983a, Appendix C) [morton_operational_1983,
  morton_operational_1983b]: C-1 … C-39, with Morton's units (W m-2, mbar).
- **The Alice Springs (July 1980) worked example is reproduced** (test):
  - G 181.20 (181.22) and RT 39.11 (39.13) W m-2
  - TP 9.196 (9.196) °C
  - ETP 3.0535 (3.0543), ETW 1.7080 (1.7083) and ET 0.3625 (0.3624) mm d-1
- **Typos in the printed supplement, resolved by the Fortran and the worked numbers:**
  - S7.5 has v*_a, but C-32 needs v_D (only v_D gives δTP = −2.5053).
  - S21.37 prints exp(0.021 Z°), but C-15 needs 0.012 (only 0.012 gives a0 = 0.3540).
  - S21 C-2 uses |φ|/42, as in the Fortran.
- **CRWE worked table not reproducible:**
  - Its radiation steps match (G 176.46 vs 176.47, RW 74.43 vs 74.45).
  - Its f_T = 28.243 needs an unclipped stability factor ξ = 0.9145, against S7.4/C-29a
    (ξ ≥ 1) and the Fortran. Even unclipped, EP is 119.5 (table 122.4).
  - ETkit follows the Fortran. **Open:** check against Morton (1983b) or the original
    WREVAP.
- Calibrations:
  - "morton1983": b1 = 14, b2 = 1.2, fz = 28.
  - "wang2001": 13.4, 1.13, 29.2 (α_PT = 1.26, active in the McMahon Fortran).
  - Lower α_PT does *not* mean lower monthly ETW: a higher fz raises TP and Δ_P.
- **Inputs:** monthly means of T, RH, sunshine n and mean annual P (for the albedo). Measured
  rs can replace Morton's G (as in Szilagyi & Jozsa 2008).
- **Chemnitz 2015–2025 (monthly):** CRAE ETP 930, ETW 703 and ET 477 mm a-1, against AMBAV
  grass/loam 482. CRWE EW is 708.

### Other PET

- `turc_wendling`:
  - Default "wendling1995", which is closer to DWD's FAO-56 ETo at Chemnitz: −14 %, KGE 0.79.
    The "dvwk" variant gives −16 %, KGE 0.77.
  - Turc-Wendling is generally low against FAO-56 here (641–656 vs 765 mm a-1).
- `penman_open_water` [mcmahon_estimating_2013, S4]: albedo 0.08 and the Penman (1956) wind
  function 1.313 + 1.381 u2. At Chemnitz it gives 1012 mm a-1 vs 942 for the 1948 grass
  default, because the lower albedo outweighs the halved wind term. There is no heat-storage
  term, so it is meant for shallow water on monthly or longer scales.
- `mcnaughton_black` [mcnaughton_study_1973]: imposed evaporation ρ c_p D/(γ r_s).
  - r_s = 100 s m-1 is an ETkit placeholder (956 mm a-1 at Chemnitz); calibrate it.

## ICOS DE-Tha evaluation (2026-11-27)

### Data

- ICOS ETC L2 interim, release 2026-2 [icos_etc_l2_interim_2026]. **Cite:** ICOS RI et al.
  (2026), https://doi.org/10.18160/JX1S-VXZQ, CC BY 4.0.
- Files: `ICOSETC_DE-Tha_FLUXES_INTERIM_L2.zip` and `..._METEOSENS_INTERIM_L2.zip`,
  half-hourly, 2020-01 to 2026-08. The user downloaded them; they are not in git
  (.gitignore).
- Site metadata from the ICOS SPARQL endpoint: 50.962597 N, 13.565333 E, 388 m.

### Reader `forcing.icos.etc_l2`

- Main sensors (_1_1_1); G is the mean of four plates.
- Meteorology needs at least 75 % valid half-hours per day; sonic WS comes from the fluxes
  file (the meteo WS has 31 % coverage).
- LE gap filling: mean diurnal course (same half-hour, ±7 days); a day needs at least 50 %
  measured half-hours.
- `et_obs_ebc` = et_obs × (Rn − G)/(H + LE), daily, where the ratio lies in [0.5, 2].
- Wind height 42 m from memory of the tower setup (**Open:** confirm in the ICOS station
  metadata). It is converted to 2 m with FAO-56 eq. 47, which is crude over forest.

### 2021–2026 results

- **Water balance:** ET raw 414, ET EBC 569, P 697 mm a-1. Median closure (LE+H)/(Rn−G) is
  0.87. Coverage is about 60 % of LE half-hours, with a long meteo gap in 2021–2022.
- **Monthly, uncalibrated, against ET_EBC (KGE):**
  - Morton CRAE is best, at 0.53 and pbias +7 %.
  - All CR methods correlate at r = 0.87–0.92 but overestimate: Szilagyi +36 %, AA +66 %,
    SJ2008 +81 %.
  - McNaughton-Black (r_s = 100) overestimates by +112 %.
- **Calibrated on 2021–23, tested on 2024–26:**
  - McNaughton-Black 0.64 (fitted r_s), Szilagyi 0.54, Morton 0.39, AA and SJ 0.26.
  - Granger-Gray and Morton have no free parameters, so their scores only reflect the test
    period.
- **Daily buckets (PET = FAO-56 → evap_N), test period:** evap_19 KGE 0.71, NSE 0.43;
  evap_3/23 0.68.
- **Bucket state vs. measured SWC:** r = 0.53, with SWC not used in calibration. The model
  gets the seasonal drying but saturates too often in winter.
- **Elasticities (DE-Tha):** Szilagyi rn 1.26, rh +1.31; Morton (own radiation scheme)
  rs 2.24, rh 2.39; McNaughton-Black rh −2.34 (pure D control); bucket precip 0.36.
- **Blocked (quarterly) permutation importance, evap_19:** rn 0.53 ≫ precip 0.09 > tmean,
  wind.
- **Note:** with measured rn, pyet methods ignore rs, so rs importance is 0 by construction.

## Example notebooks revised (2026-11-27)

- **Problem:** the pyet notebooks 01–10 were broken after the phase-0 rename (`import etkit`
  but `pyet.` calls). They used matplotlib and were hard to follow for students.
- **All 11 notebooks were rewritten** from jupytext sources in `docs/examples/src`:
  - a common setup cell (repository on `sys.path`)
  - one "Your choices" cell per notebook
  - plotly figures, "what to look for" notes and exercises
  - every notebook executed in the course venv
- **Corrections made on the way:**
  - 02 (INCA): wind speed is now √(UU² + VV²), not (|UU| + |VV|)/2. The 10 m wind is converted
    to 2 m. Sea-level pressure P0 is no longer used.
  - 03 and 05 (KNMI): wind converted from 10 m to 2 m.
- **Checks reproduced in the notebooks:**
  - 06 (McMahon S19/S21): all steps within 0.3 %, including Morton CRAE.
  - 10 (Guo et al. 2016 R package): 13 methods, KGE ≥ 0.99 and max |Δ| ≤ 0.08 mm d-1.
  - 03: `makkink_knmi` vs KNMI EV24, bias −0.08 %.
  - 04: FAO-56 vs CoAgMET ASCE, bias +0.3 %.
- **Notebook 05:** calibration on 2001–10 worsens Priestley-Taylor's bias (−2 → −10 %) and
  Oudin's KGE (0.88 → 0.85) in 2011–19, i.e. a non-stationary coefficient. The notebook points
  this out.
- **Notebook 11:** evaluation is now done at two levels.
  - Daily (KGE, r, RMSE) and annual (KGE, r, pbias of annual sums), then integrated in a
    daily-vs-annual KGE plot. Arrows run from default to calibrated, and a combined score is
    the mean of the two KGEs.
  - CR days with undefined ET (Rn ≈ 0) count as 0 in annual sums.
  - At Chemnitz, calibration mostly lifts annual skill (bias removal). evap_19 is best for AET
    at both scales (daily 0.90, annual 0.77); the linear buckets fail annually (+18 % bias).
- **Package fix:** `morton._wrevap` no longer warns at RH = 100 % (v = v_D gives ξ = 1, as
  intended).

## MARRMoT names, Morton radiation, drought indices linked to ET (2026-11-27)

### MARRMoT stress functions get names (`et.aet.bucket.catalogue()`)

- **Sources:** Burns et al. (2026) [burns_systematic_2026].
  - Table 2 (from the HESS XLSX download): description, features (linear / quadratic /
    exponential / non-linear scaling, threshold) and number of extra parameters.
  - Table 3: rank over GR4J, SIMHYD and VIC.
  - Table S2 (supplement, extracted with pdftotext): the models that use each equation.
  - The 8 equations Burns did not test (5, 9, 10, 12, 14, 15, 17, 18) take their description
    from the MARRMoT flux files and their models from the MARRMoT model files that call them.
- **Aliases (ETkit choice: the characteristic source model, else a description):**
  - 1 potential_rate, 2 simhyd, 3 hbv, 4 plateau, 5 newzealand_bare_soil,
    6 newzealand_wilting_point, 7 vic, 8 us1_transpiration
  - 9 us1_bare_soil, 10 us1_evaporation, 11 gr4j, 12 ihacres, 13 smar, 14 smar_threshold,
    15 nam, 16 thames
  - 17 mcrm, 18 classic, 19 lascam, 20 gsfb, 21 xinanjiang, 22 echo, 23 ihm
  - `registry.get`, `et.AET` and `et.Pipeline` accept them (`et.AET("lascam")` = evap_19).
- **Burns overall ranks:** 1 evap_19 (LASCAM), 2 evap_21 (Xinanjiang), 3 evap_8, 4 evap_3
  (HBV) … 15 evap_1 (potential rate). They are stored in the registry's `validity`.
- **evap_19 bounds** now follow Burns: p1 and p2 in [0, 1] (was p2 ≤ 10).
- **Earlier taxonomy note:** the "15 single-store" coincidence from phase 3 is resolved. Burns
  tested 1, 2, 3, 4, 6, 7, 8, 11, 13, 16, 19, 20, 21, 22, 23, which includes the two-store 8
  and 16 but not the single-store 5 and 10.

### Morton CRAE: radiation input and time scale

- **Seen as "odd"** in the notebooks, for two reasons:
  1. `forcing.call` passed the station's measured `rs` into Morton, which replaced Morton's own
     radiation and albedo scheme, the one his constants were calibrated with. At Chemnitz
     2015–2025 this gave 533 instead of 477 mm a-1 and a stronger coupling to dry years
     (interannual r with P 0.68 instead of 0.53).
  2. Notebook 11 also ran the CR methods on **daily** inputs, against Morton (1983a), who
     requires a week or longer.
- **Fix:**
  - The argument is renamed `rs_measured` (explicit opt-in).
  - The notebooks evaluate CR methods only at the monthly and annual scales.
  - Result at Chemnitz: Morton CRAE KGE 0.84 (monthly level) and −0.3 % annual bias, against
    AMBAV. At DE-Tha it is now 0.45 monthly (was 0.39).
- **Szilagyi** (−11 % annually at Chemnitz) is low mainly in Dec–Feb, at about 2 mm vs 31 mm
  in AMBAV. With monthly net radiation ≈ 0 the energy-based CR gives almost no ET, while
  winter ET there is advection-driven. This is a known limit of radiation-driven CR in cold
  seasons, not a code error.

### `indices.palmer_water_balance` and notebook 12

- The two-layer Palmer (1965) balance inside scPDSI, now public, in mm: AET, recharge, runoff,
  loss and storage.
  - The water balance closes exactly (test).
  - The storage is PRO = AWC − PR at the start of the month.
- **Notebook 12, Chemnitz 1991–2025, check against AMBAV soil moisture (grass, loam):**
  - **Palmer AET with 9 PET methods: 555–680 mm a-1**, against AMBAV 452 and our independent
    AET models at 454–474 (Szilagyi, Morton CRAE, calibrated LASCAM). Only the low Haude PET
    gives 425.
    - Palmer's bucket evaporates its 1-inch surface layer at the potential rate and produces
      little runoff, so in this humid climate it overestimates AET for any realistic PET.
    - This is a structural limit of scPDSI here, not a PET choice.
  - scPDSI vs soil-moisture anomaly: r = 0.54 (FAO-56) to 0.67 (Haude), AWC = 150 mm.
  - SPEI-3: r = 0.68–0.70 for all PET methods; SPI-3: 0.65.
  - The PET *trend* differs, 15–32 mm/decade, highest for Hargreaves and Thornthwaite
    (cf. Sheffield et al. 2012).
  - ESI from calibrated LASCAM reaches r = 0.83, but that is **circular**: it was calibrated to
    AMBAV AET and is checked against AMBAV soil moisture. ESI from the CR models: 0.35–0.47.

### Notebook 12 re-based on measured data (ICOS DE-Tha) (2026-11-27)

- **User correction:** DWD soil moisture (AMBAV) is model output, so it is no independent check.
  All checks in notebook 12 now use ICOS DE-Tha measurements, 2021–2026:
  - soil water content (4 profiles × 4 depth levels)
  - eddy-covariance ET (`et_obs_ebc`)
  - AMBAV is no longer used in notebook 12.
- **Reader:** `forcing.icos.etc_l2` returns `swc_level1…4`, each the mean over the profiles at
  that depth level. The depths themselves are in the ICOS site metadata; **Open:** add them.
- **Forcing for the indices:** DWD Dresden-Klotzsche (22.6 km, 228 m), 1991–2026, the nearest
  station with radiation and wind. Dippoldiswalde-Reinberg is closer (11.5 km, 359 m) but
  lacks wind, sunshine and radiation.
  - Monthly P at the station vs the tower: r = 0.75. This limits every index check.
- **Check anomaly:** with about 5 years we cannot standardise per calendar month. Instead we
  remove the mean seasonal cycle and divide by the residual standard deviation.
  - The default check is the mean over all four depth levels, not the best-matching level
    (that would be cherry-picking).
- **Results** (months with data, AWC = 100 mm):
  - **ET** (months with tower ET):
    - Palmer's internal ET is +18–22 % above the tower (611 mm a-1) for 8 of 9 PET methods.
      Haude is the exception at +6 %.
    - The CR models are within +3–9 % (Morton 630, Szilagyi 667). The calibrated LASCAM bucket
      is at −5 %.
    - This confirms the AMBAV-based finding: scPDSI's bucket overestimates ET here.
  - Palmer storage vs measured soil water (seasonal cycle included): r = 0.61–0.77.
  - **Anomaly correlations with soil water (depth mean):**
    - SPEI-3: r = 0.53–0.58 for all PET methods; SPI-3: 0.55. The PET choice does not matter
      for this check; precipitation dominates.
    - scPDSI: 0.23–0.48, best with Haude and Priestley-Taylor, worst with Turc-Wendling and
      Thornthwaite.
    - ESI from the CR models: 0.42–0.47; observed ESI (tower ET/PET): 0.34.
  - **Depth vs time scale:** SPI/SPEI-3 correlate best with the deeper levels 3–4
    (r = 0.62–0.66). 1- and 12-month scales are weaker at every depth.
  - Uncertainty: with about 46–68 months, correlations carry roughly ±0.15.

## Bug trace: why did Haude look best in notebook 12? (2026-11-27)

The user questioned the result: the least informed PET model (Haude) gave the most plausible
scPDSI and Palmer ET. Traced through reference data, aggregation window and calculations.

- **Calculation error 1, Haude inputs.** Haude needs the 14:00 temperature and humidity. The
  estimator fed daily *means* (`haude(tmean, rh)`), which halves the vapour pressure deficit:
  - 498 mm a-1 at Dresden 1991–2025, against 690 for DWD's own Haude (AMBAV VPGH) and 772
    for FAO-56;
  - PET below the *measured* tower ET in 10 of 46 months, which is physically impossible.
  - This low PET compensated the too-high ET of Palmer's bucket (+6 % instead of +20 %), and the
    bucket stayed out of saturation. Right answer for the wrong reason.
- **Calculation error 2, factors.** With the physically consistent proxy (T14 ≈ tmax,
  e14 ≈ daily mean ea), pyet's monthly factors (0.27–0.39) give 1.5–1.9× VPGH in every
  month. They do not belong to this deficit definition.
  - pyet's documented daily use, `haude(tmax, rh)`, matches VPGH (686 mm a-1) only because two
    errors cancel: the deficit is too small and the factors are too large.
  - **Fix:** new `haude_daily(tmax, ea)` with monthly factors fitted to VPGH at
    Dresden-Klotzsche 1991–2010 (0.136–0.268).
    - Validation: 2011–2025 +2 % (KGE 0.95), Chemnitz 2011–2025 +7 % (KGE 0.92).
    - The winter factors (0.14–0.18) agree in size with DWD crop-factor tables (0.135–0.18).
    - **Open:** compare with the DVWK-M 238 / DWA-M 504 grass factors.
  - `haude` itself is unchanged (pyet API); its docstring warns about daily means.
- **Calculation error 3, truncated index period.** `compute_spi`, `compute_spei` and
  `compute_scpdsi` cut the series at the last December. 2026-01 to 2026-08 (8 of 68 check
  months) were silently dropped.
  - **Fix:** pad to December, calibrate on complete years only, then cut the padding off again.
    The results are unchanged when the data end in December.
- **Aggregation window: no error.**
  - Lag test against the monthly-mean SWC anomaly: SPI-3/SPEI-3 are best at lag 0 (r 0.55).
  - SPI-1/SPEI-1 are best when they lead by one month (0.40 vs 0.26): the monthly-mean soil
    water integrates the previous month's rain. This is expected soil memory, not an offset.
  - End-of-month instead of monthly-mean SWC: slightly lower r (0.51).
  - Season split, SPEI-3: Apr–Oct 0.63, Nov–Mar 0.51.
- **Reference data: no error, two limits.**
  - SWC 4–23 vol-% with no jumps above 5 vol-% per day.
  - Station vs tower precipitation: r = 0.75.
  - Tower ET (EBC) 611 mm a-1, raw 527, on the months with tower data.
- **Why SPEI hardly depends on PET (physics, not a bug).** SPEI standardises per calendar month,
  so a constant PET bias cancels. What remains are the PET anomalies:
  - their SD is 7–21 mm per month (Apr–Oct), against 36 mm for precipitation;
  - so SPEI ≈ SPI at this humid site. Sheffield et al. (2012) concerns PET *trends* and arid
    regions.
- **Results after the fixes** (2021–2026-08, AWC 100 mm):
  - SPEI-3: 0.58–0.62 (all ties); SPI-3: 0.59.
  - scPDSI: 0.48–0.52 for every PET (all ties). Haude no longer stands out.
  - Palmer ET: 720–748 mm a-1 (+18–22 %) for every PET, including `haude_daily` (742). That is
    a structural error of Palmer's bucket (ET = PET in every month with P > PET), not a PET
    error.
  - The CR models reach 594–630 mm a-1, and monthly r = 0.90–0.92 against the tower.

## Second trace: Palmer's bucket and the tower reference (2026-11-27)

The user questioned "Palmer's internal ET" and suspected more problems.

- **Terms.**
  - Palmer's two-layer bucket turns the given PET into an actual ET, called ET in Palmer (1965).
    Its long-term mean, α = ET/PET per calendar month, sets the CAFEC demand α·PET.
  - The self-calibration of Wells et al. (2004) does **not** adjust the soil store. It
    recalibrates the climatic characteristic K and the duration factors p, q of
    X_i = p·X_{i−1} + q·Z_i, so that the 2nd/98th percentiles reach −4/+4. AWC remains an input.
- **Code: no error.** ETkit's port reproduces `climate_indices` 1.0.12:
  - scPDSI, PDSI, PHDI, PMDI, Z-index, SPI-1/3/12 and SPEI-1/3/12 identical (max |Δ| < 0.001);
  - test data: Dresden 1991–2025, FAO-56 PET, AWC 100 mm;
  - the reference ran in a scratch venv, because numba refuses NumPy 2.5.
- **Reference data: error found and fixed.** `etc_l2` computed the energy-balance closure ratio
  (Rn − G)/(H + LE) per *day* and dropped days outside [0.5, 2].
  - In winter, both terms are near zero, so `et_obs_ebc` covered only 8–37 % of the days in
    Nov–Feb.
  - No winter month passed the 15-day rule: the "annual" tower ET (611 mm a-1, earlier 569)
    was the Mar–Oct mean × 12.
  - **Fix:** the ratio from centred 31-day sums (FLUXNET2015 style). Where it is undefined or
    outside [0.5, 2], the median ratio is used. New column `ebc_ratio`, median 1.15 (1.06–1.20).
  - 58 of 60 months are now usable. Calendar-year tower ET (EBC): 391 (2022), 468 (2023) and
    430 (2025) mm a-1, i.e. 60–75 % of P.
- **Palmer's AET is too high for a structural reason.** The bucket drains (runoff) only when it
  is full.
  - Here annual PET (640–950) exceeds P (≈ 630), so the bucket rarely fills: Palmer runoff is
    0–62 mm a-1 and AET ≈ P − ΔS, whatever the PET.
  - The real soil drains all year.
  - Over the months with tower ET: Palmer 529–606 mm a-1 for every PET, tower 460 (+15–32 %).
    The CR models reach 422–472 (r = 0.95–0.96 monthly).
  - The same mechanism explains the old "Haude is best" result: that Haude was the only PET
    below P, so only it let the bucket spill.
  - It also explains why scPDSI hardly depends on PET: α absorbs the PET level, as the
    standardisation does for SPEI.
- **PET ≥ ET sanity check, refined.** With winter tower data, a forest's winter ET often exceeds
  grass-reference PET (interception from a rough, wet canopy): Priestley-Taylor in 22 of 66
  months.
  - The check is therefore applied to May–Sep only: 0–1 failures for all methods, against 5
    for `haude` with daily means.
- **Storage timing:** `palmer_water_balance` returns storage at the start of the month. Against
  the monthly-mean SWC, r = 0.85 (start), 0.86 (mid-month mean), 0.77 (end); AWC 100 mm, FAO-56.
- **Precipitation forcing is not the limit:** replacing the station P by tower P in 2021–26 does
  not raise the correlations (SPEI-3 0.59 → 0.52, scPDSI 0.50 → 0.53).

## Two-stage surface evaporation in Palmer's bucket (2026-11-27)

Tested whether the +15–32 % AET bias at DE-Tha comes from Palmer's surface layer evaporating at
the potential rate. Option `evaporation="two_stage"` in `palmer_water_balance`, `compute_scpdsi`,
`scpdsi_from_mm`, `scpdsi` and `_water_balance`; the default `"palmer"` is bit-identical to the
previous code (a regression test pins the values).

- **Stage-2 rate** `partition.shokri_or(tmean, rh, d=0.25, porosity=0.40)`, Shokri & Or (2011)
  eq. 3: e2 = (θa^2.5/φ)·D_atm·(C_sat − C∞)/ξ.
  - θa^2.5/φ from Moldrup et al. (2000). The layer above the vaporization plane is dry, so θa = φ
    and the ratio is φ^1.5 (the paper does not say which θa it used).
  - ξ/a = c·Bo^−0.48, Bo = Δρ g a²/γ, a = d/3 (Glover & Walker 2009, as cited). The paper gives
    only the exponent (−0.48 fitted, −0.47 percolation theory); c = 10^0.56 ≈ 3.6 is read off the
    fitted line in Fig. 6a. Because ξ ∝ a^0.04, ξ ≈ 7.8–9.3 mm for d = 0.026–2 mm, inside the
    3–14 mm of Fig. 6b.
  - Δρ = 1000 kg m-3, D_atm = 2.5e-5 m2 s-1 (paper, sect. 4.4); γ = 0.072 N m-1 (not stated);
    C_sat from FAO-56 e° and the ideal gas law; C∞ = C_sat·RH (same temperature).
  - Check: 0.224 mm sand, 25 °C, RH 20.6 %, φ 0.41 → ξ = 8.5 mm, e2 = 1.22 mm d-1 (paper range
    0.5–2.5).
  - **Not reproduced:** the paper's own limits (sect. 4.4: 3.37 mm d-1 clay, 0.71 sand, at 25 °C,
    RH 60 %) come out 0.83 and 0.19 here, a factor ≈ 4 lower, with the ratio between them about
    right. Their C_sat = 27 g m-3 at 25 °C (ours 23.0) explains only 1.17. Unresolved.
  - Dresden-Klotzsche climate: e2 = 0.06 (Dec–Jan) to 0.39 (Jul) mm d-1, i.e. 2–12 mm per month.
- **Monthly integral** (dry month, D = PET − P spread evenly; stage-1 water W1 = Ss − (25.4 − U)):
  - stage 1 for the fraction f1 = W1/D of the month, then stage 2:
    Ls = D if W1 ≥ D, else W1 + min(e2·(1 − f1), D − W1, Ss − W1);
  - U = 9 mm (Ritchie 1972; the `partition.ritchie` default); e2 ≥ D/month gives Palmer back.
  - Lower layer unchanged (computed from Palmer's surface loss): it stands for root uptake, which
    the vapour-diffusion limit of the topsoil does not restrict; the unmet demand is not shifted
    to the roots. So ET(two_stage) ≤ ET(palmer) per month for the same state.
  - Not resolved: rain inside a dry month that restarts stage 1.
- **Results** (pm_fao56, 66 tower months 2021–2026-08, tower ET (EBC) 460 mm a-1):

  | AWC | scheme | AET [mm a-1] | bias | r(AET, tower) | r(storage, SWC) | r(scPDSI, SWC anomaly) |
  |---|---|---|---|---|---|---|
  | 100 | palmer | 598 | +30.2 % | 0.74 | 0.84 | 0.52 |
  | 100 | two_stage | 595 | +29.4 % | 0.78 | 0.85 | 0.52 |
  | 150 | palmer | 614 | +33.6 % | 0.79 | 0.79 | 0.55 |
  | 150 | two_stage | 615 | +33.9 % | 0.83 | 0.78 | 0.56 |

  - Insensitive to U (5 → 15 mm: 594–596) and texture (d = 0.05 mm, φ = 0.5: 595). Even e2 = 0
    only reaches 579 mm a-1 (+26 %).
  - Monthly timing improves a little (r +0.04), the annual bias does not.
- **Why it cannot work:** in a dry month Palmer's ET = P + Ls + Lu ≥ P. Over the tower months
  P = 609 mm a-1 already exceeds tower ET (460); the soil loss L is only ≈ 100 mm a-1. The bias
  sits in "all rain of a dry month evaporates" and "no drainage unless the bucket is full", not in
  the surface-layer rate. Water held back by stage 2 is evaporated later or spills as runoff
  (+3 mm a-1).
- **Applicability.** Shokri & Or is lab physics: packed sand and glass-bead columns, no roots, no
  litter, constant 25 °C. What carries over is the order of magnitude (ξ of a few mm, e2 well
  below PET once the surface dries). A spruce stand has litter (an extra, thicker diffusion layer,
  so e2 lower still), interception and root uptake dominate ET, and the monthly step loses the
  wetting–drying cycles.
- **Open questions:** the factor ≈ 4 with the paper's sect. 4.4 limits; a drainage term (e.g.
  percolation below field capacity) and an interception loss on P would address the real bias.

## PT-JPL, PT-JPL-SM and optimality ET (Tan et al. 2023) (2026-11-27)

### Sources checked

- **JPL-Evapotranspiration-Algorithms** (GitHub org, read 2026-11-27): PT-JPL, PT-JPL-SM,
  PM-JPL (MOD16), STIC-JPL, TSEB-JPL, AquaSEBS and helper packages. All are remote-sensing codes
  (NDVI, LST, GEOS-5 FP forcing).
  - Taken over: PT-JPL, PT-JPL-SM.
  - Not taken over: PM-JPL (biome tables), STIC and TSEB (need surface temperature), AquaSEBS
    (needs water temperature).
- **kaust-halo/geeet:** PT-JPL and TSEB for Google Earth Engine.
  - Differences from JPL: fAPAR as linear NDVI scaling (0.17/0.97) instead of JPL's SAVI route,
    and an "arid" temperature constraint.
  - No corrections for existing ETkit methods (ETkit had no PT-JPL).
- **Tan et al. (2023), AFM 336, 109478:** text and appendix read.

### PT-JPL (`aet.pt_jpl`, Fisher et al. 2008)

- **Terms:** T = α(1−f_wet) f_g f_T f_M ε R_n,c; E_s = α(f_wet + f_SM(1−f_wet)) ε (R_n,s − G);
  E_i = α f_wet ε R_n,c.
- **Partitioning:** ε = Δ/(Δ+γ); R_n,s = R_n·exp(−0.6 LAI); LAI = −ln(1−fIPAR)/0.5.
- **Constraints:**
  - f_wet = RH⁴; f_SM = RH^(VPD/1 kPa); f_g = fAPAR/fIPAR (default 1);
  - f_M = fAPAR/fAPAR_max (default: maximum of the record);
  - f_T = exp(−((T_max − T_opt)/T_opt)²).
  - T_opt: T_max of the month where Rn·T_max·fAPAR/VPD peaks, computed from monthly means.
- **Deviations:**
  - The JPL code sets f_wet ≈ 0 below RH 0.7 (ECOSTRESS C3). ETkit keeps the published RH⁴.
  - ETkit runs on daily means instead of instantaneous values, and takes fAPAR directly; NDVI is
    optional (not kept).
- **Bug found while testing (my own):** T_opt from the mean of daily ratios picked arbitrary
  months, because VPD → 0 on humid days. Fixed by using the ratio of monthly means.
- α is a free parameter for `fit`.

### PT-JPL-SM (`aet.pt_jpl_sm`, Purdy et al. 2018, after the JPL code)

- **Soil term:** f_REW = (θ−θ_wp)/(0.7 θ_fc − θ_wp).
- **Canopy term:** f_M → f_TRM = (1−RH_SM) f_M + RH_SM f_TREW, with RH_SM = RH^(4(1−θ)(1−RH))
  and canopy-height-scaled f_TREW.
- ET is capped at PT PET.
- **Unit issue:** p = 1/(1+PET) − 0.1/(1+h) receives PET in W m-2 in the JPL code, which makes
  p ≈ −0.1/(1+h). ETkit uses mm d-1, which gives p = 0.1–0.5, like the FAO-56 depletion
  fraction. **Open:** check the unit in Purdy et al. (2018).
- θ_fc, θ_wp default to the 95th/5th percentiles of the SWC record.

### Optimality ET (`aet.tan2023`, `aet.pmodel_gpp`)

- **Chain:**
  1. χ = Γ*/c_a + (1−Γ*/c_a) ξ/(ξ+√VPD), ξ = √(β(K+Γ*)/(1.6η*)), β = 146;
  2. GPP = φ0 I_abs m √(1−(c*/m)^(2/3)) β(θ), with c* = 0.41 and
     φ0 = (0.352+0.021T−0.00034T²)/8;
  3. G_s = 1.6 GPP/(c_a(1−χ));
  4. λT = (Δ·fAPAR(R_n−G) + ρc_p VPD g_a)/(Δ+γ(1+g_a/G_s)), with g_a = u/208;
  5. ET = T/(T:ET).
- **Appendix constants**, which differ from Stocker et al. (2020):
  - Γ*25 = 4.22 Pa with ΔH 27,056 J mol-1;
  - η* = exp(580(1/(T−138) − 1/160));
  - Kc25 = 40.41 Pa with ΔH 64,805.5 J mol-1;
  - Ko25 = 27,480 Pa with ΔH 36,164 J mol-1 (labelled "ΔH_Kc" twice in the paper, a typo);
  - β(θ) = q(θ−0.6)²+1 below θ = 0.6, with β0 = 0.733·ET/PET.
- **Ambiguities:**
  - The text extraction of eq. 6a reads "[1−(c*/m)]^(2/3)". ETkit uses Wang et al. (2017):
    √(1−(c*/m)^(2/3)).
  - The VPD unit is given as hPa in the PM text but Pa in eq. 5. ETkit uses consistent SI units.
  - T:ET (eq. 8) gives SWC in m3 m-3, for which the coefficient −0.0029 is negligible. ETkit keeps
    it as published, clipped to [0.1, 1] (the clip is not in the paper).
  - G_s uses the 24-h mean GPP flux (weekly means, as in the paper).
- **ICOS inputs** (new `etc_l2` columns):
  - `ppfd` [mol m-2 d-1];
  - `fapar` = 1 − (PPFD_OUT + PPFD_BC_IN)/PPFD_IN, from one below-canopy sensor, smoothed with a
    15-day median in the notebook;
  - `co2` [µmol mol-1].

### DE-Tha check (2021–2026-08, tower ET with EBC; notebook 13)

- **Inputs:** fAPAR 0.88 (0.29–0.95), CO2 425 ppm, LAI from fIPAR ≈ 4.4.
- **Uncalibrated:**

  | model | tower months [mm a-1] | weekly KGE | bias |
  |:--|:--|:--|:--|
  | tower (measured) | 473 | | |
  | PT-JPL | 796 | 0.31 | +68 % |
  | PT-JPL-SM | | 0.33 | +65 % |
  | Tan et al. 2023 | | 0.69 | −9 % (monthly KGE 0.75) |
  | pm_fao56 (reference PET) | | 0.30 | +82 % |

  - PT-JPL components: T 600, E_i 153, E_s 42 mm a-1.
- **Why PT-JPL is high:**
  - PT PET over the dark canopy is 911 mm a-1.
  - f_M ≈ 1 for an evergreen canopy, f_T ≈ 1.
  - f_wet = RH⁴ averages 0.38 (mean RH 73 %), so a large interception share arises with or
    without rain.
  - Only 7 % of R_n reaches the soil.
- **PT-JPL-SM ≈ PT-JPL** here: the soil terms act on a small flux.
- **α calibrated 2021–2023, tested 2024–2026:** α = 0.71 for both. Daily KGE 0.70/0.71, monthly
  0.76/0.78, bias ±3 %.
- **Tan et al. 2023:**
  - Summer GPP ≈ 8.8 g C m-2 d-1, χ ≈ 0.72, G_s ≈ 2.9 mm s-1.
  - Eq. 8 always gives T:ET > 1 (median 1.19), so ET = T. The empirical partition does not
    resolve dense canopies.

## PM-JPL, STIC, TSEB-PT and method navigation (2026-11-27)

### Implementations

- **Licences:** pyTSEB is GPL-3 and STIC-JPL carries no licence, so no code was copied. Equations
  were re-implemented from the papers, with the JPL code read only for checking.
- **`aet.pm_jpl` (MOD16, Mu et al. 2011):**
  - The BPLUT comes from JPL `mod16.csv` (IGBP classes; ENF: CL 0.0032 m s-1,
    T_min open/close 8.31/−8 °C, VPD open/close 650/3000 Pa).
  - Wet canopy, transpiration and soil are separate PM terms; f_wet = RH⁴ for RH ≥ 0.7;
    the soil term is scaled by RH^(VPD/200 Pa) (unit as in the JPL code).
  - One pass per time step; MOD16 itself runs day and night separately.
- **`aet.stic`** (Mallick et al. 2014 closure, 2015 moisture term):
  - T_sd from linearised saturation curves, then surface moisture M and the vapour pressure e_s;
  - closure for EF, g_A and g_S; λE from PM.
  - Not included: the JPL empirical switches for sparse or dry surfaces, and the e₀* iteration.
- **`aet.tseb_pt`** (series version, Kustas & Norman 1999):
  - Priestley-Taylor start; α lowered in steps of 0.1 until λE_s ≥ 0;
  - MOST stability (Businger-Dyer); R_x, R_s and wind attenuation as in K&N 1999;
  - R_n split R_n,s = R_n exp(0.9 ln(1−f_c)), G = 0.35 R_n,s (Norman 1995).
- **`forcing.icos.etc_l2_hh`:**
  - half-hourly forcing and fluxes, no gap filling;
  - rates in ETkit's daily units, so the same functions run on half-hours;
  - T_surf from LW_OUT/LW_IN with ε = 0.98.
- **Navigation:** `et.catalogue()` gives a table (inputs with units, time step, parameters,
  output) and `et.info(name)` a sheet for one method. Units come from `forcing.standard.COLUMNS`
  and `ATTRS`.

### DE-Tha, half-hourly 2021–2026-08 (uncalibrated)

Bias against LE × daily EBC ratio:

| model | half-hourly KGE | bias | daily KGE | bias |
|:--|:--|:--|:--|:--|
| STIC | 0.18 | +100 % | 0.26 | +88 % |
| TSEB-PT | 0.13 | +136 % | 0.16 | +125 % |
| PM-JPL | 0.47 | +56 % | 0.53 | +50 % |
| PT-JPL run half-hourly | 0.16 | +117 % | | |

- PT-JPL is +109 % daily when run half-hourly, against +68 % from daily means. Clipping LE ≥ 0
  in each half-hour (54 % of half-hours have R_n < 0) raises the daily sum: an aggregation effect.
- **Why the thermal models are high here:** midday in summer, H = 264, LE = 118 and
  R_n − G = 540 W m-2 (medians).
  - The tower closes only 70 % of the energy balance at midday, and canopy storage is missing.
  - T_s − T_a is only 1.0 K (IQR 0.5–1.5) with r_a ≈ 7.5 s m-1, so ±0.5 K of radiometer error
    is about ±100 W m-2 of H.
  - Both models close R_n − G by construction and put the gap into LE.
  - This is a known limit of thermal methods over tall, rough forest. No tuning was done.

## Driver importance and interactions per time scale (notebook 11, 2026-11-27)

### Method (`et.inspection`)

- **`scale_components`:** nested calendar-block means split a series into components that add up
  to it.
  - Half-hourly data: diurnal (deviation from the day), day-to-day (deviation from the month), mean
    seasonal cycle (per calendar month) and anomalies (month − climatology).
  - Block means are exact projections; an earlier running-mean version leaked between components
    (a test caught it).
- **`variance_cascade`:** variance share per component.
- **`scale_importance`** (model view): remove one driver's component, rerun the model, and take
  the lost share of the output's variance at that scale, S = Var(y_c − y'_c)/Var(y_c).
  - Pairs give interactions, I = S_jk − S_j − S_k.
  - Dependent inputs are kept consistent: tmax/tmin move with tmean, RH from ea and T, sunshine
    with radiation.
  - Humidity driver: vapour pressure ea, because RH is mechanically tied to T.
- **`observed_importance`** (data view): LightGBM per component, trained on the first 2/3 and
  tested on the last 1/3.
  - Reported: test R², R² loss under permutation, and pair interactions from joint permutation
    (same definition as the model view).
  - SHAP was not used: numba refuses NumPy 2.5 in the course venv.
  - The seasonal cycle is excluded: it repeats every year, so it is trivially predictable and its
    drivers are collinear and cannot be told apart.
- **`seasonal_lags`:** lag of the best correlation between the climatological cycles of ET and
  each driver.

### Results

- **Chemnitz, 35 models, model view:**
  - Each method responds to what is in its formula.
  - Buckets add precipitation at the slow scales.
  - CR methods respond strongly to humidity.
  - In PM and the bucket, T and ea are strongly redundant (I ≈ −0.7 to −1, they act through VPD);
    radiation × T is synergistic (+0.3).
- **DE-Tha (spruce, 2021–26) and DE-RuS (crop, 2019–26), half-hourly ET, data view:**
  - **Variance of ET:** diurnal 72–74 %, day-to-day ≈ 6 %, seasonal cycle 17–18 %, anomalies
    2–3 %. Radiation has the same profile (80 % diurnal); T and ea vary mostly seasonally; SWC
    seasonally and in the anomalies.
  - **Test R²:** diurnal 0.62 (Tha) / 0.80 (RuS), day-to-day 0.28 / 0.54. Anomalies are not
    predictable (R² < 0), as 5–7 years are too short.
  - **Information:** radiation carries almost all of it at the diurnal and day-to-day scales. T
    and humidity add little beyond radiation. Interaction T × radiation +0.24 at the crop site
    (diurnal).
  - **Timing:** the ET seasonal cycle lags radiation by 12 (Tha) / 4 (RuS) days and leads T by
    17/28 and ea by 28/42 days. SWC is anti-correlated (r = −0.72/−0.85 at lag 0).
  - **Correlation with the tower:** rises with the averaging window (half-hour → season) for PT
    and STIC (≈ 0.8 → 0.95); KGE does not, because biases remain.
- **Interpretation:**
  - At the fast scales ET is radiation-limited and the models' temperature sensitivity is
    largely borrowed from radiation.
  - The seasonal cycle follows the sun (and phenology at the crop site).
  - Information beyond radiation sits in the slow components (soil water, vegetation state),
    which these short records cannot resolve statistically.

### Other

- `forcing.icos.fluxnet_hh` reads the FLUXNET HH product (DE-RuS: LE_CORR, GPP_NT_VUT_REF,
  SWC_F_MDS_1–5).
  - Coordinates of DE-RuS, checked against ICOS Carbon Portal metadata (2026-12-01):
    50.865906 N, 6.4471445 E, 106 m (an earlier 103 m was wrong).
- TSEB-PT: z/L clipped to [−2, 1] (Businger-Dyer range); without the clip, ln_m < 0 in strongly
  unstable air over the rough canopy.
- **Notebook execution:** the earlier "hangs" of notebook 11 (up to 70 min) were lost kernel
  replies in nbconvert, with kernel and client both idle, not computation. The notebook runs in
  about 2 min. Always execute with `--ExecutePreprocessor.timeout=300`.

## Review of the documentation and fixes (2026-12-01)

Two reviewers (hydrometeorological experts: provider/maintainer and user perspective) read the
documentation, ran the workflows, answered each other's reports and agreed on a joint list.

### DOIs

- All DOIs in `etkit_references.bib` were checked against Crossref (title and year) and doi.org.
  - 40 DOIs are correct, and the ICOS DataCite DOI resolves.
  - Added: Morton 1983a,b, McNaughton & Black 1973, Boesten & Stroosnijder 1986.
  - All 88 citation keys used in the code exist.
- pyet's upstream Zotero library: `hargreaves_estimating_1982` points to a 1983 *Discussion*. The
  correct DOI is 10.1061/JRCEA4.0001390; this has to be fixed upstream.
- ICOS datasets: per-file citations from Carbon Portal metadata were added (4 bib entries).

### Fixes

- **KGE arguments were swapped** in notebooks 11 and 13 (obs passed as sim). All KGE values in those
  notebooks and in log entries before this date are wrong; r and bias are not affected.
- **Haude:** registry inputs now say 14:00 values; caveat shown by `info`; `haude_daily`'s label states
  it was fitted to DWD's AMBAV output.
- **Wind:** the ICOS and FLUXNET readers convert to 2 m when `wind_height` is given and keep `wind_z`.
  `tseb_pt` takes `wind_z`. The schema text is corrected.
- **Precipitation** from the half-hourly readers is a rate in mm d-1, like every other flux.
- `forcing.call` rejects latitude in degrees.
- `PET`/`AET.predict` return a Series and warn on a time-step mismatch with the method.
- Palmer, scPDSI, SPI and SPEI warn when monthly input looks like mean rates instead of totals.
- **`inspection.consistent`:** dependent inputs (tmax/tmin, rh↔ea, n↔rs) are kept consistent inside
  `scale_importance` and `elasticity`. Elasticity reports temperature once. The S range (it can
  exceed 1) is documented.
- **Registry:**
  - `tseb_pt` is kind AET;
  - `pm_jpl` gets a fittable `cl_scale`;
  - missing references added (Walter 2000, Willmott 1985, Bouchet 1963);
  - `get` resolves function names;
  - `info` shows aliases and caveats, without Sphinx markup.
- **`tan2023`:** optional aerodynamic conductance `ga`; documented that u/208 is a grass value.
- **`downscale.to_subdaily`** (new): daily → sub-daily with cos-zenith (default) or sine shape, daily
  mean conserved, optional night share.
  - Against half-hourly towers: r = 0.955 for radiation at both sites; for ET r = 0.91 at DE-RuS
    (peak time matches) and 0.86 at DE-Tha.
  - The forest peaks at 09:30, earlier than the sun, because of morning evaporation of intercepted
    water and dew and afternoon stomatal closure.
  - Night ET is 5–9 % of the daily total; `night_fraction=0.05` improves the fit.
- **README:** quickstart without download, units and conventions table, method decision guide, data
  and licences section, corrected examples and claims.
- **Demo app:** `app/etkit_app.py`.

### Open (decision or larger work)

- The Sphinx pages, `CITATION.cff`, pyproject, LICENSE and PLAN.md were still pyet's or outdated; done on
  2026-12-10, see "Clean-up" at the end of this file.
- Caveats that live only in this log should move into the docstrings: Granger-Gray constants, Feddes
  defaults, Kuzmin wind height, `shokri_or` factor 4, SPEI Pearson III, index NaN filling.

## Drought indicators: screening and additions (2026-12-09)

### Screening

Sources: PyDRGHT (github.com/TerziTB/PyDRGHT, MIT), climate_indices 3.2
(github.com/monocongo/climate_indices, BSD-3), the JRC list of EDO/GDO indicators, and the Australian
DroughtMonitor script (github.com/Laura-Guillory/DroughtMonitor, no licence file). Formulas were
written anew from the papers; no code was copied.

| indicator | source | decision |
|:--|:--|:--|
| CDI-v2 [cammalleri_revision_2021] | EDO | **added**: `compute_cdi`, `cdi` |
| Australian CDI [guillory_drought_2023] | DroughtMonitor | **added**: `percentile_cdi` |
| MSDI, empirical [hao_nonparametric_2014] | PyDRGHT | **added**: `msdi` |
| SSMI, SGI, SSFI [bloomfield_analysis_2013] | PyDRGHT | **added** as one rank-based function, `standardized` |
| EDI [byun_objective_1999] | climate_indices | **added**: `edi` |
| drought events (run theory) [mckee_relationship_1993] | PyDRGHT | **added**: `events` |
| log-logistic SPEI [begueria_standardized_2014] | PyDRGHT | **added**; Pearson III stays the default |
| SMA, fAPAR anomaly | EDO | covered by `dekadal_anomaly` |
| SPI, SPEI, scPDSI, EDDI, RDI | both packages | already in ETkit |
| PNI, RAI, CZI, deciles | PyDRGHT | not added: precipitation only, superseded by SPI |
| copula MSDI, TSDI, frequency analysis | PyDRGHT | not added: many parameters for short site records |
| LFI (low flow) | EDO | not added: ETkit has no discharge |
| HCWI (heat and cold waves) | EDO | not added: the factsheet with its definition is offline (404) |
| RDrI-Agri, seasonal forecast | EDO/GDO | not added: need exposure data or forecasts |
| fire, flood, energy indices | climate_indices | not added: out of scope |

### CDI-v2: choices (ETkit's default is v4.1 since 2026-12-10, see the end of this file)

- The stage table is Fig. 4 of the paper (an image), read by eye and tested cell by cell for every
  previous stage.
- The paper leaves three points open:
  - after 4 dekads of temporary recovery, ETkit gives the stage that a full return to normal would give;
  - a dekad uses the SPI of its own month (hindsight); `spi_lag=1` gives the real-time version;
  - dekads with missing input are NaN and the event continues after the gap.
- Soil moisture: EDO converts it to the SMI first. If wilting point and field capacity are constant, the
  SMI is linear in soil water and the z-score is unchanged, so ETkit takes soil water directly.
- Only dry precipitation can start an event. Heat-driven droughts are found late or not at all.

### Checks

- **EDI** against climate_indices 3.2 (40 synthetic years): r ≥ 0.999, largest difference 0.09. The
  remaining difference comes from the 5-day smoothing of the mean, which is in the paper and not in theirs.
- **Log-logistic SPEI** against PyDRGHT's parameter formulas: identical to 1e-12.
- **CDI, Dresden-Klotzsche 1991–2026** (soil water from the calibrated lascam bucket, no fAPAR):
  April–October dekads in drought: 2003 100 %, 2020 90 %, 2019 and 1992 71 %, 2022 and 2023 62 %. 2015 is
  not detected.
- **CDI, DE-Tha 2021–2026** (measured soil water and fAPAR): 2022 gives watch in May and alert from June
  to September. Alerts in wet winters and into summer 2023 are artefacts: fAPAR of an evergreen canopy
  barely varies, so its z-score shows noise and drift of one sensor; the baseline is 5–6 years. The CDI
  is **not validated** at this site.
- **Correlation with the measured soil-water anomaly at DE-Tha:** SPEI-3 (log-logistic) 0.61, SPI-3 0.59,
  EDI 0.52, percentile CDI 0.47, MSDI 0.31, bucket storage alone 0.29. The two combined indices that use
  the bucket inherit its weakness.

### Bugs fixed (inherited from the course code)

- **SPI and SPEI filled missing precipitation with 0**, so a data gap became a drought: one missing June
  turned SPI-3 from −0.67 into −2.82. Every window that contains a missing month is now NaN.
- **Gamma SPI was NaN in months with exactly zero rain**, the driest case. It is now the probability of zero.
- scPDSI and `palmer_water_balance` filled gaps with 0 as well: fixed 2026-12-10, see the end of this file.

## Focus on the meta-analysis; Schymanski & Or (2017) (2026-12-09)

Guiding idea (C. Jackisch): ET is situational. It depends on water supply, energy, atmospheric demand
and atmospheric transport, and Penman-type equations carry only part of that physics.

### Schymanski & Or (2017, doi:10.5194/hess-21-685-2017)

- **Claim:** a planar leaf exchanges sensible heat on both sides, the Penman-Monteith (PM) equation
  counts one. In wind-tunnel tests without short-wave radiation PM gave up to about 50 % too little
  latent heat. The error changes sign with radiation and temperature.
- **Where the error enters:** in Monteith's step to the leaf. Penman's wet-surface equation is
  consistent for a one-sided surface (soil, water). Penman's own limits are others: Δ taken at air
  temperature, and net radiation treated as independent of surface temperature.
- **Main consequence for ETkit:** calibrated resistances can hide the error, but the *sensitivities*
  to the atmosphere stay wrong. So methods should be judged by sensitivity, not by fit alone.
- **In the code:** pyet's `pm` already has the correction as `a_sh`, `a_s` (default 1, 1 = PM; 2, 1 =
  leaf with stomata on one side). The long-wave feedback (their Rlin) is not included. Do not set
  `a_sh=2` with FAO-56 resistances: those were fitted to the one-sided form.

### Exploratory checks (scratch code, not in the repository)

**PM sensitivities.** DE-Tha, May–Sep, 321 days without rain, forest aerodynamic resistance, r_s
constant and fitted so that mean ET equals the tower's, soil heat flux neglected:

| form | elasticity to Rn | to wind | per K (ea fixed) | KGE |
|:--|--:|--:|--:|--:|
| PM | 0.31 | −0.13 | 10.3 % | 0.19 |
| corrected, a_sh=2, a_s=1 | 0.18 | −0.05 | 11.6 % | 0.10 |

Same mean ET, different sensitivities, as the paper predicts. The correction does not improve the fit
here; a big leaf with constant r_s is too crude to decide which is right.

**Four controls in observed ET.** Partial correlations, May–Sep days without rain, 5–95 % month bootstrap:

| | DE-Tha, all | DE-Tha, dry soil | DE-RuS, all | DE-RuS, dry soil |
|:--|:--|:--|:--|:--|
| energy (Rn) | 0.44 [0.29, 0.54] | 0.43 [0.24, 0.59] | 0.58 [0.45, 0.68] | 0.63 [0.47, 0.77] |
| demand (VPD) | 0.18 [0.06, 0.35] | 0.40 [0.24, 0.61] | 0.15 [−0.02, 0.32] | 0.18 [−0.04, 0.40] |
| transport (wind) | 0.05 [−0.08, 0.16] | 0.22 [0.07, 0.38] | −0.11 [−0.22, 0.04] | −0.05 [−0.20, 0.17] |
| water (soil water) | 0.05 [−0.13, 0.48] | 0.75 [0.56, 0.83] | 0.24 [0.00, 0.46] | 0.27 [−0.12, 0.59] |

- Averaged over all days, soil water at DE-Tha looks irrelevant; on dry soil it is the strongest
  control. This is the pattern the situational idea predicts.
- **Not robust:** with the mean seasonal cycle removed (and classes taken from the anomalies) the
  DE-Tha value turns to −0.51. No day of the dry summer 2022 passes the filter. At DE-RuS the pattern
  is not significant.
- Only energy is a clear control at both sites. Wind is weak or absent. Both sites are humid and
  temperate and cannot test the transport control.
- **Conclusion:** the idea is plausible but not shown by our data yet. It needs sites where the
  controls differ.

## Soil water as the gate of ET: first test (2026-12-09)

Hypothesis (C. Jackisch): soil water is the prerequisite for much of ET. `inspection.water_gate` fits
ET/reference = level of the calendar month − slope · max(threshold − soil water, 0). The monthly levels
keep season and phenology from passing as a soil-water effect. The skill is computed in years the fit
has not seen. Reference: Priestley-Taylor with measured Rn. Days: May–Sep, < 0.5 mm rain on the day and
the day before. Analysis run as a scratch script; the function is in the package.

### Is there a gate?

| | threshold [vol-%] | 5–95 % | skill in unseen years | days below |
|:--|--:|:--|--:|--:|
| DE-Tha, mean of 4 levels, 369 days, 6 years | 6.1 | 5.9–6.4 | 0.32 | 53 % |
| DE-RuS, mean of 5 levels, 450 days, 8 years | 19.0 | 17.6–33.8 | 0.06 | 13 % |

- **DE-Tha: yes.** Every single level gives 5.9–6.4 vol-% and skill 0.27–0.31. The result holds with
  uncorrected ET, without 2022 and with VPD in the regression (slope 0.205 → 0.170 per vol-%). So it is
  not only dry air.
- **DE-RuS: not shown.** The threshold is uncertain and the skill is close to 0; at single levels it
  can be negative. Crop rotation and deep, loamy soil are plausible reasons, untested.

### What controls ET on either side (DE-Tha)?

Partial correlations with tower ET, month means removed, 5–95 % month bootstrap:

| | below (153 days) | above (152 days) |
|:--|:--|:--|
| water | **0.71** [0.50, 0.79] | −0.10 [−0.26, 0.24] |
| energy | 0.20 [0.02, 0.36] | **0.39** [0.26, 0.51] |
| demand | 0.38 [0.27, 0.52] | 0.36 [0.27, 0.45] |
| wind | 0.14 [−0.01, 0.30] | 0.14 [0.01, 0.28] |

The threshold and these values come from the same days. RH is missing for all of 2022, which is therefore
not in this table. This replaces the exploratory table above: the sign change seen there came from
sorting days by their anomaly from the month instead of by actual soil water.

### Which methods reproduce it (DE-Tha)?

Slope of ET/PT below 6.1 vol-% (tower 0.22 per vol-% in 2024–26); buckets calibrated to tower ET
2021–23, tested 2024–26:

| method | slope | ET/PT above threshold | ET/PT below 5 vol-% |
|:--|--:|--:|--:|
| **tower** | **0.22** | **0.47** | **0.28** |
| linear buckets evap_3, evap_7 | 0.27 | 0.58 | 0.28 |
| bucket evap_11 | 0.40 | 0.63 | 0.20 |
| bucket evap_5 | 0.07 | 0.49 | 0.40 |
| bucket lascam | 0.05 | 0.49 | 0.43 |
| pt_jpl_sm | 0.05 | 0.89 | 0.86 |
| pt_jpl | 0.04 | 0.90 | 0.89 |
| pm_fao56 | −0.04 | 0.95 | 1.07 |

- The atmosphere-driven methods do not see the gate. FAO-56 goes up when the soil dries. For a
  *potential* rate that is correct; it is wrong to read it as ET.
- PT-JPL-SM takes measured soil water and still hardly reacts (default wilting point and field capacity).
- lascam fits the mean best but misses the response in the test years: fit is not response.

### Limits

One site carries the result. A correlation with soil water in the top metre cannot separate it from
unmeasured stores, and ET also draws the soil down. Next: DE-Tha 1996–2026 and SN-Dhr.

## Soil-water gate on the long records (2026-12-10)

Five FLUXNET products [fluxnet_tha_2026, fluxnet_dhr_2026, fluxnet_rus_2026, fluxnet_aws_2026,
fluxnet_amo_2026], daily, days with < 0.5 mm rain (also the day before) and ≥ 50 % measured LE.
Reference: Priestley-Taylor with measured Rn. **This section supersedes the DE-Tha numbers of 2026-12-09
as evidence beyond 2019–2025.**

| site | water measure | threshold (5–95 %) | skill in unseen years | verdict |
|:--|:--|:--|--:|:--|
| SN-Dhr, Sahel, all year, 11 years | level 1 [vol-%] | 7.7 (6.8–8.3) | 0.42 | **gate** |
| SN-Dhr, Jul–Oct only (uncorrected ET) | level 1 | 6.9 (5.9–8.1) | 0.41 | **gate** |
| DE-RuS, crop, 15 years | level 1 | 11.2 (10.0–15.4) | 0.16 | gate, weaker (one sensor level) |
| DE-Tha 2019–2025 | level 2 | 6.3 (5.9–6.5) | 0.30 | **gate** |
| DE-Tha 1997–2017 | level 2 | 12.4 (7.8–18.5) | 0.02 | not shown |
| UK-AMo, peat, 6 years | levels 1–4 | – | < 0 | no gate, as expected where it is wet |
| CH-Aws, alpine, Makkink as reference | level 1 | – | 0.00 | no gate found, weak data |

- **DE-Tha's soil water is not one record.** The May–Sep median of level 2 drops from 12–23 to 5–6 vol-%
  in 2019, when the sensor set-up changed; a drift from 2007 to 2013 is also likely. Pooled results over
  1996–2026 are meaningless and no pooled threshold is given. The 1997–2017 result can mean no gate or
  a bad sensor.
- **Sensor-free check at DE-Tha:** median June–August ET/PT is 0.37 in 2003, 0.45 in 2015, 0.43 in 2018,
  0.32 in 2020, 0.43 in 2022 and 0.44 in 2025, against 0.55–0.80 in most other years. With rain of the
  previous 90 days as water measure the gate has skill 0.16 over 31 years, 0.08 in 1997–2017 and 0.11 in
  2019–2025: water matters in the drought years, also before 2019.
- **SN-Dhr, the clearest case:** January–May, Rn 3.6–7.1 MJ m-2 d-1 and VPD 2.7–3.5 kPa, yet ET is only
  0.2–0.3 mm/d; September, with Rn 10.2 and the *lowest* VPD (1.0 kPa), gives 3.7 mm/d. Demand and ET run
  opposite. The gate includes the vegetation: grass grows and dies with the water.

Controls on either side (threshold from odd years, partial correlations in even years, month means
removed, 5–95 % month bootstrap):

| | water, below | water, above | energy, below | energy, above |
|:--|:--|:--|:--|:--|
| SN-Dhr (all year) | 0.32 [0.12, 0.50] | −0.03 [−0.19, 0.17] | 0.46 [0.35, 0.58] | 0.76 [0.60, 0.83] |
| DE-RuS | 0.50 [0.29, 0.60] | −0.25 [−0.42, 0.09] | 0.53 [0.37, 0.64] | 0.60 [0.50, 0.65] |

At SN-Dhr within July–October the water effect below the threshold is 0.15 [−0.01, 0.39], not clear.

### Data decisions

- **Dropped:** CH-Aws (no net radiation except half of 2010–11) and UK-AMo (no energy-balance-corrected LE,
  soil water 2014–2019 only). Proposed instead: IT-Tor (2160 m) and FR-FBn (Mediterranean, windy). Their
  station metadata list four-component radiation, soil heat flux and soil water; completeness over the
  years can only be seen in the files.
- **Parquet:** `analysis/flux_to_parquet.py` writes daily files for the usable sites to
  `docs/examples/data/flux/` (3 sites, 2.5 MB, from 484 MB of zips). Citation and licence are in `df.attrs`.
  Values are means of all half-hours, gap-filled ones included; `le_measured` gives the measured share.
- The portal lists Tagesson, Merbold and Coyle twice; the duplicates were removed from the BibTeX.

### Torgnon and Font-Blanche added (2026-12-10)

Same method, June–September, files [fluxnet_tor_2026, fluxnet_fbn_2026].

| site | ET | water measure | skill in unseen years | verdict |
|:--|:--|:--|--:|:--|
| IT-Tor, 2168 m, 18 years | corrected | soil water level 2, threshold 19.7 (18.7–21.1) vol-% | 0.17 | weak gate |
| IT-Tor | corrected | level 1 | 0.01 | not shown |
| IT-Tor | uncorrected | level 2 | 0.06 | hardly shown |
| FR-FBn, 17 years | uncorrected | rain of the previous 30 days | 0.41 | strong water control, no threshold |
| FR-FBn | uncorrected | rain of 60 / 90 days | 0.36 / 0.27 | same |

- **IT-Tor:** ET/PT (July–September) rises only from 0.88 in the driest fifth of days to 1.05 in the wettest.
  ET stays near the energy-set rate; water trims it. Starting the season in May removes the skill (0.06).
- **FR-FBn:** the fitted threshold sits at the upper end of the search range (95 % of days below it), so
  ET rises with rain throughout and there is no water-sufficient state to separate. The file has no soil
  water and no soil heat flux, hence no energy-balance-corrected ET.
- **Sites with soil water in order of skill:** SN-Dhr 0.42, DE-Tha 2019–2025 0.30, IT-Tor 0.17, DE-RuS 0.16.
  The gate is strongest at the driest site. Sites differ in season, sensor depth and record length, so this is an
  ordering, not a test.
- The portal's column list for a file is only a preview (it omits soil water even where present), and the station
  metadata list sensors, not the file's content. Availability is known only after download.

### Half-hourly data as Parquet (2026-12-10)

`analysis/icos_zip_to_parquet.py` turned the 12 ICOS zips (1.2 GB) into Parquet (0.4 GB). Every kept value was
compared with the zip (relative tolerance 1e-6, float32). Left out: the USTAR-threshold and uncertainty variants of NEE,
RECO and GPP. They can only be had by downloading again (handles in each file's `df.attrs["citation"]`).

## Methods and the four controls (2026-12-10)

`registry.controls()` says which of water, energy, demand and transport each method responds to: direct, by proxy,
via the PET passed in, or not at all; `et.info(name)` prints it. A test changes the inputs of every daily or monthly
method and compares. Of the PET methods none sees water. PT-JPL-SM with its default limits (5th and 95th percentile
of the record's soil water) sees only *relative* wetness; give it field capacity and wilting point.

## How ET responds to its controls, by situation (2026-12-10)

`inspection.control_response`: multiple regression of daily ET on soil water, Rn, VPD and wind, all as deviations from the
calendar month; result in % of mean ET per standard deviation of the control [5–95 %, resampling months].
Script: `analysis/et_controls.py`. Rain-free days, split at the soil-water threshold. The threshold of the odd years comes
from the even years and the reverse. FR-FBn: rain of 30 days instead of soil water, uncorrected ET; DE-Tha 2019–2025.

### Observed

| site | state (days) | water | energy | demand | transport |
|:--|:--|:--|:--|:--|:--|
| SN-Dhr, Jul–Oct | dry (397) | **+18** | **+23** | −12 | −3 |
| | wet (190) | 0 | **+18** | −6 | 0 |
| FR-FBn | dry (1340) | **+40** | +3 | +9 | **+15** |
| | wet (82) | +3 | +4 | +8 | +11 |
| DE-Tha | dry (288) | **+19** | +7 | +7 | 0 |
| | wet (169) | −3 | +10 | +9 | +2 |
| IT-Tor | dry (520) | +6 | **+19** | +10 | −1 |
| | wet (510) | −1 | **+19** | +10 | −2 |
| DE-RuS | dry (242) | **+21** | **+34** | −10 | −2 |
| | wet (668) | −7 | **+25** | −9 | +4 |

- **Water** matters below the threshold at all five sites and hardly above it.
- **Energy** dominates at the Sahel savanna, the alpine meadow and the crop, not at the two forests, where demand is as
  strong.
- **Demand changes sign:** positive at the forests and the alpine meadow, negative at the crop and in the Sahel. Stomata closing in
  dry air and dry vegetation bringing dry air are both possible; the regression cannot separate them.
- **Transport** (wind) is near zero except at FR-FBn. Wind adds no general increase.

### Methods on the same days

Response of methods (same unit) against the observed, RMS difference over sites and controls [%]:

| method | dry | wet |
|:--|--:|--:|
| buckets evap_7, lascam, evap_5 (on Priestley-Taylor) | 8.8–9.2 | 7.3–8.3 |
| Priestley-Taylor | 14.0 | 7.0 |
| Makkink | 14.8 | 6.5 |
| Granger-Gray | 14.9 | 8.8 |
| Penman | 15.1 | 6.9 |
| FAO-56 | 15.4 | 7.3 |
| Turc | 15.4 | 7.1 |
| Hargreaves | 16.5 | 9.0 |
| Brutsaert-Stricker (daily; meant for months) | 17.3 | 13.2 |
| Haude | 21.3 | 15.7 |
| McNaughton-Black (constant r_s) | 24.3 | 20.1 |

- **Wet: Priestley-Taylor, Makkink, Turc, Penman and FAO-56 differ little.** Dry: only the methods with a water store come near.
  It takes a water store, not a better atmosphere.
- **The atmosphere-driven methods have a fixed response, the observed one changes.** FAO-56 gives demand +9 to +13 and wind 0 to +11
  wherever it is applied; real ET ranges from −12 to +10 and from −3 to +15. This is the limit Schymanski & Or (2017) point to,
  seen from the data side: PM with a constant surface resistance cannot change the sign of its response to dry air.
- Haude and McNaughton-Black respond almost only to dry air; that is the wrong driver at all five sites.
- **Robust:** the order of buckets, then Priestley-Taylor, then the Penman line on dry days stays without FR-FBn, with uncorrected
  ET, and in the even years (buckets fitted on odd years). On wet days the order does change.

### Limits

Five sites, and no site is windy *and* wet. Correlated controls share their effect. Splitting at a fitted threshold favours a water response
below it; the cross-fit reduces but does not remove this. At FR-FBn rain is both the water measure and the buckets' input.
Priestley-Taylor-driven buckets and the observed response both use the same measured Rn. Methods are uncalibrated apart from the buckets, so only their
relative response is judged, not their level. Canopy wetness is not tested (rain days are left out).

## Wet and dry canopy, half-hourly (2026-12-10)

Script `analysis/et_wet_canopy.py`. Wet: ≥ 0.4 mm of measured rain in 2.5 h; dry: none in 24 h. Measured fluxes only, May–Sep
(IT-Tor Jun–Sep, FR-FBn all year). True LE lies roughly between measured LE (gas analysers lose signal in rain) and
the residual Rn − G − H (takes the whole closure gap). The three open-path sites measure only *after* rain.

Wet canopy, daytime [W m-2]; "Penman" has r_s = 0 and the tower's own aerodynamic resistance:

| site | LE – residual | H downward, wet / dry | Penman | its energy part | FAO-56 | Priestley-Taylor |
|:--|:--|:--|--:|--:|--:|--:|
| DE-Tha | 67–137 | 65 % / 15 % | 154 | 82 | 75 | 103 |
| FR-FBn | 131–161 | 46 % / 12 % | 228 | 118 | 107 | 148 |
| DE-RuS | 128–169 | 29 % / 23 % | 202 | 128 | 128 | 160 |
| IT-Tor | 138–154 | 16 % / 7 % | 184 | 130 | 123 | 163 |
| UK-AMo | 23–59 | 26 % / 12 % | 87 | 52 | 49 | 65 |

- **The air pays for evaporation from wet forest.** At DE-Tha sensible heat flows down in 65 % of wet daytime and 96 % of wet
  night half-hours. At night Rn − G is −6 W m-2, so Priestley-Taylor gives −5 where LE is positive (10 measured, 28 by residual);
  Penman gives 31, FAO-56 7. Nights are also downward when dry, so the daytime contrast is the evidence.
- **By day Penman with r_s = 0 is too high at all five sites**, above even the residual. The expectation that Penman works best on a
  wet canopy is not confirmed by day. A partly wet canopy is the plausible reason, but Penman stays at or above the mean LE with rain
  falling: DE-Tha 95 against 43–98. There it is inside the range; at UK-AMo (57 against 14–38) it is not.
- **Wind, by day, matters more when wet** [W m-2 per m s-1, wet against dry]. By measured LE: DE-RuS +20 / −2, FR-FBn +10 / +2,
  IT-Tor +9 / −3, but DE-Tha +3 / +5 and UK-AMo −1 / −1. By the residual the wet value is higher at all five. The LE result comes from
  open-path sites after rain, whose sensors dry faster in wind: possible selection.
- Night wind responses of the residual are large on dry canopies too (DE-Tha 11, wet 12), so they are no sign of wet-canopy evaporation.

## Thermal and fAPAR methods against observed responses (2026-12-10)

Script `analysis/et_controls_thermal.py`. Response to soil water on dry soil [% of mean ET per standard deviation]:

| site (days) | observed | STIC | PT-JPL | PT-JPL-SM | PM-JPL | TSEB-PT |
|:--|--:|--:|--:|--:|--:|--:|
| FR-FBn (1340) | +40 | +1 | | | | |
| DE-Tha (163) | +19 | 0 | +1 | +2 | +2 | 0 |
| IT-Tor (520) | +6 | +1 | | | | |
| DE-RuS (242) | +21 | +6 | | | | |

- **None sees dry soil well,** though surface temperature and humidity are meant to. STIC picks up about a third at DE-RuS. Means on dry days
  are far too high: STIC 5.3 against 1.1 mm/d at FR-FBn, 4.8 against 2.4 at DE-Tha; TSEB-PT 5.3 there.
- PM-JPL replaces soil water by dry air and overshoots: demand −17 at DE-Tha where real ET has +6.
- Both implementations have since been checked against reference code, see the end of this file: the result stands. Daily means include nights.

## Soil-evaporation physics: Or et al. (2013), Lehmann & Or (2024) (2026-12-10)

[or_advances_2013, lehmann_analytical_2024]; stage-2 rate already from [shokri_what_2011].

**What they say.** Stage 1: capillary flow keeps the surface supplied and evaporation follows the atmosphere while the surface dries;
it is *not* proportional to surface soil water. It ends when the drying front passes a characteristic depth L_C set by soil texture (sand
0.1–0.3 m, silt loam 0.6–0.8 m). Stage 2: vapour diffusion, set by the soil and hardly by the atmosphere. Above about 5 mm/d the rate falls
already in stage 1. Drainage after rain shelters water from evaporation, so small showers on dry loam lose the largest share.

**Consistency of ETkit's methods**

| method | verdict |
|:--|:--|
| `ritchie` | consistent: two stages, stage 2 independent of demand. Not: U is a fixed parameter instead of L_C; no drainage |
| `fao56_dual_kc` | consistent in form (REW/TEW); layer depth prescribed (0.1 m), no drainage during drying |
| `shokri_or` | stage-2 rate from this group; a factor 4 below the paper's own limits is unresolved |
| `boesten_stroosnijder` | partly: ΣE = β√ΣEp makes stage 2 depend on demand |
| `black` | no stage 1 |
| `evap_3`, `water_gate` | consistent in form: plateau, then decline |
| `evap_7`, `evap_5` | not consistent: proportional to storage from the first drop |
| `evap_19` (lascam), `evap_11` | between: curved, no plateau or only near saturation |
| PET methods | stage 1 only, by definition |

None has a texture-based threshold, the decline at high demand, or drainage competing with evaporation.

**Two predictions tested on our sites** (whole ET, vegetation included, so this is analogy and not proof):

| | SN-Dhr | DE-Tha | IT-Tor | DE-RuS |
|:--|--:|--:|--:|--:|
| skill, straight line in soil water | 0.41 | −0.29 | 0.10 | 0.00 |
| skill, plateau then decline | 0.48 | 0.30 | 0.17 | 0.16 |
| threshold, low / high demand [vol-%] | 8.1 / 7.3 | 5.9 / 5.9 | 20.1 / 19.4 | 11.6 / 10.3 |

- **Plateau: confirmed** at all four sites. ET is not proportional to soil water.
- **Threshold rising with demand** (expected from e = e0 K/(e0 + K)): **not found**; the ranges overlap everywhere.
- The negative response to dry air (SN-Dhr, DE-RuS) is not explained by that equation either: there e always rises with e0. The "Buckingham effect"
  (high demand breaks the capillary supply) would do it, beside stomata and dry vegetation.
- Transpiration draws from roots below L_C, so on vegetated sites the threshold is not L_C.

**Open:** predict each site's threshold from soil texture alone (their critical water content), without any ET data, and compare with the
fitted 6–20 vol-%. Needs the sites' soil texture.

## scPDSI: three bugs fixed (2026-12-10)

- **Fixed: missing rain was read as zero.** Three missing months (synthetic record) gave scPDSI −5.0 instead of −0.9 and a distortion
  of about a year. Gap months now count as average for the soil-water state, with a warning, and are NaN in the result. Same in
  `palmer_water_balance`.
- **Fixed: a record ending mid-year was padded to December with zero rain.** PDSI revises past months once a spell ends, so the
  invented drought leaked backwards. Without padding the last months are provisional, as in any PDSI. Complete records are unchanged.
- **Fixed: it was not the full scPDSI.** Wells et al. (2004) calibrate the climatic factor *and* the duration factors. The inherited code
  discarded its duration factors; the result used Palmer's 0.897 and 1/3. ETkit's output was identical to `climate_indices` 1.0.12 (see
  above), so that check could not reveal it. Duration factors, spells and scaling are rewritten; `pdsi` keeps Palmer's fixed factors.
  Implausible factors (short records) fall back to Palmer's, with a warning.
  - Reference: R package scPDSI 0.1.3 (from the CRAN archive, GPL; outputs compared, source not read), its data set Lubuge (1960–2016).
    Old code r = 0.905, mean difference 0.62; new code r = 0.996, 0.15. With the package's scaling of Z: r = 1.000, mean 0.003. The rest is the choice
    of the 2 % and 98 % values: ours follow the paper. Synthetic record: r = 0.978 (largest single difference 2.9, where the two differ on the
    spell a month belongs to), with the package's scaling 1.000.
  - DE-Tha (2021–2026-08, AWC 100 mm): scPDSI vs measured soil-water anomaly now 0.41–0.51 (was 0.48–0.52), still ties within ±0.15.
    Correct does not mean better here. Earlier scPDSI values in this file come from the old code. Notebooks 11 and 12 are rerun.

## Threshold from soil texture: DE-Tha (2026-12-10)

Texture at Tharandt (C. Jackisch): silty loess, about 15 % clay and 70 % silt, i.e. silt loam. Van Genuchten class parameters [schaap_rosetta_2001]
and Carsel & Parrish (1988), both quoted from memory, to be verified. Critical water content: θ at h = (1/α) m^−(1+m) (Lehmann & Or 2024).

| [vol-%] | Rosetta | Carsel & Parrish |
|:--|--:|--:|
| field capacity | 29.6 | 24.0 |
| critical water content, end of stage 1 | 21.7 | 26.0 |
| FAO-56 threshold, p = 0.5 / 0.7 | 19.1 / 14.9 | 17.2 / 14.5 |
| wilting point | 8.6 | 10.4 |
| **fitted gate, levels 1–4** | **6.1–6.4** | |

- **The fitted threshold lies below the wilting point of this soil,** and measured soil water since 2019 (99th percentile 14–20 at the four levels)
  never reaches field capacity. These readings do not fit a silt loam. Possible: sensors without soil-specific calibration, humus or stones around them,
  or other soil at the plots. The values before 2019 (May–Sep medians mostly 12–23) fit better.
- The soils have stones and cavities (C. Jackisch), which lowers the volumetric water content: with 40 % stones, all values in the table
  are × 0.6 (wilting point 5–6, critical 13–16). That makes the readings plausible; the fitted gate then lies near the wilting point.
- So 6 vol-% is a threshold of *these readings*, not of the soil. The gate (a decline, its timing, its skill) does not need the absolute scale.
- The texture prediction is **neither confirmed nor refuted**. Placed between the record's own dry and wet ends (about 4 and 17), the gate sits
  at 15–20 % of the range, i.e. FAO-56 p of about 0.8: late stress, as for deep roots rather than a drying soil surface.

## CDI v4.1 (2026-12-10)

`compute_cdi` and `cdi` follow the operational EDO version [edo_cdi_2026]; `version=2` keeps the paper's. Table 2a was read from the factsheet's
image and is tested cell by cell. What is new against v2:

- The table: recovery in half-unit steps (z ≤ −0.5: the stage stays; −0.5 to 0: temporary recovery, one dekad only); dry soil alone starts a warning
  unless rain is above normal (SPI-1 > 0.5 and SPI-3 > 0); dry soil with stressed vegetation starts an alert without dry rain.
- Masks: `snow` (soil and fAPAR ignored), `off_season` (fAPAR ignored); fAPAR below normal is ignored when SPI-1 > 1 (too wet).
- Choices where the table is unclear: its heading "!(SPI-1>0.5) AND (SPI-3>0)" is read as "not both"; after an alert with dry soil the three fAPAR
  steps apply whatever the rain. Not followed: EDO's 30- and 90-day SPI per dekad (here monthly), ERA5, LISFLOOD and satellite inputs.
- Dresden-Klotzsche, April–October dekads in drought, v2 → v4: 2018 57 → 57 %, 2019 71 → 86, 2020 90 → 90, 2022 62 → 76; 2015 is still missed.
  DE-Tha: alerts in 2022 are now June–August and December (v2: June–October, December). False winter alerts become fewer but remain. Not validated.

## STIC and TSEB-PT against reference code (2026-12-10)

- **TSEB-PT** against the pyTSEB fork of [renner_using_2019] (GPL; used as a reference, no code copied), half-hourly daytime data of May–September,
  identical net radiation in both. Bug fixed: α, lowered in one stability step, was never reset. Now λE r = 0.985 (DE-Tha, LAI 7; before 0.932) and ≥ 0.996
  (DE-RuS LAI 3, IT-Tor LAI 1–2, DE-Tha LAI 3); mean difference −8 to 0 W m-2. At LAI 7 the soil temperature is hardly determined (f_c = 0.97), so
  both codes are uncertain there. Not tested: the reference's own radiation scheme.
- **STIC** against the result table shipped with STIC-JPL 1.6.0 (1061 ECOSTRESS overpasses; data only, code not run): r = 0.71, after capping λE at the
  available energy by day, as there, 0.85; bias +24 W m-2. The rest is its iteration and empirical switches, which ETkit leaves out; its runs end at 30
  iterations without converging.
- **The weakness on dry surfaces is the method's.** Where towers measure λE below 10 % of the available energy, STIC-JPL's own table has 42 % (ETkit 54 %).
- The meta-analysis is unchanged: responses to soil water move by at most 1 point.
- pyTSEB 2.5.4 (PyPI) was not run.

## Time of day: does ET follow the sun? (2026-12-10)

`inspection.phase_lag` [renner_using_2019], script `analysis/et_phase_lag.py`. Shift of each flux against solar radiation [min], negative =
earlier; regression on radiation and its rate of change within the day. Days of `et_controls.py`, only measured LE, every method on the same
half-hours (> 50 W m-2). 5–95 % from resampling months. "dry − wet" gives the wet days the dry days' mix of calendar months.

| | FR-FBn | DE-Tha | IT-Tor | DE-RuS |
|:--|--:|--:|--:|--:|
| days dry / wet | 1327 / 82 | 268 / 149 | 514 / 500 | 238 / 664 |
| **ET observed, dry soil** | −50 [−61, −42] | −20 [−31, −13] | +8 [+7, +9] | +15 [+10, +18] |
| **ET observed, wet soil** | −11 [−18, −5] | −26 [−35, −18] | +8 [+8, +9] | +21 [+19, +22] |
| **dry − wet** | **−37 [−51, −23]** | +11 [−3, +27] | −1 [−2, 0] | **−6 [−10, −2]** |
| GPP, dry − wet | −7 [−17, −2] | +12 [−8, +32] | −4 [−7, −2] | −10 [−20, −4] |
| H, dry − wet | +5 [−2, +12] | +19 [+8, +30] | +3 [+1, +4] | +12 [+4, +18] |
| VPD, dry | +72 | +133 | +92 | +153 |
| Priestley-Taylor, dry | −1 | +1 | −2 | −4 |
| STIC, dry | −4 | 0 | 0 | 0 |
| TSEB-PT, dry (148 days) | | −1 | | |
| PM-JPL, dry (148 days) | | −15 | | |
| FAO-56, dry | +6 | +9 | 0 | +9 |
| Penman, tower ra, dry | +25 | +21 | +11 | +20 |
| Penman-Monteith, r_s constant over the day, dry | +22 | +39 | +6 | +21 |

- **Dry soil moves ET to the morning at two of four sites,** strongly at Font-Blanche. GPP goes earlier too and H later, as expected from stomata that
  close in the afternoon. No effect at Torgnon, whose dry days are only mildly dry; not resolved at Tharandt.
- **No method reproduces it.** Radiation methods (Priestley-Taylor, STIC, TSEB-PT) peak with the sun; methods with a VPD term peak after it, and later the
  larger that term. PM-JPL, where dry air closes the stomata, is the only one that goes the right way (−11 [−15, −6] dry − wet at Tharandt) but
  the observation there does not. A constant r_s misses Font-Blanche by 72 min.
- On **wet soil** real ET lags the sun by 8–21 min at the grassland and crop sites, between the energy-driven and the Penman-type methods.
- **Caution:** at Tharandt ET, H and GPP are all 17–50 min early in both states, which points to the tower (heat storage in the 28 m forest, footprint),
  not to soil water. The r_s of "constant r_s" comes from the measured LE of the same day. Font-Blanche has 82 wet days. The gate
  days differ from the matched months (FR-FBn 6, 8, 9).
- DATTUTDUT (Timmermans et al. 2015) was looked at and not added: it scales each pixel between the coldest and hottest of a thermal image.

## Clean-up (2026-12-10)

- **`pdsi` was wrong.** It still came from a second, inherited spell routine. With the routine rewritten for scPDSI and Palmer's fixed
  factors, `pdsi` agrees with the R package to 1e-6 (Lubuge, 684 months); before, r = 0.998 with single months off by up to 1.0. The old routine
  is gone. `scpdsi`, `phdi`, `pmdi`, `zindex` and Palmer's water balance are unchanged.
- **SPI, SPEI and the Z-index rewritten** in about a third of the code (`indices/drought.py` 1568 → 510 lines). Results agree to 1e-8 with the earlier ones,
  except SPI with the gamma distribution in months with zero rain: the share of dry months is now counted in the calibration years instead of over
  all rows including padding (difference up to 0.02).
- **Removed:** the low-level `spi`, `spei`, `scpdsi`, `scpdsi_from_mm` (use `compute_spi`, `compute_spei`, `compute_scpdsi`), DataFrames of several PETs
  as input (call once per column), the argument `freq` of `compute_scpdsi`, `aet.jpl.fapar_from_ndvi`, and pyet's documentation pages.
- **Tests:** two files inherited from pyet (`testfao56.py`, `testalternative.py`) were never run, because pytest did not find the names. They are, now;
  five of their 24 tests failed for a pandas reason only (float of a Series) and pass after the fix.
- **Bibliography:** the 32 entries that were downloaded from pyet's Zotero library at build time are now in `etkit_references.bib`.
- Figures use plotly's template "none" throughout.

## Comparing methods and data: importance and mutual information (2026-12-10)

Notebook 14. `inspection.mutual_information`: nearest-neighbour estimate [kraskov_estimating_2004], conditional form [frenzel_partial_2007], given as
100 (1 − exp(−2 MI)) [linfoot_informational_1957] after ranking. Days as in `analysis/et_controls.py`, minus the mean of the calendar month. Information about
measured ET on even years (buckets calibrated on odd ones). Importance: gradient boosting on five data series, odd years against even years
and the reverse, loss of R² when a series is shuffled.

- **The stations are examples** (C. Jackisch): first the methods and data series are compared, as the mean of the stations; station features second.
- 13 methods = 2.2 effectively independent ones (participation ratio of the rank correlations; stations 1.5–3.3). Stations agree on which
  methods are alike with rank correlations of 0.39–0.96.
- Information about measured ET, mean of the stations [%]: buckets 55–58, Priestley-Taylor 40, Brutsaert-Stricker 39, Granger-Gray 37, net radiation
  37, soil water 32, Makkink 26, FAO-56 25, Penman 24, Turc 23, Haude 22, Hargreaves 22, McNaughton-Black 21, dry air 21, temperature 15, wind 12. Chance: 2–10
  per station.
- Soil water adds to FAO-56 on dry soil 28–51 %, on wet soil 4–18 %; to the bucket 9–30 % and 4–9 %.
- Importance for measured ET (mean of SN-Dhr, FR-FBn, IT-Tor): net radiation 45, soil water 38 (29, 81 and 5; at FR-FBn it is rain), dry air 12, wind 3, temperature 1. At DE-Tha and
  DE-RuS R² ≤ 0.1, not interpreted.
- **Check:** uncorrected instead of energy-balance-corrected ET gives buckets 53–56, Priestley-Taylor 35, FAO-56 24, net radiation 33, soil water 33. The
  correction scales ET to Rn − G, so it was the first suspect for the weight of radiation; it explains 4–5 points of it.
