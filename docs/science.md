# Science notes

Running record of the science behind ETkit: which sources each module draws on, which
choices we made, and what was checked against what. BibTeX entries live in
`docs/references.bib`. Keys are given in [brackets].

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
  - T_ws is capped at T_a. **TODO:** confirm the primary reference for this cap (later CR papers by Szilagyi).
  - Days with Rn ≤ 0.1 MJ m-2 d-1 or E_Pen ≤ 0 return NaN, as in the course.
  - Check: Chemnitz (DWD 853), 1991–2026: SJ 468 mm a-1, FAO-56 ETo 702 mm a-1, P 730 mm a-1.

### Drought indices (`etkit.indices`)
scPDSI [wells_self-calibrating_2004, palmer_meteorological_1965], SPI [mckee_relationship_1993]
and SPEI [vicente-serrano_multiscalar_2010] were ported verbatim (a reimplementation of
`climate_indices`). scPDSI reproduces the course exactly.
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

### Open issue found in pyet (upstream)
`et.penman` defaults to `aw=1, bw=0.537`. Penman (1948) in SI units is f(u) = 2.626 + 1.381 u
(= 2.626 (1 + 0.536 u)), so the default aerodynamic term is about 2.6× too small:
−23 % PET on the test data. pyet's own tests pass `aw=2.626, bw=1.381` explicitly, so the
defaults are untested. ETkit keeps upstream behaviour for now; to be reported upstream.
