# Plan: scikit-style evapotranspiration package (fork of pyet)

Name: distribution `ETkit`, import `etkit`. Licence: MIT, inherited from pyet. Keep the pyet copyright notice.
Decisions (2026-11-27): local clone with `upstream` remote → pyet-org/pyet (GitHub fork added later as `origin`);
scikit-learn as an optional extra (`etkit[ml]`); core stays numpy/pandas/xarray.

## Goal
One package covering PET, E, T, ETact and drought indices. Every method carries
machine-readable metadata (family, parent, drivers, validity). The package can
rank driver importance and method validity against observations.

## Starting points
| Source | Take | Drop / dedupe |
|---|---|---|
| pyet (fork base) | 21 PET methods, meteo/rad utils, xarray support, tests, docs, `methods.xlsx` (driver table → registry seed) | – |
| course `et_drought.py` (2300 l) | Thornthwaite (pyet lacks it), Szilagyi-Jozsa CR-AET (+ `te_opt`), scPDSI, SPI, SPEI (incl. ensemble over PET methods) | FAO-56 helpers, PM, Hargreaves: PyETo copies already in pyet. Keep a test proving equality, then delete |
| course `dwd.py` (1000 l) | DWD station list/metadata/download, `_dwd_to_standard`, `_meteostat_to_standard`, `resample_DWD`, hourly `daylight` | `sunshine_to_radiation` (pyet `calc_rad_sol_in`), `Te_opt`/`ET_SzilagyiJozsa` aliases, ET wrappers (move to core) |
| MARRMoT `evap_1..23` (MATLAB) | port to vectorised Python (one-liners) | – |
| GERICS lexicon | method notes, validity, coefficient tables | formulas are images: take them from original papers |
| Burns et al. 2026 (HESS 30:4509) | evap_19 as default bucket ETact; their 5-class taxonomy; Q+AET objective | – |

Course files stay untouched. Later the course installs the package and `dwd.py` shrinks to a shim.

## Layout
```
src/etkit/
  pet/          forked pyet combination/radiation/temperature (+ new PET)
  aet/          bucket.py (MARRMoT evap_N), budyko.py, complementary.py, stress.py
  partition/    E, T, Ei: dual-Kc, Shuttleworth-Wallace, Ritchie/Black/Belmans, Gash/Rutter
  indices/      spi, spei, scpdsi          (scipy optional extra)
  forcing/      standard.py (names+units), dwd.py, meteostat.py   (requests/meteostat extras)
  utils/        pyet meteo_utils, rad_utils
  registry.py   method metadata + query
  estimators.py scikit-style wrappers
  inspection.py elasticity, sobol, permutation importance
tests/  docs/
```
Keep the forked module paths close to pyet so upstream fixes can still be merged (`git remote add upstream`).

## API
Two layers. Functional (pyet style, unchanged) plus a thin estimator layer on top.
```python
import etkit as et
f = et.forcing.dwd("Freiberg", start="2000-01-01")    # DataFrame/Dataset, standard names + units
et.pet.pm_fao56(**f)                                   # functional, as in pyet

m = et.PET("priestley_taylor", alpha=1.26)             # BaseEstimator: get/set_params, clone
m.fit(f, y=obs_et).predict(f)                          # fit = calibrate free params (alpha, Kc, p1, p2 …)
pipe = et.Pipeline([et.PET("pm_fao56"), et.AET("evap_19", smax=150)])
et.registry.query(family="radiation", needs={"tmean", "rs"})
et.inspection.elasticity(m, f)                         # dET/dX · X/ET per driver
sklearn.inspection.permutation_importance(m, f, obs_et)  # works because X = driver DataFrame
```
Subclass `sklearn.base.BaseEstimator`. That gives `clone`, `GridSearchCV` and
`permutation_importance` at no extra cost. Caveat: bucket models carry state
over time, so shuffling breaks the time order. Use a blocked or seasonal
permutation for them.

## Registry record (one per method)
`name, func, kind (PET|E|T|Ei|AET|index), family, parents[], year, reference(doi),
drivers{required, optional}, timestep, surface, calibrated_region/climate, params{name: default, bounds},
known_bias, taxonomy_burns2026 (for AET)`.
Families: mass-transfer (Dalton) · combination (Penman → PM → FAO-56/ASCE/Kimberly/Thom-Oliver → Shuttleworth-Wallace)
· equilibrium/radiation (Slatyer-McIlroy → Priestley-Taylor; Makkink, Turc, Jensen-Haise, Abtew)
· temperature (Thornthwaite, Blaney-Criddle → Schrödter; Hamon, Oudin, Hargreaves, Linacre ← Penman)
· humidity (Haude, Romanenko) · complementary (Bouchet → Morton, Brutsaert-Stricker AA, Granger-Gray, Szilagyi-Jozsa)
· bucket stress (MARRMoT) · Budyko (Budyko, Turc-Pike, Fu, Zhang, Choudhury-Yang).
Genealogy = `parents` edges. Render the graph from the registry; don't hand-draw it.

## Phases
0. ✅ **Fork + rename.** Clone pyet with history, rename package, CI, pyet tests green.
1. ✅ **Ingest course code.** Equality tests et_drought vs pyet (FAO-56 Ex. 18, Hargreaves), then dedupe. Add Thornthwaite, Szilagyi-Jozsa, indices, DWD/Meteostat forcing with a standard-name schema.
2. ✅ **Registry + estimators.** Drivers from signatures (checked against `methods.xlsx`), curated family/parents/params; `PET`/`AET` estimators with least-squares `fit`, sklearn-compatible. Open: verify `calibrated` entries, GERICS validity notes; `Pipeline` moves to phase 3.
3. ✅ **AET.** MARRMoT evap_1..23 (15 as single-store bucket models), FAO-56 Ks, Feddes, Budyko family, CR family (AA, Granger-Gray), `Pipeline`. Open: Morton CRAE → phase 5 (done); Burns 2026 taxonomy (done: aliases, ranks, source models); verify Granger-Gray constants, Feddes defaults, new DOIs.
4. ✅ **Partitioning.** FAO-56 dual Kc, Shuttleworth-Wallace, soil E (Ritchie, Black, Boesten-Stroosnijder; Belmans open), interception (Gash, Rutter), snow sublimation (Kuzmin). Also: RDI/EDDI/ESI/aridity indices, `et.inspection`, AMBAV + FLUXNET readers, demo notebook 11. Open: Shuttleworth-Gurney resistances for SW.
5. ✅ (partly) **Missing PET.** Done: Morton CRAE/CRWE (worked example reproduced), Turc-Wendling (two variants), Penman open water, McNaughton-Black. Open (need DVWK-M 238 / DWA-M 504 or originals): Turc-Ivanov, Richter, Haude monthly factors, Ernstberger, Flint & Childs α(θ).
6. **Inspection + validity.** (inspection tools done in phase 4; first benchmark ICOS DE-Tha in notebook 11; more sites open) Elasticity, Sobol (SALib extra), permutation importance; benchmark against FLUXNET2015/ICOS/OzFlux, plus CAMELS for the water balance. Write the results back into the registry `validity` fields.

7. ✅ (partly) **Ecophysiological / optimality AET and drought-index fixes** (2026-11-27). PT-JPL, PT-JPL-SM (JPL code), optimality ET of Tan et al. (2023) with the P model; ICOS fAPAR/PPFD/CO2; notebook 13. Two-stage evaporation option in Palmer's bucket (Shokri & Or 2011). Fixes: Haude daily inputs (`haude_daily`), index truncation at December, ICOS EBC window. Open: Purdy PET unit in f_TRM, PM-JPL (MOD16), STIC/TSEB with LW-derived surface temperature, Palmer drainage below field capacity.

Each phase ships with tests (published worked examples where they exist).
