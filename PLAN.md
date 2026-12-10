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

## Layout (as built)
```
etkit/
  combination.py radiation.py temperature.py   pyet PET methods (forked, flat as in pyet)
  meteo_utils.py rad_utils.py utils.py        pyet helpers
  pet_extra.py   PET added in ETkit (Turc-Wendling, haude_daily, Penman open water, McNaughton-Black)
  aet/           bucket (MARRMoT evap_N), budyko, complementary, morton, stress,
                 jpl (PT-JPL, PT-JPL-SM), mod16 (PM-JPL), optimality (Tan 2023, P model), thermal (STIC, TSEB-PT)
  partition/     canopy (dual Kc, Shuttleworth-Wallace), surface (Ritchie, Black, Boesten, Kuzmin, Shokri-Or), interception (Gash, Rutter)
  indices/       drought (SPI, SPEI, scPDSI, Palmer water balance incl. two-stage), simple (RDI, EDDI, ESI, EDI, aridity, events), combined (CDI-v2, MSDI, percentile CDI)
  forcing/       standard (schema, call), dwd, icos (ETC L2 daily/half-hourly, FLUXNET DD/HH), meteostat
  downscale.py   daily -> sub-daily disaggregation
  registry.py    method records, catalogue(), info()
  estimators.py  PET, AET, Pipeline (fit/predict)
  inspection.py  metrics, evaluate, elasticity, permutation and time-scale importance, interactions
app/  docs/  tests/
```
Keep the forked module paths close to pyet so upstream fixes can still be merged (`git remote add upstream`).

## API (as built)
```python
import etkit as et
df = et.forcing.dwd.daily("Chemnitz", start="2000-01-01")   # standard columns, site data in attrs
et.catalogue(needs=set(df) | set(df.attrs)); et.info("pm_fao56")
eto = et.forcing.call(et.pm_fao56, df)                     # functional, as in pyet
m = et.PET("priestley_taylor").fit(df, obs_et)             # calibrate free parameters
pipe = et.Pipeline(et.PET("pm_fao56"), et.AET("lascam", smax=150))
et.inspection.scale_importance(pipe.predict, df, ["tmean", "rs", "ea", "wind", "precip"], interactions=True)
et.inspection.observed_importance(obs_et, df, ["tmean", "rs", "ea", "wind", "precip"])
et.downscale.to_subdaily(eto, lat_deg, lon, "1h")
```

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
5. ✅ (partly) **Missing PET.** Done: Morton CRAE/CRWE (worked example reproduced), Turc-Wendling (two variants), Penman open water, McNaughton-Black. Dropped 2026-12-09: Turc-Ivanov, Richter, Haude monthly factors, Ernstberger.
6. **Inspection + validity.** (inspection tools done in phase 4; first benchmark ICOS DE-Tha in notebook 11; more sites open) Elasticity, Sobol (SALib extra), permutation importance; benchmark against FLUXNET2015/ICOS/OzFlux, plus CAMELS for the water balance. Write the results back into the registry `validity` fields.

7. ✅ (partly) **Ecophysiological / optimality AET and drought-index fixes** (2026-11-27). PT-JPL, PT-JPL-SM (JPL code), optimality ET of Tan et al. (2023) with the P model; ICOS fAPAR/PPFD/CO2; notebook 13. Two-stage evaporation option in Palmer's bucket (Shokri & Or 2011). Fixes: Haude daily inputs (`haude_daily`), index truncation at December, ICOS EBC window. PM-JPL (MOD16), STIC and TSEB-PT added 2026-11-27. Open: Purdy PET unit in f_TRM, Palmer drainage below field capacity.

8. **Consolidation (2026-12-01).** Documentation review by two experts (provider and user view) and fixes (KGE argument order, Haude inputs, wind height, precipitation rates, latitude and time-step guards, monthly totals check, consistent ablation); all DOIs verified; downscaler; demo app; README with aims, quickstart, units, decision guide, data and licences. Open: see below.

9. **Drought indicators (2026-12-09).** Screened PyDRGHT, climate_indices, EDO/GDO and the Australian monitor; added CDI-v2, MSDI, percentile CDI, EDI, rank-standardised index, events, log-logistic SPEI. Open: CDI test at a site with long fAPAR (satellite) and soil water; low-flow index once ETkit reads discharge; heatwave index.

### Roadmap: what the three aims still need
- **Collection: complete enough** (decided 2026-12-09). No further methods for their own sake; the remaining German methods (Turc-Ivanov, Richter, Ernstberger, Haude monthly factors) are dropped. A method is added only if the meta-analysis needs it.
- **Meta-analysis (main aim):** ET depends on the situation, through four controls: *water supply, energy, atmospheric demand, atmospheric transport*. Which control limits ET when and where, and which methods respond the way real ET does?
  0. **Water comes first** (C. Jackisch): soil water is the prerequisite for much of ET, not one control among four. So test it as a *gate*: estimate the soil-water threshold below which ET/PET falls, then rank energy, demand and transport above and below it. Pooled correlations hide this. *Tested 2026-12-10 (`inspection.water_gate`): clear at SN-Dhr and DE-Tha 2019–2025, weaker at DE-RuS.*
  1. ✅ Map every method to the four controls in the registry (`registry.controls`, 2026-12-10).
  2. Observed sensitivities per situation (wet/dry, windy/calm, wet/dry canopy), with uncertainty, instead of one ranking over the whole record. *Done 2026-12-10 for wet/dry soil (`inspection.control_response`, `docs/examples/src/et_controls.py`); wet/dry canopy done (`et_wet_canopy.py`).*
  3. The same for each method: judge by *sensitivity*, not only fit (Schymanski & Or 2017: PM can fit after calibration and still respond wrongly). *Done 2026-12-10 for 13 methods: on dry soil only methods with a water store respond like real ET; STIC, TSEB-PT, PT-JPL(-SM), PM-JPL done (`et_controls_thermal.py`): none sees dry soil; STIC and TSEB-PT checked against reference code. Time of day done (`inspection.phase_lag`, `et_phase_lag.py`). Open: tan2023.*
  3b. Threshold from soil texture (Or et al. 2013; Lehmann & Or 2024): predict the gate without ET data. Needs the sites' texture.
  4. Sites that can tell the controls apart. In use: SN-Dhr (dry), DE-Tha, DE-RuS. Dropped for missing data: CH-Aws, UK-AMo. Added: IT-Tor (high), FR-FBn (Mediterranean; its file has no soil water or soil heat flux, so only rain as water measure).
  5. Write the result into the registry `validity`.
  Later, if useful: sensor value-of-information, site report. Sobol indices dropped (they describe models, not ET).
- **Easy access:** Sphinx rebuilt for ETkit (API pages, gallery 01–13, offline bibliography), importance analysis in the app, packaged release (PyPI, CITATION.cff, authors), CI.

Each phase ships with tests (published worked examples where they exist).
