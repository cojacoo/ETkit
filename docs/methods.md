# Methods: units, choice, reference

The guide to the methods of ETkit. In Python, `et.catalogue()` lists them and `et.info(name)` explains one.

## Units and conventions

| quantity | unit / rule |
|:--|:--|
| ET, PET, E, T, Ei | rate in **mm d-1** at every time step; sub-daily values are rates too (mm per half-hour = rate / 48) |
| radiation rs, rn, g | **MJ m-2 d-1**; sub-daily: rate equivalent, W m-2 × 0.0864 |
| precipitation | mm d-1 (daily total); sub-daily readers return a rate (mm per half-hour × 48) |
| temperature, humidity | °C; rh in %, ea in kPa. **If both rh and ea are given, pyet methods use ea.** |
| wind | m s-1 **at 2 m** (`et.forcing.wind_2m(u, z)`, FAO-56 eq. 47). Readers convert when the height is known and keep the measured value as `wind_z` (needed by TSEB-PT). Over tall canopies the 2 m value is a convention, not a physical wind. |
| latitude | `lat` in **radians** (pyet convention); `site_attrs(lat_deg, ...)` converts, and degrees raise an error |
| soil water swc | vol-% |
| monthly methods (CR, Morton) | monthly **means** of the forcing, output in mm d-1 |
| drought indices, Palmer | daily data (summed internally) or monthly **totals** in mm; monthly means trigger a warning |
| sub-daily methods (STIC, TSEB-PT) | half-hourly data; average the output to days afterwards |

A method's own requirements (e.g. Haude needs 14:00 values) are shown by `et.info(name)`;
`et.PET`/`et.AET` warn when the data's time step does not match the method's.

## Which method for my data?

| your data | potential / reference ET | actual ET |
|:--|:--|:--|
| daily T only (+ latitude) | `hargreaves` (needs tmax, tmin), `oudin`, `thornthwaite` (monthly), `hamon` | bucket `Pipeline(PET, AET("lascam"))` if P is available; `budyko`/`fu` for long-term means |
| daily T, RH, sunshine or radiation | `makkink`, `priestley_taylor`, `turc_wendling`, `haude_daily` (needs tmax, ea) | as above, plus CR methods (`szilagyi`, `morton_crae`) on **monthly means** |
| full daily station (T, RH, radiation, wind) | `pm_fao56` (grass reference), `penman`, `pm_asce` | bucket models (calibrate `smax`), CR methods monthly, `fao56_dual_kc` for crops |
| + precipitation, long record | — | drought indices: `compute_spi`, `compute_spei`, `compute_scpdsi`, `edi`; `palmer_water_balance`; + soil water (, fAPAR): `compute_cdi` |
| + net radiation and fAPAR (vegetation) | — | `pt_jpl`, `pt_jpl_sm` (+ soil water), `pm_jpl` (biome), `tan2023` (+ PPFD, CO₂; weekly) |
| half-hourly flux-tower data with longwave radiation | any daily method on daily means | `stic`, `tseb_pt` (surface temperature; tall forest is their hardest case) |
| daily ET0 but hourly needed | `et.downscale.to_subdaily` (sun-shaped, daily total conserved; optional `vpd=` mixes in afternoon VPD weight) | same for ETa |

ET0 is the demand of a **reference grass**. For other surfaces use crop coefficients
(`partition.fao56_dual_kc`), a bucket model calibrated to your surface, or the vegetation models.

## Methods

### Potential / reference ET (inherited from pyet)

| Method name       | etkit function     | T      | RH         | R      | u2     | Lat.   | El.    | Benchmarked?      |
|:------------------|:------------------|:-------|:-----------|:-------|:-------|:-------|:-------|:------------------|
| Penman            | penman            | &check; $^a$ | &check; $^{b,c}$ | &check; $^d$ | &check;      | &check; $^d$ | &check; $^e$ | &check;           |
| Penman-Monteith   | pm                | &check; $^a$ | &check; $^{b,c}$ | &check; $^d$ | &check;      | &check; $^d$ | &check; $^e$ | &check;           |
| ASCE-PM           | pm_asce           | &check; $^a$ | &check; $^{b,c}$ | &check; $^d$ | &check;      | &check; $^d$ | &check; $^e$ | &check;           |
| FAO-56            | pm_fao56          | &check; $^a$ | &check; $^{b,c}$ | &check; $^d$ | &check;      | &check; $^d$ | &check; $^e$ | &check;           |
| Priestley-Taylor  | priestley_taylor  | &check;      | &check; $^h$     | &check; $^h$ | -      | &check; $^h$ | &check; $^e$ | &check;           |
| Kimberly-Penman   | kimberly_penman   | &check; $^a$ | &check; $^{b,c}$ | &check; $^d$ | &check;      | &check; $^d$ | &check; $^e$ | -                 |
| Thom-Oliver       | thom_oliver       | &check; $^a$ | &check; $^{b,c}$ | &check; $^d$ | &check;      | &check; $^d$ | &check; $^e$ | -                 |
| Blaney-Criddle    | blaney_criddle    | &check;      | - $^i$     | - $^i$ | - $^i$ | &check;      | -      | &check;           |
| Hamon             | hamon             | &check;      | -          | -      | -      | &check;      | -      | &check;           |
| Romanenko         | romanenko         | &check;      | &check;          | -      | -      | -      | -      | &check;           |
| Linacre           | linacre           | &check; $^j$ | -          | -      | -      | -      | &check;      | &check;           |
| Haude             | haude             | &check;      | &check; $^k$     | -      | -      | -      | -      | &check;           |
| Turc              | turc              | &check;      | &check;          | &check;      | -      | -      | -      | &check;           |
| Jensen-Haise      | jensen_haise      | &check;      | -          | &check; $^l$ | -      | &check; $^l$ | -      | &check;           |
| McGuinness-Bordne | mcguinness_bordne | &check;      | -          | -      | -      | &check;      | -      | &check;           |
| Hargreaves        | hargreaves        | &check; $^m$ | -          | -      | -      | &check;      | -      | &check;           |
| FAO-24 radiation  | fao_24            | &check;      | &check;          | &check;      | &check;      | -      | &check; $^e$ | -                 |
| Abtew             | abtew             | &check;      | -          | &check;      | -      | -      | -      | &check;         |
| Makkink           | makkink           | &check;      | -          | &check;      | -      | -      | &check; $^e$ | &check;           |
| Makkink (KNMI)    | makkink_knmi      | &check;      | -          | &check;      | -      | -      | -      | &check;           |
| Oudin             | oudin             | &check;      | -          | -      | -      | &check;      | -      | -                 |

$^a$ $T_{max}$ and $T_{min}$ can also be provided. $^b$ $RH_{max}$ and $RH_{min}$ can also be provided. $^c$ If actual vapor pressure is provided, RH is not needed.  $^d$ Input for radiation can be (1) Net radiation, (2) solar radiation or (3) sunshine hours. If (1), then latitude is not needed. If (1, 3) latitude and elevation is needed. $^e$ One must provide either the atmospheric pressure or elevation. $^f$ The PM method can be used to estimate potential crop evapotranspiration, if leaf area index or crop height data is available. $^g$ The effect of $CO_2$ on stomatal resistance can be included using the formulation of Yang et al. 2019.  $^h$ If net radiation is provided, RH and Lat are not needed. $^i$ If method==2, $u_2$, $RH_{min}$ and sunshine hours are required. $^j$ Additional input of $T_{max}$ and $T_{min}$, or $T_{dew}$. $^k$ Input can be $RH$ or actual vapor pressure. $^l$ If method==1, latitude is needed instead of $R_s$. $^m$ $T_{max}$ and $T_{min}$ also needed.


### Added in ETkit

| Method | etkit function | Kind | Inputs | Reference |
|:--|:--|:--|:--|:--|
| Thornthwaite | `thornthwaite` | PET (monthly, spread to daily) | T, Lat. | Thornthwaite (1948); Willmott et al. (1985) for T ≥ 26.5 °C |
| Szilagyi (nonlinear CR) | `szilagyi` | ETact, calibration-free complementary relationship; monthly | T, RH, R, u2, Lat., El. | Szilagyi et al. (2017); Szilagyi (2021) |
| Szilagyi-Jozsa | `szilagyi_jozsa` | ETact, symmetric linear CR | T, RH, R, u2 (optional), Lat., El. | Szilagyi & Jozsa (2008) |
| Morton CRAE / CRWE | `aet.morton_crae`, `aet.morton_crwe` | ETact (areal) / shallow-lake evaporation, WREVAP | T, RH, sunshine, Lat., El., P | Morton (1983a,b); McMahon et al. (2013) |
| PT-JPL | `aet.pt_jpl` | ETact split into T, soil E, interception by humidity/temperature/fAPAR constraints | T, RH, Rn, fAPAR | Fisher et al. (2008) |
| PT-JPL-SM | `aet.pt_jpl_sm` | PT-JPL with measured soil water constraints | T, RH, Rn, fAPAR, SWC, canopy height | Purdy et al. (2018) |
| Optimality ET | `aet.tan2023` (+ `aet.pmodel_gpp`) | P-model GPP → canopy conductance → PM transpiration → ET; weekly | T, RH, Rn, u2, fAPAR, PPFD, CO2, SWC | Tan et al. (2023); Wang et al. (2017) |
| PM-JPL (MOD16) | `aet.pm_jpl` | Penman-Monteith with biome conductances (MOD16 BPLUT); daily or half-hourly | T, Tmin, RH, Rn, fAPAR, biome | Mu et al. (2011) |
| STIC | `aet.stic` | analytical closure from radiometric surface temperature; half-hourly | Tsurf, T, RH, Rn | Mallick et al. (2014, 2015) |
| TSEB-PT | `aet.tseb_pt` | two-source energy balance (canopy/soil), series resistances; half-hourly | Tsurf, T, RH, u, Rn, LAI, h, z | Norman et al. (1995); Kustas & Norman (1999) |
| Turc-Wendling | `turc_wendling` | grass reference PET (Germany) | T, Rs, El. | Wendling (1995) |
| Haude (daily) | `haude_daily` | Haude from daily data: T14 ≈ Tmax, e14 ≈ ea; factors fitted to DWD's Haude (VPGH) | Tmax, ea | Haude (1955) |
| Penman open water | `penman_open_water` | open-water evaporation | T, RH, R, u2 | Penman (1956) via McMahon et al. (2013) |
| McNaughton-Black | `mcnaughton_black` | imposed (forest) ET | T, RH, r_s | McNaughton & Black (1973) |
| Brutsaert-Stricker (AA) | `brutsaert_stricker` | ETact, advection-aridity CR | T, RH, R, u2, Lat., El. | Brutsaert & Stricker (1979) |
| Granger-Gray | `granger_gray` | ETact, generalised Penman | T, RH, R, u2, Lat., El. | Granger & Gray (1989) |
| Bucket models | `et.AET("lascam")` (= evap_19), `et.Pipeline(et.PET(...), et.AET(...))`; names and ranks in `et.aet.bucket.catalogue()`. The functions `aet.bucket.evap_1` … `evap_23` are flux functions f(S, Smax, Ep), used inside `aet.bucket.bucket` | ETact, MARRMoT stress functions with a single-store water balance | P, PET | Knoben et al. (2019); Burns et al. (2026) |
| Budyko curves | `aet.budyko.budyko`, `aet.fu`, `aet.choudhury_yang`, `aet.turc_pike`, `aet.zhang` | long-term ETact | P, PET | Budyko (1974); Fu (1981); Choudhury (1999); Zhang et al. (2001) |
| Stress factors | `aet.fao56_ks`, `aet.feddes` | ET reduction 0…1 | depletion / pressure head | Allen et al. (1998); Feddes et al. (1978) |
| FAO-56 dual Kc | `partition.fao56_dual_kc` | E + T with surface and root-zone balance | ETo, P, Kcb, u2, RHmin | Allen et al. (1998) |
| Shuttleworth-Wallace | `partition.shuttleworth_wallace` | two-source E + T | T, Rn, ea, u2, LAI | Shuttleworth & Wallace (1985) |
| Soil evaporation | `partition.ritchie`, `black`, `boesten_stroosnijder` | E after wetting | Ep(soil), P | Ritchie (1972); Black et al. (1969); Boesten & Stroosnijder (1986) |
| Stage-2 evaporation rate | `partition.shokri_or` | e2 by vapour diffusion below the vaporization plane [mm d-1] | T, RH (, d, φ) | Shokri & Or (2011); Moldrup et al. (2000) |
| Interception | `partition.gash`, `partition.rutter` | Ei | P (, Ep) | Gash et al. (1995); Rutter et al. (1971) |
| Snow sublimation | `partition.kuzmin` | E from snow | T, u, ea | Kuzmin (1953) |
| Palmer water balance | `indices.palmer_water_balance` | the bucket inside scPDSI (AET, runoff, storage); `evaporation="two_stage"` (also in `compute_scpdsi`) limits the surface layer to stage 1 (9 mm) + the stage-2 rate e2 | P, PET, AWC (, e2) | Palmer (1965); Shokri & Or (2011) |
| CDI v4.1 (European Drought Observatory; `version=2` for CDI-v2) | `indices.compute_cdi` (`cdi` for own anomalies) | combined drought stage 0–6 per dekad | P, soil water (, fAPAR, snow, crop season) | EDO (2026); Cammalleri et al. (2021); Sepulcre-Canto et al. (2012) |
| Australian CDI | `indices.percentile_cdi` | combined drought index | P, soil water, PET (, fAPAR/NDVI) | Guillory et al. (2023) |
| MSDI | `indices.msdi` | joint P + soil-water drought index | P, soil water | Hao & AghaKouchak (2014) |
| Standardised index of any variable (soil water, SGI groundwater, streamflow) | `indices.standardized` | rank-based drought index | the variable | Bloomfield & Marchant (2013) |
| EDI | `indices.edi` | daily drought index | P | Byun & Wilhite (1999) |
| Drought events (start, duration, severity) | `indices.events` | table of events | any index | McKee et al. (1993) |
| RDI, EDDI, ESI, aridity index | `indices.rdi`, `eddi`, `esi`, `aridity_index` | drought / aridity index | P, PET (, AET) | Tsakiris & Vangelis (2005); Hobbins et al. (2016); Anderson et al. (2011); UNEP (1992) |
| scPDSI | `indices.compute_scpdsi` | drought index | P, PET | Wells et al. (2004) |
| SPI | `indices.compute_spi` | drought index | P | McKee et al. (1993) |
| SPEI (Pearson III, gamma or log-logistic) | `indices.compute_spei` | drought index | P, PET | Vicente-Serrano et al. (2010); Beguería et al. (2014) |

## Method registry and estimators

Every method has a registry record: kind, family, parents (genealogy), year, references,
drivers (read from the function signature), free parameters, time step and the region of the
original calibration.

```python
et.registry.query(kind="PET", needs={"tmean", "lat"})   # methods runnable with these drivers
et.registry.genealogy()                                 # (parent, child) edges

m = et.PET("priestley_taylor").fit(df, et_obs)          # calibrates alpha by least squares
m.params_, m.score(df, et_obs)                          # fitted parameters, R²
et.PET("priestley_taylor", alpha=1.26).predict(df)      # parameters passed in stay fixed
```

PET and AET chain with `et.Pipeline`; the PET output becomes the `pet` column:

```python
pipe = et.Pipeline(et.PET("pm_fao56"), et.AET("evap_19"))
pipe.fit(df, et_obs)            # calibrates smax, p1, p2 of the bucket
pipe.aet.params_
```

The estimators follow the scikit-learn API (`pip install -e .[ml]`): `clone`,
`GridSearchCV` (use `TimeSeriesSplit`) and `permutation_importance` work out of the box.
`fit` needs scipy.

## Evaluation and driver importance

```python
et.inspection.evaluate({"PT": et.PET("priestley_taylor"), "MK": et.PET("makkink")},
                       X, et_obs, train=slice("2015", "2020"))   # fit on train, score the rest
et.inspection.elasticity(et.PET("pm_fao56"), X)                   # (ΔET/ET)/(ΔX/X); per K for T
et.inspection.permutation_importance(pipe, X, et_obs, block="Y")  # shuffles whole years
et.registry.controls()                                               # which methods see water, energy, demand, transport
et.inspection.water_gate(et_obs, pet, soil_water)                    # below which soil water does ET fall?
et.inspection.control_response(et_obs, controls_df)                  # % change of ET per sd of each control, for one situation
et.inspection.phase_lag(et_obs, rs)                                  # [min] time of day: ET against the sun
et.inspection.mutual_information(et_obs, eto)                        # [%] shared information; given=... for what is added
```

The pyet methods accept both `pandas.Series` and `xarray.DataArray` (point and gridded data); most ETkit additions (`aet`,
`partition`, `indices`, `downscale`) are pandas-only.

## Changes to pyet

| Function | Change | Reason |
|:--|:--|:--|
| `penman` | default `aw=2.626, bw=1.381` (pyet: `aw=1, bw=0.537`) | Penman (1948) wind function in SI units; the pyet default lacked the factor 2.626, so PET was about 23 % too low |
| `haude` | docstring and registry: inputs must be 14:00 values; registry caveat; new `haude_daily` for daily data | daily means halve the vapour pressure deficit (−35 %) |

Details in [science.md](science.md).
