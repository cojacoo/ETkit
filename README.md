# ETkit: A scikit-motivated collection of evapotranspiration models and drought indicators for hydro

Evapotranspiration (ET) is a long-standing problem of hydrometeorology: it closes both the water and
the energy balance, yet it is rarely measured and mostly estimated. Over seven decades this has produced
hundreds of methods and several excellent collections:

- the reviews and worked examples of **FAO-56** (Allen et al. 1998) and **McMahon et al. (2013)**,
  [doi:10.5194/hess-17-1331-2013](https://doi.org/10.5194/hess-17-1331-2013);
- **pyet** (Vremec et al. 2024), [doi:10.5194/gmd-17-7083-2024](https://doi.org/10.5194/gmd-17-7083-2024),
  [github.com/pyet-org/pyet](https://github.com/pyet-org/pyet): potential ET in Python, the base of this package;
- the R package **Evapotranspiration** (Guo et al. 2016),
  [doi:10.1016/j.envsoft.2015.12.019](https://doi.org/10.1016/j.envsoft.2015.12.019);
- **MARRMoT** (Knoben et al. 2019), [doi:10.5194/gmd-12-2463-2019](https://doi.org/10.5194/gmd-12-2463-2019),
  with the evaluation of its actual-ET formulations by Burns et al. (2026),
  [doi:10.5194/hess-30-4509-2026](https://doi.org/10.5194/hess-30-4509-2026);
- the remote-sensing models of **JPL** ([github.com/JPL-Evapotranspiration-Algorithms](https://github.com/JPL-Evapotranspiration-Algorithms):
  PT-JPL, PM-JPL/MOD16, STIC) and **geeet** ([github.com/kaust-halo/geeet](https://github.com/kaust-halo/geeet)),
  **pyTSEB** ([github.com/hectornieto/pyTSEB](https://github.com/hectornieto/pyTSEB));
- the drought-index codes **climate_indices** ([github.com/monocongo/climate_indices](https://github.com/monocongo/climate_indices))
  and **SPEI** (Vicente-Serrano et al. 2010, [doi:10.1175/2009JCLI2909.1](https://doi.org/10.1175/2009JCLI2909.1)).

ETkit consolidates these efforts for practical use, to help proven methods get adopted and to make
progress measurable. It offers three things:

1. **A large, curated collection.** 73 methods in one interface: potential and reference ET, actual ET
   (complementary relationship, Budyko, soil-water buckets, Morton, PT-JPL family, MOD16, optimality,
   thermal STIC/TSEB), partitioning into soil evaporation, transpiration and interception, and the
   drought indices that contain an ET model. Every method carries its inputs, units, time step,
   parameters, references and known caveats in a registry, and many are checked against published worked
   examples, operational products or eddy-covariance data ([docs/science.md](docs/science.md)).
2. **A framework for feature importance in any given climate.** Provide forcing (and, if available,
   measured ET) for your site, and ETkit tells which drivers move each model, which carry information
   about the real ET, and at which time scale (half-hourly, day-to-day, seasonal, anomalies), including
   driver interactions. The aim is to inform decisions on the **observation setup** (what to measure,
   at which resolution) and on **model selection** (which method is right, for the right reason).
3. **An easy approach to the library.** `et.catalogue()` and `et.info()` find the method that fits your
   data and time step; a decision guide, a units table, worked notebooks and a demo app
   (`streamlit run app/etkit_app.py`) lead from a CSV of station data to ET0 and ETa.

**Status:** early development (`0.1.0.dev0`). [PLAN.md](PLAN.md) has the roadmap and
[docs/science.md](docs/science.md) the scientific log (sources, checks, decisions, known issues).

ETkit is a fork of [pyet](https://github.com/pyet-org/pyet) (v1.5.0, MIT licence) by Vremec, Collenteur
and Birk. All pyet methods can be called as before with `import etkit as et`; changes to pyet methods are
listed under [Changes to pyet](#changes-to-pyet). Please cite pyet and the original method papers when
you use them (see [Data and licences](#data-and-licences) and [Citing](#citing)).

## Installation

Development install from this folder:

```
pip install -e .            # core (numpy, pandas, xarray, scipy)
pip install -e .[ml]        # + scikit-learn interop
```

## Quickstart (no download needed)

```python
import numpy as np, pandas as pd, etkit as et

day = np.arange(90)                                    # 90 days of synthetic station data
df = pd.DataFrame({"tmean": 15 + 4 * np.sin(day / 6), "tmax": 21 + 4 * np.sin(day / 6),
                   "tmin": 9 + 4 * np.sin(day / 6), "rh": 70.0, "rs": 18 + 5 * np.cos(day / 4),
                   "wind": 2.0, "precip": np.where(day % 7 == 0, 12.0, 0.0)},
                  index=pd.date_range("2024-05-01", periods=90))
df.attrs = et.forcing.site_attrs(lat_deg=51.0, lon=13.6, elevation=300.0)   # stores lat in radians

et.catalogue(needs=set(df) | set(df.attrs))            # the 30 methods that run on this table
et.info("pm_fao56")                                    # inputs, units, time step, how to call it
eto = et.PET("pm_fao56").predict(df)                   # reference ET [mm/d], a Series
eta = et.Pipeline(et.PET("pm_fao56"), et.AET("lascam")).predict(df)        # ET0 -> soil-water bucket -> ETa
eto_hourly = et.downscale.to_subdaily(eto, 51.0, 13.6, "1h", utc_offset=1)  # daily -> hourly, sum kept
```

`et.catalogue(kind="AET", timestep="half-hourly")` filters by kind and time step; `et.AET(...).fit(X, y)`
calibrates free parameters against observations.

**Demo app:** `streamlit run app/etkit_app.py` (ICOS demo, and ET0/ETa for your own CSV; see [app/README.md](app/README.md)).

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
| daily ET0 but hourly needed | `et.downscale.to_subdaily` (sun-shaped, daily total conserved) | same for ETa |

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


### Forcing data

`etkit.forcing` returns weather data in one schema: pyet argument names as columns, and
site metadata (latitude, elevation, …) in `DataFrame.attrs`. Any method can then be called
with `et.forcing.call`:

```python
import etkit as et
from etkit.indices import compute_spei

df = et.forcing.dwd.daily("Chemnitz", start="1991-01-01")  # DWD open data, wind converted to 2 m
eto = et.forcing.call(et.pm_fao56, df)
monthly = df.resample("MS").mean()
monthly.attrs = df.attrs
eta = et.forcing.call(et.szilagyi, monthly)  # CR methods: monthly means of the forcing, ET in mm/d
spei3 = compute_spei(df.precip, eto, scale=3)
```

Sources: DWD Climate Data Center (daily `kl` and `solar`, CC BY 4.0) and Meteostat
(`et.forcing.from_meteostat`, unit conversion only).

Scientific notes, checks against the course code and known issues are in [docs/science.md](docs/science.md).

### Method registry and estimators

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

### Evaluation and driver importance

```python
et.inspection.evaluate({"PT": et.PET("priestley_taylor"), "MK": et.PET("makkink")},
                       X, et_obs, train=slice("2015", "2020"))   # fit on train, score the rest
et.inspection.elasticity(et.PET("pm_fao56"), X)                   # (ΔET/ET)/(ΔX/X); per K for T
et.inspection.permutation_importance(pipe, X, et_obs, block="Y")  # shuffles whole years
et.registry.controls()                                               # which methods see water, energy, demand, transport
et.inspection.control_response(et_obs, controls_df)                  # % change of ET per sd of each control, for one situation
```

ICOS ETC L2 interim files (fluxes + meteo) are read by `et.forcing.icos.etc_l2`, with gap-filled
and energy-balance-corrected daily ET. Data citation: ICOS RI et al. (2026), Ecosystem final quality
(L2) product in ETC-Archive and associated formats, INTERIM release 2026-2,
[doi:10.18160/JX1S-VXZQ](https://doi.org/10.18160/JX1S-VXZQ) (CC BY 4.0).

Reference data: `et.forcing.dwd.ambav(station)` loads DWD's AMBAV output (FAO-56 ETo and
actual ET for grass, wheat and maize). `et.forcing.icos.fluxnet(path)` reads ICOS /
FLUXNET daily files (download them yourself after accepting the licence).

**Demo:** [`docs/examples/11_etkit_demo_dwd.ipynb`](docs/examples/11_etkit_demo_dwd.ipynb)
runs every method on DWD Chemnitz 2015–2025, evaluates against AMBAV and against eddy-covariance
ET at ICOS DE-Tha (Tharandt), and analyses driver importance.

## Changes to pyet

| Function | Change | Reason |
|:--|:--|:--|
| `penman` | default `aw=2.626, bw=1.381` (pyet: `aw=1, bw=0.537`) | Penman (1948) wind function in SI units; the pyet default lacked the factor 2.626, so PET was about 23 % too low |
| `haude` | docstring and registry: inputs must be 14:00 values; registry caveat; new `haude_daily` for daily data | daily means halve the vapour pressure deficit (−35 %) |

Details in [docs/science.md](docs/science.md).


## Examples and documentation

The notebooks in `docs/examples` run without installing ETkit (they add the repository to
`sys.path`). Each has one **"Your choices"** cell to adapt station, period, methods and parameters,
interactive plotly figures and exercises:

| notebook | topic |
|:--|:--|
| 01 | first PET: one station, three method families, driver sensitivity |
| 02 | PET on a grid (INCA NetCDF), maps and point check |
| 03 | reproducing KNMI's Makkink |
| 04 | FAO-56 vs an operational network (CoAgMET) |
| 05 | calibration by hand and with `et.PET.fit`, split-sample test |
| 06 | step-by-step worked examples (McMahon et al. 2013, incl. Morton CRAE) |
| 07 | warming and the CO₂ effect on PET |
| 08 | crop coefficients, dual Kc with irrigation and water stress |
| 09 | PET from a climate projection: which methods are possible |
| 10 | reproducing the pyet paper (benchmark, Europe grid, hindcast, projections) |
| 11 | all ETkit methods at a DWD station; evaluation at daily and annual scale and their integration; driver importance; ICOS DE-Tha; driver importance and interactions per time scale for all models; scale transition from half-hours to seasons at ICOS DE-Tha and DE-RuS |
| 12 | drought indices and the ET model inside them: SPEI/scPDSI with 9 PET methods (DWD Dresden-Klotzsche 1991–2026), Palmer's internal ET and storage, ESI, combined indicators (CDI, MSDI); checked against measured soil water and eddy-covariance ET at ICOS DE-Tha |
| 13 | ET from vegetation physiology and surface temperature at ICOS DE-Tha: PT-JPL, PT-JPL-SM, MOD16, Tan et al. (2023), STIC, TSEB-PT; fAPAR from PAR sensors, half-hourly models aggregated, calibrated vs uncalibrated |

Sources (readable jupytext scripts) and the build command are in `docs/examples/src`.

Notebooks 01–10 started from pyet's examples and were rewritten; 11–13 are new.

```python
import etkit as et
et.pm_fao56(tmean, wind, rn=rn, tmax=tmax, tmin=tmin, rh=rh, elevation=elevation)
```

The pyet methods accept both `pandas.Series` and `xarray.DataArray` (point and gridded data); most
ETkit additions (`aet`, `partition`, `indices`, `downscale`) are pandas-only.
Most pyet methods are benchmarked against FAO-56 (Allen et al., 1998), McMahon et al. (2013) and Schrödter (1985).

## Data and licences

- **ETkit** is MIT-licensed (inherited from pyet). Re-implemented from publications, with code read
  only to check the equations: PT-JPL, PT-JPL-SM and PM-JPL (MOD16 parameter table) follow the JPL
  reference code (Apache-2.0, github.com/JPL-Evapotranspiration-Algorithms); STIC follows Mallick et al.
  (2014, 2015) (the STIC-JPL code has no licence and was not copied); TSEB-PT follows Norman et al. (1995)
  and Kustas & Norman (1999) (pyTSEB is GPL-3 and was not used); the bucket stress functions follow
  MARRMoT (Knoben et al. 2019) as equations.
- **DWD** open data (Climate Data Center): CC BY 4.0, cite DWD as the source.
- **ICOS** data (CC BY 4.0, download after accepting the licence at https://data.icos-cp.eu; files go to
  `docs/examples/data/`, which git ignores). Then run `python docs/examples/src/icos_zip_to_parquet.py` (needs
  `pip install -e .[data]`): it turns each zip into a half-hourly Parquet file of about a third of the size, with
  the citation in `df.attrs["citation"]`, and the zip can be deleted. The notebooks read the Parquet files. Cite:
  - Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026).
    ETC L2 Fluxes from Tharandt, 2019-12-31–2026-08-31, ICOS RI, https://hdl.handle.net/11676/F22igefE9VGd6NvMWEEUpbUS;
    ETC L2 Meteosens from Tharandt, https://hdl.handle.net/11676/T6BDB6vk1ebUqqW-LmokEqgD
    (ICOS ETC L2 INTERIM release 2026-2, https://doi.org/10.18160/JX1S-VXZQ).
  - Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., Kummer, S.,
    Mattes, J. (2026). ETC L2 Fluxnet (half-hourly) from Selhausen Juelich, 2018-12-31–2026-08-31, ICOS RI,
    https://hdl.handle.net/11676/Lq3pJflCf5HZs-gm-b-W03q9.
- **Daily flux data in this repository** (`docs/examples/data/flux/*.parquet`, read with `pd.read_parquet`, needs
  `pip install -e .[data]`): derived from ICOS FLUXNET products (CC BY 4.0; aggregated to daily values, subset of
  variables). The citation is in `df.attrs["citation"]`. Cite:
  - Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026). Fluxnet
    Product from Tharandt, 1995-12-31–2026-12-31, FLUXNET, https://hdl.handle.net/11676/agkg4IjFOYwLc3QUQilHQETb
  - Ardo, J., Fensholt, R., Tagesson, T. (2026). Fluxnet Product from Dahra, 2010–2022, FLUXNET,
    https://hdl.handle.net/11676/D_q9W5eZjB6M9xzA7wvFGqfm
  - Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., Kummer, S.,
    Mattes, J. (2026). Fluxnet Product from Selhausen Juelich, 2010-12-31–2025-12-31, FLUXNET,
    https://hdl.handle.net/11676/DF9wgec1dJdE4eC5Mogcrwvs
  - Galvagno, M., Cremonese, E., Morra di Cella, U. (2026). Fluxnet Product from Torgnon, 2007-12-31–2025-12-31,
    FLUXNET, https://hdl.handle.net/11676/UGDDZGl6KrAT9o8L3QoeVVWc
  - Simioni, G., Marloie, O., Martin - Saint Paul, N. (2026). Fluxnet Product from Font-Blanche,
    2007-12-31–2025-12-31, FLUXNET, https://hdl.handle.net/11676/bXhPfX781_zmtXAPwWbt74iR
- References of all methods: `docs/etkit_references.bib` (ETkit additions) and pyet's Zotero library
  (downloaded by `docs/conf.py`); `et.info(name)` lists the keys.

## Citing

ETkit has no citable release yet. For the methods inherited from pyet, cite:

* Vremec, M., Collenteur, R. A., and Birk, S.: PyEt v1.3.1: a Python package for the estimation of potential evapotranspiration, Geosci. Model Dev., 17, 7083–7103, https://doi.org/10.5194/gmd-17-7083-2024, 2024.

```Reference
@Article{gmd-17-7083-2024,
AUTHOR = {Vremec, M. and Collenteur, R. A. and Birk, S.},
TITLE = {\textit{PyEt} v1.3.1: a Python package for the estimation of potential evapotranspiration},
JOURNAL = {Geoscientific Model Development},
VOLUME = {17},
YEAR = {2024},
NUMBER = {18},
PAGES = {7083--7103},
URL = {https://gmd.copernicus.org/articles/17/7083/2024/},
DOI = {10.5194/gmd-17-7083-2024}
}
```
