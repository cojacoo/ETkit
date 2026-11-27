# ETkit: evapotranspiration, evaporation, transpiration and actual ET

ETkit is a Python package for potential, reference and actual evapotranspiration (PET, ETo, ETact),
its components (soil evaporation E, transpiration T, interception Ei) and ET-based drought indices.
It aims at a scikit-style interface (functional API plus estimator objects with `fit`/`predict`) and a
method registry that records the genealogy, drivers and validity of every method.

**Status:** early development (`0.1.0.dev0`). See [PLAN.md](PLAN.md) for the roadmap and
[docs/science.md](docs/science.md) for scientific notes, sources and implementation decisions.

ETkit is a fork of [pyet](https://github.com/pyet-org/pyet) (v1.5.0, MIT licence) by Vremec, Collenteur and Birk.
All pyet methods can be called as before, with `import etkit as et`. Changes to pyet methods are
marked in the code and listed under [Changes to pyet](#changes-to-pyet).
Please cite pyet when you use these methods (see below).

## Installation

Development install from this folder:

```
pip install -e .            # core (numpy, pandas, xarray, scipy)
pip install -e .[ml]        # + scikit-learn interop
```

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
| Bucket models | `aet.bucket.evap_1` … `evap_23`, `et.AET("lascam")` (= evap_19); names and ranks in `et.aet.bucket.catalogue()` | ETact, MARRMoT stress functions with a single-store water balance | P, PET | Knoben et al. (2019); Burns et al. (2026) |
| Budyko curves | `aet.budyko.budyko`, `aet.fu`, `aet.choudhury_yang`, `aet.turc_pike`, `aet.zhang` | long-term ETact | P, PET | Budyko (1974); Fu (1981); Choudhury (1999); Zhang et al. (2001) |
| Stress factors | `aet.fao56_ks`, `aet.feddes` | ET reduction 0…1 | depletion / pressure head | Allen et al. (1998); Feddes et al. (1978) |
| FAO-56 dual Kc | `partition.fao56_dual_kc` | E + T with surface and root-zone balance | ETo, P, Kcb, u2, RHmin | Allen et al. (1998) |
| Shuttleworth-Wallace | `partition.shuttleworth_wallace` | two-source E + T | T, Rn, ea, u2, LAI | Shuttleworth & Wallace (1985) |
| Soil evaporation | `partition.ritchie`, `black`, `boesten_stroosnijder` | E after wetting | Ep(soil), P | Ritchie (1972); Black et al. (1969); Boesten & Stroosnijder (1986) |
| Stage-2 evaporation rate | `partition.shokri_or` | e2 by vapour diffusion below the vaporization plane [mm d-1] | T, RH (, d, φ) | Shokri & Or (2011); Moldrup et al. (2000) |
| Interception | `partition.gash`, `partition.rutter` | Ei | P (, Ep) | Gash et al. (1995); Rutter et al. (1971) |
| Snow sublimation | `partition.kuzmin` | E from snow | T, u, ea | Kuzmin (1953) |
| Palmer water balance | `indices.palmer_water_balance` | the bucket inside scPDSI (AET, runoff, storage); `evaporation="two_stage"` (also in `compute_scpdsi`) limits the surface layer to stage 1 (9 mm) + the stage-2 rate e2 | P, PET, AWC (, e2) | Palmer (1965); Shokri & Or (2011) |
| RDI, EDDI, ESI, aridity index | `indices.rdi`, `eddi`, `esi`, `aridity_index` | drought / aridity index | P, PET (, AET) | Tsakiris & Vangelis (2005); Hobbins et al. (2016); Anderson et al. (2011); UNEP (1992) |
| scPDSI | `indices.compute_scpdsi` | drought index | P, PET | Wells et al. (2004) |
| SPI | `indices.compute_spi` | drought index | P | McKee et al. (1993) |
| SPEI | `indices.compute_spei` | drought index | P, PET | Vicente-Serrano et al. (2010) |


### Forcing data

`etkit.forcing` returns weather data in one schema: pyet argument names as columns, and
site metadata (latitude, elevation, …) in `DataFrame.attrs`. Any method can then be called
with `et.forcing.call`:

```python
import etkit as et
from etkit.indices import compute_spei

df = et.forcing.dwd.daily("Chemnitz", start="1991-01-01")  # DWD open data, wind converted to 2 m
eto = et.forcing.call(et.pm_fao56, df)
eta = et.forcing.call(et.szilagyi, df)  # CR methods are meant for monthly means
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

Details in [docs/science.md](docs/science.md).


### Finding a method

```python
et.catalogue()                                  # every method: inputs with units, time step, parameters, output
et.catalogue(kind="AET", timestep="half-hourly")
et.catalogue(needs={"tmean", "rh", "rs", "wind", "elevation", "lat"})   # what runs on my data?
et.info("tseb_pt")                              # one method: inputs, units, time step, how to call it
```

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
| 12 | drought indices and the ET model inside them: SPEI/scPDSI with 9 PET methods (DWD Dresden-Klotzsche 1991–2026), Palmer's internal ET and storage, ESI; checked against measured soil water and eddy-covariance ET at ICOS DE-Tha |
| 13 | ET from vegetation physiology and surface temperature at ICOS DE-Tha: PT-JPL, PT-JPL-SM, MOD16, Tan et al. (2023), STIC, TSEB-PT; fAPAR from PAR sensors, half-hourly models aggregated, calibrated vs uncalibrated |

Sources (readable jupytext scripts) and the build command are in `docs/examples/src`.

The example notebooks in `docs/examples` come from pyet and have been switched to `import etkit`.

```python
import etkit as et
et.pm_fao56(tmean, wind, rn=rn, tmax=tmax, tmin=tmin, rh=rh, elevation=elevation)
```

pyet is compatible with both `pandas.Series` and `xarray.DataArray`, so point and gridded data work alike.
Most pyet methods are benchmarked against FAO-56 (Allen et al., 1998), McMahon et al. (2013) and Schrödter (1985).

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
