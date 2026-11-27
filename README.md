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
pip install -e .            # core
pip install -e .[drought]   # + drought indices (scipy)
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
| Brutsaert-Stricker (AA) | `brutsaert_stricker` | ETact, advection-aridity CR | T, RH, R, u2, Lat., El. | Brutsaert & Stricker (1979) |
| Granger-Gray | `granger_gray` | ETact, generalised Penman | T, RH, R, u2, Lat., El. | Granger & Gray (1989) |
| Bucket models | `aet.bucket.evap_1` … `evap_23`, `et.AET("evap_19")` | ETact, MARRMoT stress functions with a single-store water balance | P, PET | Knoben et al. (2019); Burns et al. (2026) |
| Budyko curves | `aet.budyko.budyko`, `aet.fu`, `aet.choudhury_yang`, `aet.turc_pike`, `aet.zhang` | long-term ETact | P, PET | Budyko (1974); Fu (1981); Choudhury (1999); Zhang et al. (2001) |
| Stress factors | `aet.fao56_ks`, `aet.feddes` | ET reduction 0…1 | depletion / pressure head | Allen et al. (1998); Feddes et al. (1978) |
| scPDSI | `indices.compute_scpdsi` | drought index | P, PET | Wells et al. (2004) |
| SPI | `indices.compute_spi` | drought index | P | McKee et al. (1993) |
| SPEI | `indices.compute_spei` | drought index | P, PET | Vicente-Serrano et al. (2010) |

`etkit.indices` needs scipy: `pip install -e .[drought]`.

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

## Changes to pyet

| Function | Change | Reason |
|:--|:--|:--|
| `penman` | default `aw=2.626, bw=1.381` (pyet: `aw=1, bw=0.537`) | Penman (1948) wind function in SI units; the pyet default lacked the factor 2.626, so PET was about 23 % too low |

Details in [docs/science.md](docs/science.md).

## Examples and documentation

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
