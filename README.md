# ETkit: A scikit-motivated collection of evapotranspiration models and drought indicators for hydrometeorology

Evapotranspiration (ET) is a long-standing challenge of ecohydrology and hydrometeorology. It closes both the water and
the energy balance, yet it is rarely measured and mostly estimated. Over seven decades this has produced
hundreds of methods and several excellent collections. Here we have pulled together the most prominent and trusted approaches:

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

**ETkit consolidates this wonderful work of many people. It does not claim to be novel.** The methods are theirs; we have put them side by
side behind one interface, corrected what we found, checked them against published examples, reference code and measurements, and brought them as up to date as we
could. Having them side by side allows a question that is hard to ask from within one method: *what does each of them assume about
how a landscape evaporates, and is that what we measure?* Some answers are [below](#what-we-found).

ETkit is a fork of [pyet](https://github.com/pyet-org/pyet) by Vremec, Collenteur and Birk. Status: early development
(`0.1.0.dev0`), by Conrad Jackisch (TU Bergakademie Freiberg).

## How it is organised

| | |
|:--|:--|
| **potential and reference ET** | from temperature-only formulas to FAO-56 Penman-Monteith (`et.PET`) |
| **actual ET** | soil-water buckets, complementary relationship, Budyko curves, vegetation and surface-temperature models (`et.AET`) |
| **partitioning** | soil evaporation, transpiration, interception, snow (`et.partition`) |
| **drought indices** | SPI, SPEI, scPDSI, combined indicators (`et.indices`) |
| **data** | readers for DWD, ICOS, FLUXNET and Meteostat (`et.forcing`) |
| **evaluation** | calibration, scores, feature importance, mutual information (`et.inspection`) |

All 78 methods are in one register that knows their inputs, units, time step, references and known weaknesses. They are used as in
scikit-learn: choose, `fit`, `predict`.

## How to use it

```
pip install -e .              # in a copy of this repository
pip install -e .[examples]    # with everything for the notebooks and the app
```

```python
import numpy as np, pandas as pd, etkit as et

day = np.arange(90)                                    # 90 days of synthetic station data
df = pd.DataFrame({"tmean": 15 + 4 * np.sin(day / 6), "tmax": 21 + 4 * np.sin(day / 6),
                   "tmin": 9 + 4 * np.sin(day / 6), "rh": 70.0, "rs": 18 + 5 * np.cos(day / 4),
                   "wind": 2.0, "precip": np.where(day % 7 == 0, 12.0, 0.0)},
                  index=pd.date_range("2024-05-01", periods=90))
df.attrs = et.forcing.site_attrs(lat_deg=51.0, lon=13.6, elevation=300.0)   # stores lat in radians

et.catalogue(needs=set(df) | set(df.attrs))            # the 31 methods that run on this table
et.info("pm_fao56")                                    # inputs, units, time step, how to call it
eto = et.PET("pm_fao56").predict(df)                   # reference ET [mm/d], a Series
eta = et.Pipeline(et.PET("pm_fao56"), et.AET("lascam")).predict(df)        # ET0 -> soil-water bucket -> ETa
eto_hourly = et.downscale.to_subdaily(eto, 51.0, 13.6, "1h", utc_offset=1)  # daily -> hourly, sum kept
```

Three ways in, from looking to programming:

- **App:** `streamlit run app/etkit_app.py`. Explore the methods at five stations, or upload your own table and download ET and drought indices.
  See [app/README.md](app/README.md).
- **Interactive notebook:** [00_explore.ipynb](docs/examples/00_explore.ipynb), one page with menus.
  [![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/cojacoo/ETkit/main?urlpath=lab/tree/docs/examples/00_explore.ipynb)
  starts it in the browser without installation (as soon as this repository is public).
- **Example notebooks:** [fourteen lessons](docs/examples/README.md), from a first PET to the comparison behind the next section.

| more | |
|:--|:--|
| [Methods](docs/methods.md) | units, which method for which data, all methods, registry and calibration |
| [Data](docs/data.md) | readers, stations, licences and citations |
| [Checks](docs/checks.md) | what has been tested against what, and what has not |
| [Scientific log](docs/science.md) | sources, decisions, bugs, results in detail |
| [Plan](PLAN.md) | what is open |
| [Sources](THIRD_PARTY.md) | software ETkit is built on, with licences |

## What we found

We compared 13 daily methods with each other, with the data that drive them and with ET measured by eddy covariance. Five stations, from the
Sahel to the Alps, serve as examples. The season is taken out, so this is about the differences from day to day on rain-free days of the growing season.
Full analysis: [notebook 14](docs/examples/14_comparing_methods.ipynb).

### Many methods, few ideas

Thirteen methods count as **about two independent ones**. They follow radiation (Priestley-Taylor, Makkink, Penman, FAO-56), dry and warm air
(Haude, Hargreaves), or add a store of soil water (buckets). Within a group they are nearly interchangeable: Penman and FAO-56 share
99 % of their information, three different buckets 95 %.

### Feature importance: what methods use is not what ET responds to

![Share of the importance of soil water, net radiation, temperature, dry air and wind for measured ET and for 13 methods](docs/_static/importance.png)

*Mean of the stations. For measured ET only the three where it can be predicted from these data.*

**Soil water** has a share of 5 % for measured ET at the alpine meadow, 29 % in the Sahel and 81 % at the Mediterranean forest. Ten of the
thirteen methods do not see it at all, wherever they are applied. They were never meant to: they describe the demand of the atmosphere, and the supply is left to the
user. Where FAO-56 looks at dry air and wind, ET does so much less.

### Mutual information: more inputs do not mean more knowledge

| | tells about measured ET | what soil water could still add |
|:--|--:|--:|
| *net radiation alone* | *37 %* | |
| *soil water alone* | *33 %* | |
| Hargreaves | 22 % | 32 % |
| FAO-56 | 25 % | 37 % |
| Priestley-Taylor | 40 % | 33 % |
| soil-water bucket on Priestley-Taylor | 58 % | 20 % |

(100 % would determine measured ET; about 5 % comes by chance.) FAO-56 tells less about measured ET than the net radiation that goes into
it. The simplest of all additions, a bucket of soil water with three calibrated numbers, gains the most.

**Where it depends on the place:** at the moist alpine meadow almost any method will do (most 70–80 %). At the dry Mediterranean forest, methods without a water
store know practically nothing (0–10 %), the buckets 70 %. The station decides whether the choice of method matters.

### Ecophysical reality and model conceptions

Every method is a hypothesis about what limits evaporation. Set against measurements:

| the conception | what we measure | hence |
|:--|:--|:--|
| *The atmosphere demands, the surface delivers* (all reference ET) | Below a threshold of soil water ET follows the supply, at all five stations. Above it, water hardly matters. | Ask first on which side of the threshold you are. |
| *Dry air and wind always increase ET* (Penman, FAO-56 with a fixed surface resistance) | The response to dry air changes sign: positive at the forests, negative at the crop and in the Sahel. Plants close their stomata, though dry vegetation also makes dry air. | The right mean after calibration does not mean the right response ([Schymanski & Or 2017](https://doi.org/10.5194/hess-21-685-2017)). |
| *Radiation pays for evaporation* (Priestley-Taylor) | True on moist grass and crops. In the wet spruce forest heat flows from the air *down* to the canopy in two of three daytime half-hours. | Wet forest canopies need interception, not a higher coefficient. |
| *ET follows the sun through the day* | On dry soil it moves to the morning, by 37 min at the Mediterranean forest and 6 min at the crop. No method does this. | Daily methods hide it; half-hourly ones get it wrong. |
| *A warm surface reveals water stress* (STIC, TSEB) | On dry soil they hardly respond to soil water and can give several times the measured ET. | Do not use them there unchecked. |
| *A bucket is a soil* | Crude, but the right control. On dry soil, measured soil water still adds 9–30 %. | Measure soil water before adding a better wind sensor. |

**A guide, not a rule**

- *Moist soil, grass or crop:* Priestley-Taylor or Makkink. More inputs bring little.
- *Dry or seasonally dry:* any of these **with** a soil-water bucket, calibrated if ET is measured nearby.
- *Forest in rain:* add interception (`et.partition.gash`).
- *Reference ET for irrigation:* FAO-56, with a crop and a stress coefficient. That is what it was made for.

**Limits.** Five stations are examples, not a sample of the world. Measured ET is corrected to close the energy balance, which ties it to radiation; without
the correction the numbers change by a few percent and the order stays. At the Mediterranean forest, rain stands in for soil water. Importance and
information show association, not cause.

## Citing and acknowledging

ETkit has no release yet. Please cite the repository ([CITATION.cff](CITATION.cff)), **the papers of the methods you use**
(`et.info(name)`, [bibliography](docs/etkit_references.bib)) and **the data** ([how](docs/data.md#licences-and-citations)). For the methods inherited from pyet, cite:

> Vremec, M., Collenteur, R. A., and Birk, S.: PyEt v1.3.1: a Python package for the estimation of potential evapotranspiration,
> Geosci. Model Dev., 17, 7083–7103, https://doi.org/10.5194/gmd-17-7083-2024, 2024.

ETkit stands on **pyet** by Matevz Vremec, Raoul Collenteur and Steffen Birk, which is its code base. The drought indices
started from **climate_indices** (James Adams); the ecophysiological and thermal methods were checked against the code of
**NASA JPL**, of **Hector Nieto** (pyTSEB) and of **Maik Renner** and **Claire Brenner**, whose work also led to the
time-of-day test; the bucket models come from **MARRMoT** (Wouter Knoben and co-authors), and Morton's models follow
**McMahon et al.** and the R package of **Danlu Guo** and co-authors. The measurements are the work of the station teams of **ICOS** and
**FLUXNET** and of the **Deutscher Wetterdienst**. Details and licences: [THIRD_PARTY.md](THIRD_PARTY.md).

ETkit is free under the [MIT licence](LICENSE), as pyet is.
