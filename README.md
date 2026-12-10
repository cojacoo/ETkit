# ETkit: A scikit-motivated collection of evapotranspiration models and drought indicators for hydrometeorology

[![Tests](https://github.com/cojacoo/ETkit/actions/workflows/ci-testing.yml/badge.svg)](https://github.com/cojacoo/ETkit/actions/workflows/ci-testing.yml)
[![PyPI](https://img.shields.io/pypi/v/ETkit)](https://pypi.org/project/ETkit/)
[![Documentation](https://readthedocs.org/projects/etkit/badge/?version=latest)](https://etkit.readthedocs.io)
[![Streamlit app](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://et-kit.streamlit.app)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/cojacoo/ETkit/main?urlpath=lab/tree/docs/examples/00_explore.ipynb)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue)](https://github.com/cojacoo/ETkit/blob/main/LICENSE)

Evapotranspiration (ET) is a long-standing challenge of ecohydrology and hydrometeorology. It closes both the water and the energy balance, yet it is rarely measured and mostly estimated. Over seven decades this has produced hundreds of methods and several excellent collections, which are actually based on rather few conceptual ideas. Here we have pulled together the most prominent and trusted approaches based on reviews and existing packages.

**Packages we forked or re-implemented**

| package | what ETkit takes from it |
|:--|:--|
| [pyet](https://github.com/pyet-org/pyet) (Vremec, Collenteur & Birk, [2024](https://doi.org/10.5194/gmd-17-7083-2024)) | potential and reference ET; its code is the starting point of ETkit |
| [MARRMoT](https://github.com/wknoben/MARRMoT) (Knoben et al., [2019](https://doi.org/10.5194/gmd-12-2463-2019)) | actual ET from soil-water stores |
| R package [Evapotranspiration](https://cran.r-project.org/package=Evapotranspiration) (Guo et al., [2016](https://doi.org/10.1016/j.envsoft.2015.12.019)) | Morton's models, benchmarks |
| [JPL evapotranspiration algorithms](https://github.com/JPL-Evapotranspiration-Algorithms) (Fisher, Purdy, Mu, Mallick and colleagues) | vegetation and surface-temperature models: PT-JPL, PT-JPL-SM, MOD16, STIC |
| [pyTSEB](https://github.com/hectornieto/pyTSEB) (Nieto) | two-source energy balance of soil and canopy (Norman et al. 1995) |
| [phase lags of ET](https://github.com/ClaireBrenner/2018_DiurnalEvaporation) (Renner, Brenner et al., [2019](https://doi.org/10.5194/hess-23-515-2019)) | test of models by the time of day; reference runs of pyTSEB |
| [climate_indices](https://github.com/monocongo/climate_indices) (Adams) | drought indices: SPI, SPEI, PDSI |
| [PyDRGHT](https://github.com/TerziTB/PyDRGHT) (Terzi, [2026](https://doi.org/10.1016/j.envsoft.2025.106847)) | drought events, standardised and multivariate drought indices |

**Reviews and concepts we follow**

| topic | source |
|:--|:--|
| reference ET, crop and stress coefficients | FAO-56 ([Allen et al. 1998](https://www.fao.org/4/x0490e/x0490e00.htm)) |
| potential and actual ET, with worked examples | [McMahon et al. (2013)](https://doi.org/10.5194/hess-17-1331-2013); GERICS lexicon of evaporation (2012, in German) |
| what Penman-Monteith leaves out | [Schymanski & Or (2017)](https://doi.org/10.5194/hess-21-685-2017) |
| actual ET from soil water | [Burns et al. (2026)](https://doi.org/10.5194/hess-30-4509-2026) |
| complementary relationship | [Szilagyi (2021)](https://doi.org/10.1016/j.jhydrol.2020.125916) |
| soil evaporation and its two stages | [Or et al. (2013)](https://doi.org/10.2136/vzj2012.0163), [Shokri & Or (2011)](https://doi.org/10.1029/2010WR010284), [Lehmann & Or (2024)](https://doi.org/10.1016/j.jhydrol.2024.130800) |
| plants that optimise water loss against carbon gain | [Tan et al. (2023)](https://doi.org/10.1016/j.agrformet.2023.109478) |
| drought: self-calibrating PDSI | [Wells et al. (2004)](https://doi.org/10.1175/1520-0442%282004%29017%3C2335:ASPDSI%3E2.0.CO;2) |
| drought: SPEI | [Vicente-Serrano et al. (2010)](https://doi.org/10.1175/2009JCLI2909.1), [Beguería et al. (2014)](https://doi.org/10.1002/joc.3887) |
| drought: combined indicators | European Drought Observatory ([Cammalleri et al. 2021](https://doi.org/10.5194/nhess-21-481-2021)), Australian monitor ([Guillory et al. 2023](https://doi.org/10.1016/j.envsoft.2023.105852)) |

**Measurements that let us check:** the eddy-covariance stations of [ICOS](https://www.icos-cp.eu) and [FLUXNET](https://fluxnet.org)
(ICOS RI et al. 2026, [doi:10.18160/JX1S-VXZQ](https://doi.org/10.18160/JX1S-VXZQ); [every station's citation](docs/data.md#licences-and-citations)), and weather data of the
[Deutscher Wetterdienst](https://opendata.dwd.de) and [Meteostat](https://meteostat.net).

The [full list](THIRD_PARTY.md) has all software, licences and roles, the [bibliography](docs/etkit_references.bib) all papers.

**ETkit consolidates the wonderful work of many people.** The methods have been developed by them. We have put them side by side behind one coherent interface, corrected what we found, checked them against published examples, reference code and measurements, and brought them as up to date as we could. 

Besides practical concerns, this collection is motivated by an overarching question: *what does each method assume about how a landscape evaporates, and is that what we measure?* Some answers are [below](#what-we-found).

Status: early development (version 0.1.0), by [Conrad Jackisch](https://orcid.org/0000-0001-7389-1201) (TU Bergakademie Freiberg).

## How it is organised

| |                                                                                                                     |
|:--| :------------------------------------------------------------------------------------------------------------------ |
| **potential and reference ET** | from simple temperature-only formulas to FAO-56 Penman-Monteith models (`et.PET`)                                   |
| **actual ET** | soil-water buckets, complementary relationship, Budyko curves, vegetation and surface-temperature models (`et.AET`) |
| **partitioning** | soil evaporation, transpiration, interception, snow (`et.partition`)                                                |
| **drought indices** | SPI, SPEI, scPDSI, combined indicators (`et.indices`)                                                               |
| **data** | readers for DWD, ICOS, FLUXNET and Meteostat (`et.forcing`)                                                         |
| **evaluation** | calibration, scores, feature importance, mutual information (`et.inspection`)                                       |

All 78 methods are registered consistently with their inputs, units, time step, references and known weaknesses. They are used as in scikit-learn: choose, `fit`, `predict`.

## How to use it

```
pip install "ETkit[meteostat]"     # the package, with weather data for the example below

git clone https://github.com/cojacoo/ETkit.git && cd ETkit
pip install -e .[examples]    # with everything for the notebooks and the app
```

```python
from datetime import date
import meteostat
import etkit as et

station = meteostat.stations.meta("10488")             # Dresden-Klotzsche; meteostat.stations.nearby(...) finds yours
daily = meteostat.daily(station.id, date(2023, 1, 1), date(2024, 12, 31)).fetch()
df = et.forcing.from_meteostat(daily, station.latitude, station.elevation, station.longitude)

et.catalogue(needs=set(df) | set(df.attrs))            # the 22 methods that run on these data
et.info("pm_fao56")                                    # inputs, units, time step, how to call it
eto = et.PET("pm_fao56").predict(df)                   # reference ET [mm/d]: 868 mm in 2024
eta = et.Pipeline(et.PET("pm_fao56"), et.AET("lascam")).predict(df)        # actual ET, with a soil-water bucket: 558 mm
```

As documentation and testbed, we provide [documentation pages](https://etkit.readthedocs.io), example notebooks and a streamlit app:

- **App:** [et-kit.streamlit.app](https://et-kit.streamlit.app), or on your computer `streamlit run app/etkit_app.py`. Explore the methods at five stations, or upload your own table and download ET and drought indices.
  See [app/README.md](app/README.md).
- **Interactive notebook:** [00_explore.ipynb](docs/examples/00_explore.ipynb), one page with menus.
  [Binder](https://mybinder.org/v2/gh/cojacoo/ETkit/main?urlpath=lab/tree/docs/examples/00_explore.ipynb)
  starts it in the browser without installation.
- **Example notebooks:** [fourteen lessons](docs/examples/README.md), from a first PET to the comparison behind the next section.

| more                              | |
| :-------------------------------- |:--|
| [Methods](docs/methods.md)        | units, which method for which data, all methods, registry and calibration |
| [Data](docs/data.md)              | readers, stations, licences and citations |
| [Checks](docs/checks.md)          | what has been tested against what, and what has not |
| [Scientific log](docs/science.md) | sources, decisions, bugs, results in detail |
| [Sources](THIRD_PARTY.md)         | software ETkit is built on, with licences |
| [Plan](PLAN.md)                   | what is open |

## What we found

We compared 13 daily methods with each other, with the data that drive them and with ET measured by eddy covariance. Five stations of ICOS and FLUXNET (from the Sahel to the Alps) serve as examples. The season is taken out, so this is about the differences from day to day on rain-free days of the growing season. Full analysis: [notebook 14](docs/examples/14_comparing_methods.ipynb).

### Many methods, few ideas

Thirteen methods count as **about two independent ones**. They follow radiation (Priestley-Taylor, Makkink, Penman, FAO-56), dry and warm air
(Haude, Hargreaves), or add a store of soil water (buckets). Within a group they are nearly interchangeable: Penman and FAO-56 share
99 % of their information, three different buckets 95 %.

### Feature importance: what methods use is not what ET responds to

![Share of the importance of soil water, net radiation, temperature, dry air and wind for measured ET and for 13 methods](docs/_static/importance.png)

*Mean of the stations. For measured ET only the three where it can be predicted from these data.*

**Soil water** has a share of 5 % for measured ET at the alpine meadow, 29 % in the Sahel and 81 % at the Mediterranean forest. Ten of the thirteen methods do not include it. They were never meant to: they describe the demand of the atmosphere and leave the supply to the user.

### Mutual information: more inputs do not mean more knowledge

| | tells about measured ET | what soil water could still add |
|:--|--:|--:|
| *net radiation alone* | *37 %* | |
| *soil water alone* | *33 %* | |
| Hargreaves | 22 % | 32 % |
| FAO-56 | 25 % | 37 % |
| Priestley-Taylor | 40 % | 33 % |
| soil-water bucket on Priestley-Taylor | 58 % | 20 % |

(100 % would determine measured ET; about 5 % comes by chance.)

Interestingly, FAO-56 tells less about measured ET than the net radiation that goes into
it. The simplest of all additions, a bucket of soil water with three calibrated numbers, gains the most.

**Where it depends on the place:** at the moist alpine meadow almost any method will do (most 70–80 %). At the dry Mediterranean forest, methods without a water
store know practically nothing (0–10 %), the buckets 70 %. It depends on the local situation whether and how much the choice of method matters.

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

**A suggested guide as first attempt**

- *Moist soil, grass or crop:* Priestley-Taylor or Makkink. More inputs bring little.
- *Dry or seasonally dry:* any of these **with** a soil-water bucket, calibrated if ET is measured nearby.
- *Forest in rain:* add interception (`et.partition.gash`).
- *Reference ET for irrigation:* FAO-56, with a crop and a stress coefficient. That is what it was made for.

**Limits.** Five stations are examples, not a sample of the world. Measured ET is corrected to close the energy balance, which ties it to radiation. At the Mediterranean forest, rain stands in for soil water. Importance and information show association, not cause. Please [raise issues](https://github.com/cojacoo/ETkit/issues) or fork if you want to contribute.

## AI statement

ETkit was written in collaboration with an AI assistant (Claude Opus 5.5, Anthropic), which drafted code, tests and documentation under the direction of Conrad. The code has been reviewed and tested ([checks](docs/checks.md)), but it may still contain errors. Please verify results before you rely on them, and [report](https://github.com/cojacoo/ETkit/issues) what you find.

## Citing and acknowledging

Please cite ETkit ([CITATION.cff](CITATION.cff)), **the papers of the methods you use**
(`et.info(name)`, [bibliography](docs/etkit_references.bib)) and **the data** ([how](docs/data.md#licences-and-citations)). 

For the methods inherited from pyet, cite:
> Vremec, M., Collenteur, R. A., and Birk, S.: PyEt v1.3.1: a Python package for the estimation of potential evapotranspiration,
> Geosci. Model Dev., 17, 7083–7103, https://doi.org/10.5194/gmd-17-7083-2024, 2024.

We thank the authors of the packages and reviews listed above, whose work ETkit consolidates, and the station teams of **ICOS** and **FLUXNET** and the **Deutscher Wetterdienst** for the measurements. Details and licences: [THIRD_PARTY.md](THIRD_PARTY.md).

ETkit is free under the [MIT licence](LICENSE).
