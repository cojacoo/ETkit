"""Method registry: machine-readable metadata for every ETkit method.

Drivers are read from the function signatures, so they cannot drift from the
code. Family, ancestry, references and free parameters are curated here. See
``docs/science.md`` (phase 2) for the sources and the decisions taken.

>>> et.registry.query(family="radiation", needs={"tmean", "rs"})
>>> et.registry.genealogy()
"""

import inspect
import re
from dataclasses import dataclass, field
from itertools import product

import pandas as pd

from . import aet, combination, radiation, temperature
from .aet import bucket
from . import indices, partition, pet_extra
from .forcing.standard import ATTRS, COLUMNS

# Signature arguments that are meteorological or site drivers, not parameters.
DRIVERS = set(COLUMNS) | set(ATTRS) | {"rn", "g", "nn", "rso", "tdew", "py"}

# Alternatives for driver groups that pyet resolves internally
# (calc_rad_net needs rn, or rs / sunshine n with latitude and elevation; calc_ea
# needs rh, ea or tmin). One driver of every group is needed. Used by query(needs=...).
HUMIDITY = ("rh", "ea", "tmin")
PRESSURE = ("pressure", "elevation")
RADIATION = (("rn", "rs", "n"), ("rn", "lat"), ("rn", "elevation"))
RAD_NO_SUN = (("rn", "rs"), ("rn", "lat"), ("rn", "elevation"))   # complementary methods: no sunshine

# Series that are easy to get come first: decides between alternatives in Method.simplest.
EASY = ("lat", "elevation", "wind_height", "canopy_height", "tmean", "precip", "prcp", "tmin", "tmax", "rh", "wind", "pet",
        "ep", "eto", "rs", "n", "pressure", "ea", "rn")


@dataclass(frozen=True)
class Method:
    name: str
    func: object
    kind: str  # PET | AET | partition (E+T) | E | Ei | index
    family: str
    year: int
    reference: tuple  # bibtex keys of the original method
    parents: tuple = ()
    params: tuple = ()  # free (calibratable) parameter names
    bounds: dict = None  # {param: (low, high)}; default box in Estimator.fit otherwise
    any_of: tuple = ()  # driver groups of which at least one is needed
    timestep: str = "daily"
    surface: str = None
    calibrated: str = None  # region/climate of the original calibration
    known_bias: str = None
    taxonomy_burns2026: str = None  # Burns et al. (2026) Table 2 features (bucket models)
    alias: str = None               # readable name accepted by get(), e.g. "lascam" for evap_19
    source_models: str = None       # models that use the method (MARRMoT functions)
    validity: dict = None           # published performance notes, e.g. {"rank_burns2026": 1}
    inputs: dict = None             # method-specific input descriptions overriding the schema, e.g. 14:00 values
    drivers: dict = field(init=False, compare=False)

    def __post_init__(self):
        sig = inspect.signature(self.func).parameters.values()
        req = tuple(p.name for p in sig if p.default is p.empty)
        opt = tuple(p.name for p in sig
                    if p.default is not p.empty and p.name in DRIVERS)
        object.__setattr__(self, "drivers", {"required": req, "optional": opt})

    @property
    def defaults(self):
        """Default values of the free parameters, from the signature."""
        sig = inspect.signature(self.func).parameters
        return {p: sig[p].default for p in self.params}

    def runs_with(self, available):
        available = set(available)
        return set(self.drivers["required"]) <= available and all(
            available & set(g) for g in self.any_of)

    def simplest(self, have=()):
        """The smallest set of inputs that runs the method, given the inputs you ``have``."""
        def cost(use):
            new = use - set(have)
            return (len(new - set(EASY[:4])), sum(EASY.index(d) if d in EASY else len(EASY) for d in new))
        sets = (set(self.drivers["required"]) | set(c) for c in product(*self.any_of))
        return min(sets, key=lambda use: (*cost(use), sorted(use)))


_C = dict(any_of=(*RADIATION, HUMIDITY, PRESSURE))  # combination methods
_ = [
    # --- combination (Penman line) ---
    Method("penman", combination.penman, "PET", "combination", 1948,
           ("penman_natural_1948",), params=("aw", "bw"), surface="open water / grass", **_C),
    Method("pm", combination.pm, "PET", "combination", 1965,
           ("monteith_evaporation_1965",), ("penman",), **_C),
    Method("pm_asce", combination.pm_asce, "PET", "combination", 2005,
           ("walter_asces_2000", "monteith_evaporation_1965"), ("pm",),
           surface="reference grass (os) / alfalfa (rs)", **_C),
    Method("pm_fao56", combination.pm_fao56, "PET", "combination", 1998,
           ("allen_crop_1998",), ("pm",), surface="reference grass, 0.12 m", **_C),
    Method("kimberly_penman", combination.kimberly_penman, "PET", "combination", 1982,
           ("wright_new_1982",), ("penman",), calibrated="Kimberly, Idaho (USA)", **_C),
    Method("thom_oliver", combination.thom_oliver, "PET", "combination", 1977,
           ("thom_penmans_1977",), ("penman", "pm"), params=("aw", "bw"), **_C),
    # --- equilibrium / radiation ---
    Method("priestley_taylor", combination.priestley_taylor, "PET", "radiation", 1972,
           ("priestley_assessment_1972",), ("penman",), params=("alpha",),
           any_of=(*RADIATION, ("rn", *HUMIDITY[::2]), PRESSURE), surface="wet surface (minimal advection)"),
    Method("makkink", radiation.makkink, "PET", "radiation", 1957,
           ("makkink_testing_1957",), ("penman",), params=("k",),
           calibrated="Netherlands (grass)", any_of=(PRESSURE,)),
    Method("makkink_knmi", radiation.makkink_knmi, "PET", "radiation", 1957,
           ("makkink_testing_1957",), ("makkink",), calibrated="Netherlands (KNMI)"),
    Method("fao_24", radiation.fao_24, "PET", "radiation", 1977,
           ("jensen_evapotranspiration_1990",), ("makkink",), any_of=(PRESSURE,)),
    Method("turc", radiation.turc, "PET", "radiation", 1961,
           ("turc_estimation_1961",), params=("k",), calibrated="France, North Africa"),
    Method("jensen_haise", radiation.jensen_haise, "PET", "radiation", 1963,
           ("jensen_estimating_1963",), params=("cr",), calibrated="western USA (arid)", any_of=(("rs",),)),
    Method("abtew", radiation.abtew, "PET", "radiation", 1996,
           ("abtew_evapotranspiration_1996",), params=("k",), calibrated="South Florida (USA)"),
    Method("mcguinness_bordne", radiation.mcguinness_bordne, "PET", "radiation", 1972,
           ("mcguinness_comparison_1972",), params=("k",),
           calibrated="Coshocton, Ohio (USA), lysimeters"),
    # --- temperature ---
    Method("oudin", radiation.oudin, "PET", "temperature", 2005,
           ("oudin_which_2005",), ("jensen_haise", "mcguinness_bordne"),
           params=("k1", "k2"), calibrated="308 catchments, France/USA/Australia"),
    Method("hargreaves", radiation.hargreaves, "PET", "temperature", 1982,
           ("hargreaves_estimating_1982",), params=("k",),
           calibrated="Davis, California (USA), lysimeter"),
    Method("thornthwaite", temperature.thornthwaite, "PET", "temperature", 1948,
           ("thornthwaite_approach_1948", "willmott_climatology_1985"), timestep="monthly or daily",
           calibrated="central/eastern USA"),
    Method("blaney_criddle", temperature.blaney_criddle, "PET", "temperature", 1952,
           ("blaney_determining_1952",), params=("k",), calibrated="western USA (irrigated)"),
    Method("hamon", temperature.hamon, "PET", "temperature", 1963,
           ("hamon_estimating_1963",), params=("k",)),
    Method("linacre", temperature.linacre, "PET", "temperature", 1977,
           ("linacre_simple_1977",), ("penman",), any_of=(("tdew", "tmax"), ("tdew", "tmin"))),
    # --- humidity ---
    Method("haude", temperature.haude, "PET", "humidity", 1955,
           ("haude_determination_1955",), params=("k",), calibrated="Germany",
           inputs={"tmean": "air temperature at 14:00, NOT the daily mean [°C]",
                   "rh": "relative humidity at 14:00, NOT the daily mean [%]"},
           known_bias="Daily means halve the vapour pressure deficit (−35 % at Dresden). With daily data use haude_daily."),
    Method("haude_daily", pet_extra.haude_daily, "PET", "humidity", 1955,
           ("haude_determination_1955",), ("haude",), params=("k",),
           calibrated="monthly factors fitted to DWD's Haude PET (AMBAV VPGH, model output) at Dresden-Klotzsche "
                      "1991–2010; validated 2011–2025 (+2 %) and at Chemnitz (+7 %)"),
    Method("romanenko", temperature.romanenko, "PET", "humidity", 1961,
           ("romanenko_computation_1961",), params=("k",), calibrated="former USSR"),
    Method("turc_wendling", pet_extra.turc_wendling, "PET", "radiation", 1995,
           ("wendling_berechnung_1995",), ("turc",), calibrated="Germany (grass reference)"),
    Method("penman_open_water", pet_extra.penman_open_water, "PET", "combination", 1956,
           ("mcmahon_estimating_2013",), ("penman",), params=("aw", "bw"), surface="open water",
           **_C),
    Method("mcnaughton_black", pet_extra.mcnaughton_black, "PET", "imposed", 1973,
           ("mcnaughton_study_1973",), params=("rs_canopy",), bounds={"rs_canopy": (10.0, 2000.0)},
           surface="tall well-coupled canopy (forest)", any_of=(("rh", "ea"), PRESSURE)),
    Method("morton_crwe", aet.morton_crwe, "PET", "complementary", 1983,
           ("morton_operational_1983b", "mcmahon_estimating_2013"), ("morton_crae",),
           surface="shallow lake", timestep="monthly"),
    # --- complementary relationship (actual ET) ---
    Method("morton_crae", aet.morton_crae, "AET", "complementary", 1983,
           ("morton_operational_1983", "mcmahon_estimating_2013"), ("penman", "priestley_taylor"),
           timestep="monthly", calibrated="Canada, USA, Africa, Australia (Morton 1983a)", any_of=(("precip",),)),
    Method("szilagyi_jozsa", aet.szilagyi_jozsa, "AET", "complementary", 2008,
           ("szilagyi_new_2008", "bouchet_evapotranspiration_1963"), ("penman", "priestley_taylor"), params=("alpha",),
           any_of=(*RAD_NO_SUN, HUMIDITY, PRESSURE, ("wind",)), timestep="monthly (recommended)"),
    Method("szilagyi", aet.szilagyi, "AET", "complementary", 2017,
           ("szilagyi_calibration-free_2017", "szilagyi_thermodynamic_2021"),
           ("szilagyi_jozsa",), params=("alpha",), any_of=(*RAD_NO_SUN, HUMIDITY, PRESSURE),
           timestep="monthly (recommended)"),
    Method("brutsaert_stricker", aet.brutsaert_stricker, "AET", "complementary", 1979,
           ("brutsaert_advection-aridity_1979",), ("penman", "priestley_taylor"),
           params=("alpha",), any_of=(*RAD_NO_SUN, HUMIDITY, PRESSURE), timestep="monthly (recommended)"),
    Method("granger_gray", aet.granger_gray, "AET", "complementary", 1989,
           ("granger_evaporation_1989",), ("penman",), any_of=(*RAD_NO_SUN, HUMIDITY, PRESSURE), timestep="daily or monthly"),
    # --- ecophysiological constraints / optimality (need fAPAR) ---
    Method("pt_jpl", aet.pt_jpl, "AET", "ecophysiological", 2008, ("fisher_global_2008",),
           ("priestley_taylor",), params=("alpha",), bounds={"alpha": (0.3, 2.0)}, surface="vegetation (fAPAR)", calibrated="global FLUXNET (no site calibration)"),
    Method("pt_jpl_sm", aet.pt_jpl_sm, "AET", "ecophysiological", 2018, ("purdy_smap_2018",),
           ("pt_jpl",), params=("alpha", "canopy_height"), bounds={"alpha": (0.3, 2.0), "canopy_height": (0.5, 60.0)},
           surface="vegetation (fAPAR, soil water)"),
    Method("tan2023", aet.tan2023, "AET", "optimality", 2023,
           ("tan_towards_2023", "wang_towards_2017", "stocker_p-model_2020"), ("pm",),
           params=("et_pet",), bounds={"et_pet": (0.1, 1.0)}, timestep="weekly",
           surface="vegetation (fAPAR, CO2)"),
    Method("pm_jpl", aet.pm_jpl, "AET", "ecophysiological", 2011, ("mu_improvements_2011",), ("pm",),
           params=("cl_scale",), bounds={"cl_scale": (0.2, 5.0)}, timestep="daily or half-hourly",
           surface="vegetation (fAPAR, biome)"),
    # --- thermal: radiometric surface temperature (instantaneous) ---
    Method("stic", aet.stic, "AET", "thermal", 2014, ("mallick_surface_2014", "mallick_reintroducing_2015"),
           ("pm", "priestley_taylor"), params=("alpha",), bounds={"alpha": (0.5, 2.0)},
           timestep="half-hourly (instantaneous)",
           inputs={"rn": "net radiation, half-hourly rate [MJ m-2 d-1 equivalent = W m-2 × 0.0864]"}),
    Method("tseb_pt", aet.tseb_pt, "AET", "thermal", 1995, ("norman_source_1995", "kustas_evaluation_1999"),
           ("priestley_taylor",), params=("alpha",), bounds={"alpha": (0.5, 2.0)},
           timestep="half-hourly (instantaneous)", surface="vegetation (LAI, canopy height)",
           inputs={"rn": "net radiation, half-hourly rate [MJ m-2 d-1 equivalent = W m-2 × 0.0864]"}),
    # --- Budyko curves (long-term water balance) ---
    Method("budyko", aet.budyko.budyko, "AET", "budyko", 1974,
           ("budyko_climate_1974",), timestep="long-term"),
    Method("fu", aet.fu, "AET", "budyko", 1981, ("fu_calculation_1981", "zhang_rational_2004"), ("budyko",),
           params=("omega",), bounds={"omega": (1.0, 10.0)}, timestep="long-term"),
    Method("choudhury_yang", aet.choudhury_yang, "AET", "budyko", 1999,
           ("choudhury_evaluation_1999", "yang_new_2008"), ("budyko",), params=("n",),
           bounds={"n": (0.3, 10.0)}, timestep="long-term"),
    Method("turc_pike", aet.turc_pike, "AET", "budyko", 1964, ("turc_bilan_1954", "pike_estimation_1964"), ("budyko",),
           params=("nu",), bounds={"nu": (0.3, 10.0)}, timestep="long-term"),
    Method("zhang", aet.zhang, "AET", "budyko", 2001, ("zhang_response_2001",), ("budyko",),
           params=("w",), bounds={"w": (0.0, 5.0)}, timestep="long-term"),
    # --- partitioning (E, T, Ei) ---
    Method("fao56_dual_kc", partition.fao56_dual_kc, "partition", "crop coefficient", 1998,
           ("allen_crop_1998",), ("pm_fao56",)),
    Method("shuttleworth_wallace", partition.shuttleworth_wallace, "partition", "combination",
           1985, ("shuttleworth_evaporation_1985",), ("pm",)),
    Method("ritchie", partition.ritchie, "E", "soil evaporation", 1972, ("ritchie_model_1972",),
           ("black",)),
    Method("black", partition.black, "E", "soil evaporation", 1969, ("black_prediction_1969",)),
    Method("boesten_stroosnijder", partition.boesten_stroosnijder, "E", "soil evaporation", 1986,
           ("boesten_simple_1986",), ("black",)),
    Method("kuzmin", partition.kuzmin, "E", "snow sublimation", 1953, ("gerics_lexikon_2012",)),
    Method("rutter", partition.rutter, "Ei", "interception", 1971, ("rutter_predictive_1971",),
           timestep="hourly"),
    Method("gash", partition.gash, "Ei", "interception", 1995,
           ("gash_analytical_1979", "gash_estimating_1995"), ("rutter",), timestep="storm/daily"),
    # --- drought and aridity indices ---
    Method("spi", indices.compute_spi, "index", "drought", 1993, ("mckee_relationship_1993",),
           timestep="monthly"),
    Method("spei", indices.compute_spei, "index", "drought", 2010,
           ("vicente-serrano_multiscalar_2010", "begueria_standardized_2014"), ("spi",), timestep="monthly"),
    Method("scpdsi", indices.compute_scpdsi, "index", "drought", 2004,
           ("palmer_meteorological_1965", "wells_self-calibrating_2004"), timestep="monthly"),
    Method("rdi", indices.rdi, "index", "drought", 2005, ("tsakiris_establishing_2005",),
           timestep="monthly"),
    Method("eddi", indices.eddi, "index", "drought", 2016, ("hobbins_evaporative_2016",),
           timestep="monthly"),
    Method("esi", indices.esi, "index", "drought", 2011, ("anderson_evaluation_2011",),
           timestep="monthly"),
    Method("cdi", indices.compute_cdi, "index", "combined drought", 2021,
           ("edo_cdi_2026", "cammalleri_revision_2021", "sepulcre-canto_development_2012"), ("spi",), timestep="dekadal",
           known_bias="soil-water and fAPAR anomalies need a baseline of 10+ years"),
    Method("percentile_cdi", indices.percentile_cdi, "index", "combined drought", 2023,
           ("guillory_drought_2023",), ("spi",), timestep="monthly",
           calibrated="Australia (default weights)"),
    Method("msdi", indices.msdi, "index", "combined drought", 2014, ("hao_nonparametric_2014",),
           timestep="monthly", known_bias="shifted to the dry side: SPI class limits do not apply"),
    Method("standardized", indices.standardized, "index", "drought", 2013, ("bloomfield_analysis_2013",),
           timestep="monthly", inputs={"x": "soil water, groundwater level, streamflow or any other series"}),
    Method("edi", indices.edi, "index", "drought", 1999, ("byun_objective_1999",), timestep="daily"),
    Method("aridity_index", indices.aridity_index, "index", "aridity", 1992,
           ("middleton_world_1992",), timestep="long-term"),
] + [
    # --- single-store bucket models with MARRMoT stress functions ---
    Method(f"evap_{n}", bucket.MODELS[f"evap_{n}"], "AET", "bucket", 2019,
           ("knoben_modular_2019", "burns_systematic_2026"), params=("smax",) + tuple(b),
           bounds={"smax": (10.0, 1000.0), **b}, alias=bucket.CATALOGUE[n][0],
           taxonomy_burns2026=bucket.CATALOGUE[n][2], source_models=bucket.CATALOGUE[n][4],
           validity=None if bucket.CATALOGUE[n][3] is None else {"rank_burns2026": bucket.CATALOGUE[n][3]})
    for n, b in {
        1: {}, 2: {"p1": (0.0, 20.0)}, 3: {"p1": (0.05, 1.0)},
        4: {"p1": (0.0, 1.0), "p2": (0.0, 0.95)}, 5: {"p1": (0.0, 1.0)},
        6: {"p1": (0.0, 1.0), "p2": (0.05, 1.0)}, 7: {}, 10: {"p1": (0.0, 1.0)},
        11: {}, 13: {"p1": (0.0, 1.0), "p2": (0.0, 5.0)},
        19: {"p1": (0.0, 1.0), "p2": (0.01, 1.0)},   # Burns et al. (2026): p1, p2 in [0, 1]
        20: {"p1": (0.0, 20.0), "p2": (0.05, 1.0)},
        21: {"p1": (1.0, 1000.0), "p2": (0.0, 1.0)},
        22: {"p1": (0.0, 500.0), "p2": (1.0, 1000.0)},
        23: {"p1": (0.0, 1.0), "p2": (0.05, 1.0)},
    }.items()
]
METHODS = {m.name: m for m in _}
del _, _C

# The four controls of ET (docs/science.md, "Methods and the four controls"), one letter each:
#   D  direct: the method takes a measurement of the control
#   P  proxy: inferred from something else (extraterrestrial radiation for energy, air temperature for
#      demand, dry air or surface temperature for water supply)
#   V  via the potential ET that is passed in
#   -  absent: the method cannot respond to it
CONTROLS = ("water", "energy", "demand", "transport")
_CODES = {
    "-DDD": "penman pm pm_asce pm_fao56 kimberly_penman thom_oliver penman_open_water fao_24 shuttleworth_wallace",
    "-DD-": "turc morton_crwe",
    "-DP-": "priestley_taylor makkink makkink_knmi jensen_haise abtew turc_wendling",
    "-PP-": "mcguinness_bordne oudin hargreaves thornthwaite blaney_criddle hamon linacre",
    "--D-": "haude haude_daily romanenko mcnaughton_black",
    "--DD": "kuzmin",
    "PDD-": "morton_crae pt_jpl pm_jpl",
    "PDDD": "szilagyi_jozsa szilagyi brutsaert_stricker granger_gray tseb_pt",
    "PDDP": "stic",
    "DDD-": "pt_jpl_sm",
    "DDDD": "tan2023",
    "DVVV": "budyko fu choudhury_yang turc_pike zhang fao56_dual_kc ritchie black boesten_stroosnijder rutter gash "
            + " ".join(n for n, m in METHODS.items() if m.family == "bucket"),
}
_CODE = {name: code for code, names in _CODES.items() for name in names.split()}


def controls(code=False):
    """Which of the four controls of ET each method responds to (drought indices left out).

    Values: "direct", "proxy", "via PET" or "" (absent); ``code=True`` gives the letters D, P, V, -.

    >>> et.registry.controls().query("water == ''")       # methods that cannot see dry soil
    """
    words = {"D": "direct", "P": "proxy", "V": "via PET", "-": ""}
    return pd.DataFrame({n: [c if code else words[c] for c in _CODE[n]] for n, m in METHODS.items()
                         if m.kind != "index"}, index=CONTROLS).T.rename_axis("name")


ALIASES = {m.alias: m.name for m in METHODS.values() if m.alias}


def get(name):
    """Return the :class:`Method` record for ``name``, its alias (e.g. "lascam") or its
    function name (e.g. "compute_scpdsi")."""
    name = ALIASES.get(name, name)
    if name in METHODS:
        return METHODS[name]
    for m in METHODS.values():
        if m.func.__name__ == name:
            return m
    raise KeyError(f"unknown method {name!r}; see et.catalogue()")


def query(needs=None, **filters):
    """Table of methods, filtered by record fields and available drivers.

    ``needs`` is the set of available forcing columns/attrs; a method is
    listed if its required drivers are covered and one driver of each
    alternative group (e.g. rs, rn or n) is present. This is a pre-filter:
    a method may still need e.g. ``lat`` for clear-sky radiation.

    >>> query(kind="PET", family="temperature", needs={"tmean", "lat"})
    """
    ms = [m for m in METHODS.values()
          if all(getattr(m, k) == v for k, v in filters.items())
          and (needs is None or m.runs_with(needs))]
    return pd.DataFrame([dict(
        name=m.name, kind=m.kind, family=m.family, year=m.year,
        alias=m.alias, parents=m.parents, required=m.drivers["required"],
        params=m.defaults, timestep=m.timestep, calibrated=m.calibrated,
        reference=m.reference) for m in ms]).set_index("name") if ms else pd.DataFrame()


def genealogy():
    """Ancestry edges (parent, child) between registered methods."""
    return pd.DataFrame([(p, m.name) for m in METHODS.values() for p in m.parents],
                        columns=["parent", "child"])


# ---------------------------------------------------------------------------
# Navigation: what does each method need, at which time step, what does it return?
# ---------------------------------------------------------------------------

UNITS = {**COLUMNS, **ATTRS,
         "nn": "maximum possible sunshine duration [h]", "rso": "clear-sky solar radiation [MJ m-2 d-1]",
         "tdew": "dew-point temperature [°C]", "py": "percentage of annual daytime hours [-] (Blaney-Criddle)",
         "ep": "potential ET [mm d-1]", "eto": "reference ET [mm d-1]", "aet": "actual ET [mm d-1]",
         "prcp": "precipitation [mm]", "kcb": "basal crop coefficient [-]", "x": "any monthly series, e.g. groundwater level"}
RETURNS = {
    "PET": "Series [mm d-1]",
    "AET": "Series [mm d-1] (full=True: DataFrame of components, where available)",
    "partition": "DataFrame of ET components [mm d-1]",
    "E": "Series, soil evaporation [mm d-1]",
    "Ei": "Series, interception [mm d-1]",
    "index": "Series or DataFrame, dimensionless index",
}


def _describe(m, name):
    return (m.inputs or {}).get(name, UNITS.get(name, ""))


def _unit(name, m=None):
    if m and name in (m.inputs or {}):
        return f"({m.inputs[name]})"                     # method-specific: show in full
    text = UNITS.get(name, "")
    return text[text.find("["):] if "[" in text else ""


def catalogue(kind=None, family=None, timestep=None, needs=None):
    """One row per method: inputs with units, time step, free parameters, output.

    Filters: ``kind`` ("PET", "AET", "partition", "E", "Ei", "index"),
    ``family`` (e.g. "radiation", "thermal"), ``timestep`` (substring, e.g.
    "daily", "monthly", "half-hourly") and ``needs`` (available inputs, as in
    :func:`query`).

    >>> et.catalogue(kind="AET", timestep="half-hourly")
    >>> et.catalogue(needs={"tmean", "rh", "rs", "wind", "elevation", "lat"})
    """
    rows = []
    for m in METHODS.values():
        if (kind and m.kind != kind) or (family and m.family != family) \
                or (timestep and timestep not in m.timestep) or (needs is not None and not m.runs_with(needs)):
            continue
        rows.append(dict(
            name=m.name, kind=m.kind, family=m.family, timestep=m.timestep,
            alias=m.alias,
            inputs=", ".join(f"{d} {_unit(d, m)}".strip() for d in m.drivers["required"]),
            one_of=" | ".join("/".join(g) for g in m.any_of),
            optional=", ".join(m.drivers["optional"]),
            params=", ".join(f"{k}={v}" for k, v in m.defaults.items()),
            returns=RETURNS.get(m.kind, ""), caveat=m.known_bias, reference=", ".join(m.reference)))
    return pd.DataFrame(rows).set_index("name") if rows else pd.DataFrame()


def info(name):
    """Readable sheet of one method: inputs with units, time step, parameters, how to call it."""
    m = get(name)
    doc = " ".join((inspect.getdoc(m.func) or "").split("\n\n")[0].split())
    doc = re.sub(r":cite:[tp]?:`([^`]+)`", r"\1", doc)                      # plain text in the terminal
    lines = [f"{m.name}" + (f" (alias {m.alias})" if m.alias else "") + f"  ({m.kind}, {m.family}, {m.year})", f"  {doc}",
             f"  time step : {m.timestep}", f"  returns   : {RETURNS.get(m.kind, '')}", "  inputs    :"]
    lines += [f"    {d:<14} {_describe(m, d)}" for d in m.drivers["required"]]
    if m.any_of:
        lines.append("  one of each group: " + "; ".join(" / ".join(g) for g in m.any_of))
    if m.drivers["optional"]:
        lines.append("  optional  :")
        lines += [f"    {d:<14} {_describe(m, d)}" for d in m.drivers["optional"]]
    if m.defaults:
        b = m.bounds or {}
        lines.append("  free parameters (fit): " + ", ".join(
            f"{k}={v}" + (f" in {b[k]}" if k in b else "") for k, v in m.defaults.items()))
    if m.name in _CODE:
        c = controls().loc[m.name]
        lines.append("  controls  : " + ", ".join(f"{k} {v or 'absent'}" for k, v in c.items()))
    if m.calibrated:
        lines.append(f"  calibrated for: {m.calibrated}")
    if m.known_bias:
        lines.append(f"  CAVEAT    : {m.known_bias}")
    lines.append(f"  references: {', '.join(m.reference)}")
    est = {"PET": "PET", "AET": "AET"}.get(m.kind)
    lines.append(f"  call      : et.{est}('{m.name}').predict(df)" if est
                 else f"  call      : et.forcing.call({m.func.__module__.replace('etkit', 'et')}.{m.func.__name__}, df)")
    text = "\n".join(lines)
    print(text)
