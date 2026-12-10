"""ETkit demo app: reference ET (ET0) and actual ET (ETa) from meteorological data.

Run from the repository root:

    streamlit run app/etkit_app.py

1. Explore: methods and data series against measured ET at five stations (data in the repository).
2. Your data: ET0, ETa and drought indices from any meteorological table (CSV), for download.
3. Find a method: which methods run on the data you have, or which data you need for a result.
4. Half-hourly: two ICOS stations.
"""

import contextlib
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.io as pio
import streamlit as st

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "analysis"))
import etkit as et  # noqa: E402
import explore  # noqa: E402

pio.templates.default = "none"

DATA = REPO / "docs" / "examples" / "data"
st.set_page_config(page_title="ETkit", layout="wide")

# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

DAILY_AGG = {"tmean": "mean", "tmax": "max", "tmin": "min", "rh": "mean", "ea": "mean", "rs": "mean",
             "rn": "mean", "g": "mean", "wind": "mean", "pressure": "mean", "precip": "mean", "n": "sum",
             "fapar": "mean", "swc": "mean", "co2": "mean", "ppfd": "mean", "et_obs": "mean", "et_obs_ebc": "mean"}
SKIP_PET = {"mcnaughton_black", "penman_open_water", "morton_crwe"}   # forest / open water / lake variants


def to_daily(sub, min_steps):
    """Aggregate a sub-daily table (all fluxes as rates in daily units, incl. precip) to days."""
    have = {c: f for c, f in DAILY_AGG.items() if c in sub}
    day = sub[list(have)].resample("D").agg(have)
    if "tmean" in sub and "tmax" not in sub:
        day["tmax"] = sub.tmean.resample("D").max()
        day["tmin"] = sub.tmean.resample("D").min()
    count = sub["tmean"].notna().resample("D").sum()
    return day.where(count >= min_steps)


def scores(sim, obs):
    b = pd.concat([pd.Series(sim, dtype=float), pd.Series(obs, dtype=float)], axis=1).dropna()
    if len(b) < 5:
        return dict(n=len(b), r=np.nan, KGE=np.nan, bias=np.nan)
    return dict(n=len(b), r=b.corr().iloc[0, 1], KGE=et.inspection.kge(b.iloc[:, 0], b.iloc[:, 1]),
                bias=b.iloc[:, 0].mean() / b.iloc[:, 1].mean() - 1)


def series(est, X):
    return pd.Series(np.asarray(est.predict(X), float), index=X.index)


def pet_table(X):
    """All PET methods that run on X, as a DataFrame [mm/d]; failures are listed."""
    names = [m for m in et.catalogue(kind="PET", needs=set(X.columns[X.notna().any()]) | set(X.attrs)).index
             if m not in SKIP_PET]
    out, failed = {}, {}
    for m in names:
        try:
            out[m] = series(et.PET(m), X)
        except Exception as e:  # a method may still lack an input the pre-filter cannot see
            failed[m] = str(e)[:80]
    return pd.DataFrame(out), failed


SHOW = ["pm_fao56", "priestley_taylor", "makkink", "turc", "hargreaves", "haude"]


def bucket_choice(key):
    names = list(et.catalogue(family="bucket").alias)
    return st.multiselect("Bucket models", names, default=["lascam"], key=f"buckets_{key}",
                          help="Uncalibrated, with the default parameters of MARRMoT (lascam: p2 = 0.6).")


def aet_table(X, pet_name, smax, buckets=("lascam",)):
    """Actual ET with the families that run on station data [mm/d]."""
    out = {}
    if "precip" in X and X.precip.notna().any():
        for m in buckets:
            extra = dict(p1=1.0, p2=0.6) if m == "lascam" else {}
            out[f"bucket {m} (PET = {pet_name}, Smax = {smax} mm)"] = series(
                et.Pipeline(et.PET(pet_name), et.AET(m, smax=float(smax), **extra)), X)
    Xm = X.resample("MS").mean()
    Xm.attrs = X.attrs
    for m in ("szilagyi", "szilagyi_jozsa", "brutsaert_stricker", "granger_gray"):
        try:
            monthly = series(et.AET(m), Xm)
            out[f"{m} (CR, monthly mean)"] = monthly.reindex(X.index, method="ffill")
        except Exception:
            pass
    return pd.DataFrame(out)


def line(df, title, ylab="mm/d"):
    fig = px.line(df, labels={"value": ylab, "index": "", "variable": ""}, title=title)
    fig.update_layout(legend=dict(orientation="h", y=-0.2))
    return fig


# ---------------------------------------------------------------------------
# Tab 1: explore
# ---------------------------------------------------------------------------

prepare = st.cache_data(explore.prepare, show_spinner="Running the methods …")


def explore_tab():
    st.markdown("The stations are examples. Look first for what stays the same when you change the station, then for what does not.")
    c1, c2 = st.columns(2)
    station = c1.selectbox("Station", list(explore.STATIONS), index=1, format_func=explore.STATIONS.get)
    state = c2.radio("Soil", explore.STATES, horizontal=True,
                     help="Dry: soil water below the threshold at which ET starts to fall, estimated from the other years.")
    methods = st.multiselect(f"Methods ({len(explore.METHODS)} run on these data; type to search)", explore.METHODS,
                             default=["pm_fao56", "priestley_taylor", "lascam"], format_func=explore.label)
    st.caption("Not here: methods that need leaf area, fAPAR, surface temperature or lake data. See *Find a method*, and "
               "*Half-hourly* for some of them.")
    if not methods:
        st.info("Choose at least one method.")
        return
    p = prepare(station)
    st.plotly_chart(explore.course(p, methods), use_container_width=True)
    st.subheader("What do methods and data know about measured ET?")
    st.markdown("Season taken out: this is about the differences from day to day. 100 % would determine measured ET; below the "
                "dotted line a bar means nothing.")
    try:
        st.plotly_chart(explore.information(p, methods, state), use_container_width=True)
    except ValueError as reason:
        st.info(str(reason))
    st.subheader("Does a method respond like real ET?")
    st.markdown("A method can have the right mean and still respond to the wrong thing. Compare dry and wet soil.")
    st.plotly_chart(explore.response(p, methods, state), use_container_width=True)
    st.caption("Rain-free days of the growing season. The buckets are calibrated on the odd years, the "
               "information is calculated on the even years. Details: notebook 14. **Data:** " + str(p["citation"]))


# ---------------------------------------------------------------------------
# Tab 4: half-hourly ICOS data
# ---------------------------------------------------------------------------

SITES = {"DE-Tha Tharandt (spruce forest)": ("DE-Tha", "ENF"), "DE-RuS Selhausen (crop)": ("DE-RuS", "CRO")}


@st.cache_data
def load_site(site):
    hh, day = (pd.read_parquet(DATA / "halfhourly" / f"{site}_{kind}.parquet").astype("float64") for kind in ("hh", "day"))
    return hh, day.rename(columns={"et_obs_ebc": "et_ref"})


def icos_tab():
    st.markdown("Measured eddy-covariance ET at two ICOS stations against ET0 methods and ETa models of ETkit. "
                "ET0 is the demand of a reference grass; the towers measure what a forest and a crop actually evaporate.")
    name = st.selectbox("Station", list(SITES))
    site, biome = SITES[name]
    hh, day = load_site(site)
    st.caption("**Data citation (required):** " + day.attrs["citation"])
    c1, c2, c3 = st.columns(3)
    start, end = c1.date_input("Period", (day.index[0].date(), day.index[-1].date()),
                               min_value=day.index[0].date(), max_value=day.index[-1].date())
    scale = c2.radio("Time scale", ["daily", "weekly", "monthly"], horizontal=True)
    pet_name = c3.selectbox("ET0 method for the bucket", ["pm_fao56", "priestley_taylor", "makkink", "hargreaves"])
    X = day.loc[str(start):str(end)].copy()
    X.attrs = day.attrs

    pet, _ = pet_table(X)
    aet = aet_table(X, pet_name, st.slider("Bucket capacity Smax [mm]", 50, 400, 150, 10), bucket_choice("icos"))
    if "fapar" in X and X.fapar.notna().sum() > 30:          # vegetation models need fAPAR (DE-Tha)
        aet["PT-JPL"] = et.aet.pt_jpl(X.tmean, X.rh, X.rn, X.fapar, g=X.g, tmax=X.tmax, pressure=X.pressure)
        aet["PM-JPL (MOD16)"] = et.aet.pm_jpl(X.tmean, X.tmin, X.rh, X.rn, X.fapar, g=X.g, biome=biome,
                                              pressure=X.pressure)
    sub = hh.loc[str(start):str(end)]
    stic = et.aet.stic(sub.tsurf, sub.tmean, sub.rh, sub.rn, g=sub.g, pressure=sub.pressure)
    aet["STIC (half-hourly → daily)"] = stic.resample("D").mean().where(stic.notna().resample("D").sum() >= 44)

    shown = st.multiselect("ET0 methods shown", list(pet.columns), default=[m for m in SHOW if m in pet], key="shown_icos")
    rule = {"daily": None, "weekly": "W", "monthly": "MS"}[scale]
    agg = (lambda d: d) if rule is None else (lambda d: d.resample(rule).mean())
    obs = agg(X.et_ref).rename("tower ET (measured, energy balance closed)")
    st.plotly_chart(line(pd.concat([agg(pet)[shown], obs], axis=1), f"ET0 methods vs measured ET ({scale})"),
                    use_container_width=True)
    st.plotly_chart(line(pd.concat([agg(aet), obs], axis=1), f"ETa models vs measured ET ({scale})"),
                    use_container_width=True)
    table = pd.DataFrame({k: scores(agg(v), obs) for k, v in {**aet, **{f"ET0: {m}": pet[m] for m in pet}}.items()}).T
    st.dataframe(table.style.format({"r": "{:.2f}", "KGE": "{:.2f}", "bias": "{:+.0%}", "n": "{:.0f}"}),
                 use_container_width=True)
    st.caption("KGE: Kling-Gupta efficiency (1 = perfect). ET0 is a grass reference, so a bias against forest "
               "or crop ET is expected; it is not a model error. CR methods run on monthly means.")

    st.subheader("From days to half-hours: the downscaler")
    st.markdown("`et.downscale.to_subdaily` spreads a daily value over the day with the sun's course "
                "(cos zenith or sine) and keeps the daily mean. How close is that to the measured diurnal course?")
    c1, c2 = st.columns(2)
    shape = c1.radio("Shape", ["cosz", "sine"], horizontal=True)
    night = c2.slider("Night-time share of daily ET", 0.0, 0.15, 0.05, 0.01)
    days = sub.et_obs.groupby(sub.index.normalize()).count()
    days = days[days >= 44].index
    if len(days):
        pick = st.select_slider("Day", options=[d.date() for d in days], value=days[len(days) // 2].date())
        d = pd.Timestamp(pick)
        daily = sub.et_obs.loc[str(pick)].mean()
        down = et.downscale.to_subdaily(pd.Series([daily], index=[d]), day.attrs["lat_deg"], day.attrs["lon"], "30min", shape,
                                        utc_offset=1, night_fraction=night)
        st.plotly_chart(line(pd.DataFrame({"measured (tower LE)": sub.et_obs.loc[str(pick)], "downscaled daily mean": down}),
                             f"Diurnal course on {pick} (rate in mm/d)"), use_container_width=True)


# ---------------------------------------------------------------------------
# Tab 2: your data
# ---------------------------------------------------------------------------

UNITS = {
    "tmean": {"°C": 1.0, "K": "K"}, "tmax": {"°C": 1.0, "K": "K"}, "tmin": {"°C": 1.0, "K": "K"},
    "rh": {"%": 1.0, "fraction 0–1": 100.0},
    "ea": {"kPa": 1.0, "hPa": 0.1},
    "rs": {"W m-2 (mean)": 0.0864, "MJ m-2 d-1": 1.0, "J cm-2 d-1": 0.01},
    "rn": {"W m-2 (mean)": 0.0864, "MJ m-2 d-1": 1.0},
    "wind": {"m s-1": 1.0, "km h-1": 1 / 3.6},
    "pressure": {"kPa": 1.0, "hPa": 0.1},
    "precip": {"mm per time step": 1.0},
    "n": {"hours": 1.0},
    "et_obs": {"mm d-1": 1.0, "W m-2 (latent heat)": 0.0864 / 2.45},
    "swc": {"vol-%": 1.0, "fraction 0–1": 100.0},
}
LABELS = {"et_obs": "measured ET, if any", "swc": "soil water, if any"}
TEMPLATE = pd.DataFrame({"date": pd.date_range("2024-06-01", periods=3).strftime("%Y-%m-%d"),
                         "T_mean_C": [17.2, 19.0, 15.1], "T_max_C": [23.0, 25.4, 19.8], "T_min_C": [11.0, 12.6, 10.3],
                         "RH_pct": [68, 61, 80], "SW_in_Wm2": [230, 265, 120], "wind_ms": [2.1, 3.0, 1.5],
                         "precip_mm": [0.0, 0.0, 6.2]})


def own_tab():
    st.markdown("Upload a table of meteorological data (CSV, one row per time step: daily, hourly or half-hourly). "
                "Map the columns, state units and site, and ETkit returns ET0 with every method your data allow, "
                "plus actual ET from soil-water buckets and complementary-relationship models.")
    st.download_button("Example CSV", TEMPLATE.to_csv(index=False), "etkit_example.csv")
    up = st.file_uploader("CSV file", type=["csv", "txt"])
    if up is None:
        return
    sep = st.radio("Separator", [",", ";", "tab"], horizontal=True)
    raw = pd.read_csv(up, sep="\t" if sep == "tab" else sep)
    st.dataframe(raw.head(), use_container_width=True)
    cols = ["—"] + list(raw.columns)
    tcol = st.selectbox("Date/time column", list(raw.columns))

    st.markdown("**Columns and units** (leave unused variables at —)")
    mapping, factors = {}, {}
    grid = st.columns(3)
    for i, (var, units) in enumerate(UNITS.items()):
        with grid[i % 3]:
            mapping[var] = st.selectbox(LABELS.get(var) or et.registry.UNITS.get(var, var), cols, key=f"c_{var}")
            factors[var] = units[st.selectbox("unit", list(units), key=f"u_{var}", label_visibility="collapsed")]
    st.markdown("**Site**")
    c = st.columns(5)
    lat = c[0].number_input("Latitude [°]", -90.0, 90.0, 51.0)
    lon = c[1].number_input("Longitude [°E]", -180.0, 180.0, 13.0)
    elev = c[2].number_input("Elevation [m]", -400.0, 6000.0, 200.0)
    zw = c[3].number_input("Wind height [m]", 0.5, 100.0, 2.0)
    utc = c[4].number_input("Time zone of the data [h from UTC]", -12, 14, 1)

    t = pd.to_datetime(raw[tcol])
    X = pd.DataFrame(index=pd.DatetimeIndex(t, name="time"))
    for var, col in mapping.items():
        if col != "—":
            v = pd.to_numeric(raw[col], errors="coerce").to_numpy()
            X[var] = v - 273.15 if factors[var] == "K" else v * factors[var]
    if "tmean" not in X and {"tmax", "tmin"} <= set(X):
        X["tmean"] = (X.tmax + X.tmin) / 2
    if "tmean" not in X:
        st.error("At least mean temperature (or tmax and tmin) is needed.")
        return
    if "wind" in X and zw != 2.0:
        X["wind"] = et.forcing.wind_2m(X.wind, zw)
    step = pd.Series(X.index).diff().median()
    if "precip" in X:
        X["precip"] = X.precip / (step / pd.Timedelta("1D"))       # amount per step -> rate [mm d-1]
    if step < pd.Timedelta("1D"):
        st.info(f"Time step {step}: aggregated to days (rates averaged, precipitation summed) for the daily methods.")
        X = to_daily(X, int(0.9 * pd.Timedelta("1D") / step))
    X = X.dropna(how="all")
    X.attrs = et.forcing.standard.site_attrs(lat, lon, elev)

    pet, failed = pet_table(X)
    if pet.empty:
        st.error("No ET0 method runs on these columns. `et.catalogue()` lists what each method needs.")
        return
    st.subheader(f"ET0: {pet.shape[1]} methods")
    shown = st.multiselect("Methods shown", list(pet.columns), default=list(pet.columns), key="shown_own")
    st.plotly_chart(line((pet.resample("MS").mean() if len(pet) > 400 else pet)[shown], "ET0 by method"),
                    use_container_width=True)
    st.dataframe(pd.DataFrame({"mean [mm/d]": pet.mean(), "sum [mm]": pet.sum(min_count=1),
                               "family": et.catalogue().family.reindex(pet.columns)}).round(2),
                 use_container_width=True)
    if failed:
        with st.expander("Methods that could not run"):
            st.write(failed)

    st.subheader("ETa")
    c1, c2 = st.columns(2)
    pet_name = c1.selectbox("ET0 driving the bucket", list(pet.columns),
                            index=list(pet.columns).index("pm_fao56") if "pm_fao56" in pet else 0)
    smax = c2.slider("Bucket capacity Smax [mm] (plant-available water of the root zone)", 25, 400, 150, 5)
    aet = aet_table(X, pet_name, smax, bucket_choice("own"))
    if aet.empty:
        st.warning("ETa needs precipitation (bucket) or radiation and humidity (CR methods).")
    else:
        st.plotly_chart(line(pd.concat([aet, pet[pet_name].rename(f"ET0 {pet_name}")], axis=1), "ETa and ET0"),
                        use_container_width=True)
        st.caption("Buckets: MARRMoT, uncalibrated. CR: monthly means, "
                   "valid for areas, not for single fields. Choose and calibrate in Python (`et.AET(...).fit`).")
    if "et_obs" in X and X.et_obs.notna().sum() >= 100:
        st.subheader("Against your measured ET")
        sims = {**{f"ET0: {m}": pet[m] for m in pet}, **aet}
        table = pd.DataFrame({k: scores(v, X.et_obs) for k, v in sims.items()}).T
        mi = et.inspection.mutual_information
        no_season = lambda s: s - s.groupby(s.index.month).transform("mean")
        info = {k: mi(no_season(v), no_season(X.et_obs)) for k, v in sims.items() if v.notna().sum() > 100}
        table["information [%]"] = pd.Series(info)
        st.dataframe(table.style.format({"r": "{:.2f}", "KGE": "{:.2f}", "bias": "{:+.0%}", "n": "{:.0f}", "information [%]": "{:.0f}"}),
                     use_container_width=True)
        st.caption("Information: what the method tells about measured ET from day to day, the season taken out (notebook 14). "
                   "Nothing is calibrated. The complementary (CR) methods are monthly values and have little to say here.")
        if "swc" in X and X.swc.notna().sum() >= 100:
            ref = pet[pet_name]
            added = mi(no_season(X.swc), no_season(X.et_obs), given=no_season(ref))
            st.markdown(f"Your soil water adds **{added:.0f} %** to what {pet_name} tells about measured ET.")

    if "precip" in X and X.index.year.nunique() >= 10:
        st.subheader("Drought indices")
        try:
            e0 = pet[pet_name]
            drought = pd.DataFrame({"SPI-3": et.indices.compute_spi(X.precip), "SPEI-3": et.indices.compute_spei(X.precip, e0),
                                    "scPDSI": et.indices.compute_scpdsi(X.precip, e0, awc_mm=smax).scpdsi})
            st.plotly_chart(line(drought, f"Drought indices (PET = {pet_name}; below 0 = dry)", "index"), use_container_width=True)
            st.caption("From 10 years on, better 30. Each index is relative to your own record.")
        except ValueError as reason:
            st.info(str(reason))

    result = pd.concat([X, pet.add_prefix("ET0_"), aet.add_prefix("ETa_")], axis=1)

    st.subheader("Hourly ET0 (optional)")
    if st.checkbox("Downscale daily ET0 to hours"):
        hourly = et.downscale.to_subdaily(pet[pet_name].dropna(), lat, lon, "1h", utc_offset=utc, night_fraction=0.02)
        st.plotly_chart(line(hourly.iloc[: 24 * 10].to_frame(f"{pet_name} hourly rate"), "First ten days, hourly rate [mm/d]"),
                        use_container_width=True)
        st.download_button("Hourly ET0 (CSV, mm per hour)", (hourly / 24).rename("ET0_mm_per_h").to_csv(), "et0_hourly.csv")
    st.download_button("Daily results (CSV)", result.to_csv(), "etkit_results.csv")
    st.caption("Methods and references: `et.catalogue()` and `et.info(name)` in Python; docs/etkit_references.bib.")


# ---------------------------------------------------------------------------

NEED = {   # what you need: (kinds of method, families; none = all)
    "Reference ET (demand of the atmosphere)": ({"PET"}, None),
    "Actual ET": ({"AET", "partition"}, None),
    "Soil evaporation and transpiration": ({"partition", "E"}, {"crop coefficient", "combination", "soil evaporation"}),
    "Interception": ({"Ei"}, None),
    "Snow sublimation": ({"E"}, {"snow sublimation"}),
    "A drought or aridity index": ({"index"}, None),
}
STEP = {"any": "", "half-hourly or hourly": "hour", "daily": "dai", "monthly": "month", "long-term mean": "long-term"}
CONTROL = {"soil water": "water", "radiation": "energy", "dry air": "demand", "wind": "transport"}


def label(d):
    return f"{d}: {et.registry.UNITS[d]}" if d in et.registry.UNITS else d


def extend(have):
    """Add what follows from the data: precipitation by its other name, reference ET if a method can run."""
    have = set(have) | ({"prcp"} if "precip" in have else set())
    return have | {"pet", "ep", "eto"} if len(et.registry.query(kind="PET", needs=have)) else have


def needed(kinds, families, step, controls, have):
    """Methods that deliver what is needed, with the simplest set of inputs and what of it is still missing."""
    answer = et.registry.controls()
    rows = {}
    for name, m in et.registry.METHODS.items():
        if m.kind not in kinds or (families and m.family not in families) or STEP[step] not in m.timestep:
            continue
        if any(not answer.at[name, CONTROL[c]] for c in controls):
            continue
        use = m.simplest(have)
        missing = use - have
        rows[m.alias or name] = {"still missing": ", ".join(sorted(missing)).replace("prcp", "precip") or "nothing", "data needed": ", ".join(sorted(use)).replace("prcp", "precip"),
                                 **{f"sees {c}": answer.at[name, CONTROL[c]] for c in controls},
                                 "family": m.family, "time step": m.timestep, "caveat": m.known_bias or "", "n": len(missing)}
    return pd.DataFrame(rows).T.sort_values("n", kind="stable").drop(columns="n") if rows else pd.DataFrame()


def find_tab():
    need = st.radio("Start from", ["what I have", "what I need"], horizontal=True) == "what I need"
    inputs = {d for m in et.registry.METHODS.values() for g in (m.drivers["required"], *m.any_of) for d in g} - {"prcp", "ep", "eto"}
    if need:
        left, right = st.columns(2)
        what = left.selectbox("What do you need?", list(NEED))
        step = right.selectbox("Time step", list(STEP))
        controls = [] if "index" in NEED[what][0] else st.multiselect("It must respond to", list(CONTROL))
    have = st.multiselect("What data do you already have? (may stay empty)" if need else "What data do you have?", sorted(inputs),
                          default=[] if need else ["tmean", "tmax", "tmin", "rh", "lat"], format_func=label, key=f"have_{need}")
    have = extend(have)
    if need:
        found = needed(*NEED[what], step, controls, have)
        st.caption("Simplest first. `pet`, `ep`, `eto` are reference ET: any method for it will do, from `tmean` and `lat` upwards. "
                   "Daily ET can be summed to months, or spread over the day with `et.downscale`.")
    else:
        found = et.catalogue(needs=have)
    if not len(found):
        st.info("No method fits. Try another time step or fewer conditions.")
        return
    st.dataframe(found, use_container_width=True)
    if need:
        todo = sorted({d for cell in found["data needed"] for d in cell.split(", ")})
        with st.expander("What do the abbreviations mean?"):
            st.markdown("\n".join(f"- `{d}`: {et.registry.UNITS.get(d, '')}" for d in todo))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        et.info(st.selectbox("Explain", list(found.index), key=f"explain_{need}"))
    st.code(out.getvalue(), language=None)


st.title("ETkit: evapotranspiration toolkit")
for tab, content in zip(st.tabs(["Explore stations", "Your data", "Find a method", "Half-hourly (ICOS)"]),
                        [explore_tab, own_tab, find_tab, icos_tab]):
    with tab:
        content()
