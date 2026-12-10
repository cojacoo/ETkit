"""Figures behind the demo app and notebook 00: methods and data series against measured ET at the example stations.

    p = prepare("DE-Tha"); information(p, ["pm_fao56", "lascam"], "dry soil").show()
"""
from functools import lru_cache

import numpy as np
import pandas as pd
import plotly.express as px

import et_controls as E

et = E.et
STATIONS = {"SN-Dhr": "SN-Dhr Dahra (savanna)", "FR-FBn": "FR-FBn Font-Blanche (Mediterranean forest)",
            "DE-Tha": "DE-Tha Tharandt (spruce forest)", "IT-Tor": "IT-Tor Torgnon (alpine meadow)",
            "DE-RuS": "DE-RuS Selhausen (crops)"}
_ALL = et.registry.METHODS.items()
_TAKEN = {et.registry.get(m).name for m in E.BUCKETS}
METHODS = ([n for n, m in _ALL if m.kind == "PET" and "daily" in m.timestep]       # all that run on the daily station data
           + [n for n, m in _ALL if m.family == "complementary" and not n.startswith("morton")]
           + E.BUCKETS + [n for n, m in _ALL if m.family == "bucket" and n not in _TAKEN])


def label(method):
    """Readable name: family and, for buckets, the model they come from."""
    m = et.registry.get(method)
    return f"{m.family}: {m.alias or m.name}"


DATA_SERIES = {"soil water": None, "net radiation": "rn", "temperature": "tmean", "dry air (VPD)": "vpd", "wind": "wind"}
STATES = ["all days", "dry soil", "wet soil"]
MEASURED = "measured ET"


def prepare(station):
    """Measured and computed ET: whole record (``full``), and the rain-free days of the season with their data (``table``)."""
    observed, water, months, years = E.SITES[station]
    X = E.load(station)
    days = E.select(X, observed, water, months, years)
    full = E.simulate(X, observed, days)
    full.insert(0, MEASURED, X[observed])
    table = full.assign(**{k: X[c or water] for k, c in DATA_SERIES.items()})[days].dropna()
    dry = table["soil water"] < E.thresholds(X, observed, water, days).reindex(table.index)
    return dict(station=station, full=full, table=table, dry=dry, citation=X.attrs.get("citation", ""))


@lru_cache(maxsize=100)
def run(station, method):
    """One more method at a station, on all days."""
    observed, water, months, years = E.SITES[station]
    X = E.load(station)
    bucket = et.registry.get(method).family == "bucket"
    days = E.select(X, observed, water, months, years)
    return E.simulate(X, observed, days, [] if bucket else [method], [method] if bucket else [])[method]


def extend(p, methods):
    """``p`` with the methods that ``prepare`` has not calculated yet."""
    new = pd.DataFrame({m: run(p["station"], m) for m in methods if m not in p["full"]})
    if new.empty:
        return p
    table = p["table"].join(new).dropna()
    return {**p, "full": p["full"].join(new), "table": table, "dry": p["dry"].reindex(table.index)}


def choose(p, state):
    t = p["table"]
    return {"all days": t, "dry soil": t[p["dry"]], "wet soil": t[~p["dry"]]}[state]


def course(p, methods):
    """Monthly means of measured and computed ET, months with at least 20 measured days."""
    full = extend(p, methods)["full"][[MEASURED, *methods]]
    full = full[full[MEASURED].notna()]
    monthly = full.resample("MS").mean()[full[MEASURED].resample("MS").count() >= 20]
    fig = px.line(monthly.resample("MS").mean(), title="Monthly mean ET", labels={"value": "mm/d", "index": "", "variable": ""})
    return fig.update_traces(selector=dict(name=MEASURED), line=dict(color="black", width=3))


def information(p, methods, state="all days"):
    """What each method and each data series tells about measured ET, the season taken out [%]."""
    t = choose(extend(p, methods), state)
    t = t - t.groupby(t.index.month).transform("mean")
    test = t[t.index.year % 2 == 0]                                # the buckets are calibrated on the odd years
    if len(test) < 60:
        raise ValueError(f"only {len(test)} days with {state} at {p['station']}")
    mi = et.inspection.mutual_information
    d = pd.DataFrame([dict(name=n, kind="data series" if n in DATA_SERIES else "method", value=mi(test[n], test[MEASURED]))
                      for n in [*methods, *DATA_SERIES]]).sort_values("value")
    chance = np.quantile([mi(test["wind"].sample(frac=1, random_state=i).set_axis(test.index), test[MEASURED])
                          for i in range(20)], 0.95)
    fig = px.bar(d, x="value", y="name", color="kind", orientation="h", labels={"value": "%", "name": "", "kind": ""},
                 title=f"Information about measured ET, {state} ({len(test)} days; dotted: chance)",
                 color_discrete_map={"method": "#257de0", "data series": "#f2a600"}, category_orders={"name": list(d.name[::-1])})
    return fig.add_vline(x=chance, line_dash="dot")


def response(p, methods, state="all days"):
    """How ET responds to soil water, energy, dry air and wind: measured (with 5-95 % range) and by each method."""
    t = choose(extend(p, methods), state)
    controls = t[["soil water", "net radiation", "dry air (VPD)", "wind"]]
    rows = []
    for m in [MEASURED, *methods]:
        r = et.inspection.control_response(t[m], controls, n_boot=100 if m == MEASURED else 2)
        for name, v in r.iterrows():
            rows.append(dict(control=name, ET=m, response=v.response, up=v.hi - v.response if m == MEASURED else 0,
                             down=v.response - v.lo if m == MEASURED else 0))
    return px.bar(pd.DataFrame(rows), x="control", y="response", color="ET", barmode="group", error_y="up", error_y_minus="down",
                  color_discrete_map={MEASURED: "black"}, labels={"response": "% of mean ET per standard deviation", "control": ""},
                  title=f"Response of ET, {state} ({len(t)} days)")


if __name__ == "__main__":
    p = prepare("IT-Tor")
    for f in (course(p, ["pm_fao56"]), information(p, ["pm_fao56", "lascam"]), response(p, ["pm_fao56", "thornthwaite", "evap_1"], "dry soil")):
        assert f.data
    print("ok")
