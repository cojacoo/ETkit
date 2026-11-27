# %% [markdown]
# # 04 FAO-56 against an operational network: CoAgMET Holyoke (Colorado)
#
# **Data:** daily observations of the Colorado Agricultural Meteorological Network (CoAgMET) at
# Holyoke, 2020, with the network's ASCE reference ET for short grass (`et_asce0`).
# Source: https://coagmet.colostate.edu
#
# **You will learn to**
# - convert typical agro-meteorological units (wind run, kW m⁻², RH fractions),
# - use **max/min humidity** instead of mean humidity in FAO-56,
# - judge an agreement with metrics and with the residual over the year.
#
# The ASCE short-grass reference (ASCE-EWRI 2005) and FAO-56 are the same equation for daily
# steps, so they should agree closely.

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices

# %%
LAT_DEG = 40.49               # Holyoke [°N]
ELEVATION = 1138              # [m]
HUMIDITY = "minmax"           # "minmax" (rhmax + rhmin, FAO-56 eq. 17) or "mean" (eq. 19)

# %% [markdown]
# ## 2 Read and convert
#
# | CoAgMET | meaning | unit in file | ETkit | conversion |
# |:--|:--|:--|:--|:--|
# | `tavg`, `tmax`, `tmin` | temperature | °C | `tmean`, `tmax`, `tmin` | – |
# | `rhmax`, `rhmin` | daily max/min relative humidity | fraction (0–1) | `rhmax`, `rhmin` | × 100 |
# | `windrun` | daily wind run at 2 m | km d⁻¹ | `wind` | × 1000 / 86400 |
# | `solar` | global radiation | W m⁻² (daily mean) | `rs` | × 0.0864 |
# | `et_asce0` | ASCE short-grass reference ET | mm d⁻¹ | – | – |

# %%
raw = pd.read_csv(DATA / "example_4" / "et_coagmet.txt", index_col="date", parse_dates=True)

X = pd.DataFrame({
    "tmean": raw["tavg"],
    "tmax": raw["tmax"],
    "tmin": raw["tmin"],
    "rhmax": raw["rhmax"] * 100,
    "rhmin": raw["rhmin"] * 100,
    "wind": raw["windrun"] * 1000 / 86400,
    "rs": raw["solar"] * 0.0864,
})
if HUMIDITY == "mean":
    X["rh"] = (X.rhmax + X.rhmin) / 2
    X = X.drop(columns=["rhmax", "rhmin"])
X.attrs = {"lat": np.deg2rad(LAT_DEG), "elevation": ELEVATION}
reference = raw["et_asce0"]
X.describe().round(1)

# %% [markdown]
# ## 3 FAO-56 with ETkit

# %%
fao = et.forcing.call(et.pm_fao56, X)
both = pd.DataFrame({"CoAgMET ASCE": reference, "ETkit FAO-56": fao})
fig = px.line(both, labels={"value": "ET0 [mm/d]", "index": "", "variable": ""}, title="Reference ET at Holyoke, 2020")
fig.show()

# %% [markdown]
# ## 4 Agreement

# %%
fig = px.scatter(both, x="CoAgMET ASCE", y="ETkit FAO-56", opacity=0.6, title="1:1 comparison",
                 labels={"CoAgMET ASCE": "CoAgMET ASCE [mm/d]", "ETkit FAO-56": "ETkit FAO-56 [mm/d]"})
fig.add_shape(type="line", x0=0, y0=0, x1=12, y1=12, line=dict(color="grey", dash="dash"))
fig.show()
et.inspection.metrics(fao, reference).round(3).to_frame("ETkit vs CoAgMET").T

# %% [markdown]
# The residual over the year shows *when* they differ: a seasonal pattern points to radiation or
# humidity terms, single spikes to data problems on that day.

# %%
residual = (fao - reference).rename("ETkit − CoAgMET")
fig = px.bar(residual, labels={"value": "difference [mm/d]", "index": ""}, title="Daily difference")
fig.update_layout(showlegend=False)
fig.show()

# %% [markdown]
# ## Try it yourself
# 1. Set `HUMIDITY = "mean"`. Does the agreement get better or worse? FAO-56 recommends
#    max/min humidity when available. Why? (Hint: e° is non-linear in T.)
# 2. CoAgMET also provides `et_asce` (tall reference, alfalfa). Compute
#    `et.pm_asce(..., etype="rs")` and compare.
# 3. Find the five days with the largest difference. What was special about the weather on those days?
