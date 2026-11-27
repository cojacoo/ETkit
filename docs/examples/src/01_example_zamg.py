# %% [markdown]
# # 01 Your first PET: one station, three method families
#
# **Data:** daily observations at Graz Universität (ZAMG/GeoSphere Austria station 16412), 2000–2021.
#
# **You will learn to**
# - turn raw station data into the input table ETkit expects (names and units),
# - compute potential evapotranspiration (PET) with methods from three families,
# - compare them day by day, cumulatively and as annual totals,
# - explain *why* the methods differ: they use different drivers.
#
# **Method families** (see `et.registry`):
#
# | family | idea | needs |
# |:--|:--|:--|
# | combination | energy balance + aerodynamic term (Penman, FAO-56) | T, humidity, radiation, wind |
# | radiation | evaporation follows available energy (Priestley-Taylor, Makkink) | T, radiation |
# | temperature | temperature as a proxy for energy (Hargreaves, Oudin) | T (+ latitude) |

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices
#
# Change these lines and re-run the notebook ("Run All"). Everything below follows from them.

# %%
METHODS = ["pm_fao56", "priestley_taylor", "makkink", "hargreaves", "oudin"]  # any PET in et.registry.query(kind="PET")
PERIOD = ("2015-01-01", "2020-12-31")   # analysis period (data: 2000-01-01 to 2021-11-11)
LAT_DEG = 47.0778                       # station latitude [°N]
ELEVATION = 367                         # station elevation [m a.s.l.]

# %% [markdown]
# Which PET methods exist, and what do they need? The registry answers that. `required` lists the
# arguments a method cannot do without.

# %%
et.registry.query(kind="PET")[["family", "year", "required", "params"]]

# %% [markdown]
# ## 2 Load the station data
#
# The file has ZAMG column names and units. ETkit uses the **pyet argument names** and SI-like units:
#
# | ZAMG column | meaning | unit in file | ETkit name | ETkit unit | conversion |
# |:--|:--|:--|:--|:--|:--|
# | `t`, `tmax`, `tmin` | air temperature (mean, max, min) | °C | `tmean`, `tmax`, `tmin` | °C | – |
# | `rel` | relative humidity | % | `rh` | % | – |
# | `vv` | wind speed | m s⁻¹ | `wind` | m s⁻¹ at 2 m | used as is (see exercise 3) |
# | `strahl` | global radiation | J cm⁻² d⁻¹ | `rs` | MJ m⁻² d⁻¹ | ÷ 100 |

# %%
raw = pd.read_csv(DATA / "example_1" / "klima_daily.csv", index_col="time", parse_dates=True)
raw.head()

# %%
X = pd.DataFrame({
    "tmean": raw["t"],
    "tmax": raw["tmax"],
    "tmin": raw["tmin"],
    "rh": raw["rel"],
    "wind": raw["vv"],
    "rs": raw["strahl"] / 100,          # J cm-2 d-1  ->  MJ m-2 d-1
}).loc[PERIOD[0]:PERIOD[1]]

# site information travels with the table (ETkit reads it from .attrs)
X.attrs = {"lat": np.deg2rad(LAT_DEG), "elevation": ELEVATION}
X.describe().round(1)

# %% [markdown]
# ## 3 Compute PET
#
# `et.forcing.call(method, X)` passes each column of `X` (and `X.attrs`) to the method argument of
# the same name. The explicit version for FAO-56 would be
# `et.pm_fao56(X.tmean, X.wind, rs=X.rs, rh=X.rh, tmax=X.tmax, tmin=X.tmin, lat=..., elevation=...)`.

# %%
pet = pd.DataFrame({name: et.forcing.call(getattr(et, name), X) for name in METHODS})
pet.describe().round(2)

# %% [markdown]
# ## 4 Look at the results
#
# **Daily values.** Click legend entries to hide or show methods. Drag to zoom, double-click to reset.

# %%
fig = px.line(pet, labels={"value": "PET [mm/d]", "index": "", "variable": "method"},
              title="Daily PET at Graz")
fig.update_traces(line_width=1)
fig.show()

# %% [markdown]
# **Cumulative PET** shows the differences that matter for a water balance: small daily differences
# add up.

# %%
fig = px.line(pet.cumsum(), labels={"value": "cumulative PET [mm]", "index": "", "variable": "method"},
              title="Cumulative PET")
fig.show()

# %% [markdown]
# **Annual totals and the seasonal cycle.**

# %%
annual = pet.resample("YS").sum()
annual.index = annual.index.year
fig = px.bar(annual.melt(ignore_index=False, var_name="method", value_name="PET").reset_index(names="year"),
             x="year", y="PET", color="method", barmode="group",
             labels={"PET": "annual PET [mm/a]"}, title="Annual PET")
fig.show()

seasonal = pet.groupby(pet.index.month).mean()
fig = px.line(seasonal, markers=True, labels={"value": "mean PET [mm/d]", "index": "month", "variable": "method"},
              title="Mean seasonal cycle")
fig.show()
annual.mean().round(0).rename("mean annual PET [mm/a]").to_frame().T

# %% [markdown]
# **What to look for**
# - Which method gives the highest and which the lowest annual total? How large is the spread in %?
# - In which season do the methods differ most? (Radiation methods react to sunny days,
#   temperature methods to warm days, FAO-56 additionally to dry air and wind.)
# - FAO-56 is the international reference for short grass. The others are often used when data
#   are missing; the spread is the price of using fewer drivers.

# %% [markdown]
# ## 5 Why do they differ? Driver sensitivity
#
# The elasticity tells by how many percent mean PET changes if one driver changes by 1 %
# (for temperature: % per K, all temperatures shifted together).

# %%
el = pd.DataFrame({m: et.inspection.elasticity(et.PET(m), X, ["tmean", "rs", "rh", "wind"]) for m in METHODS}).T
fig = px.imshow(el.round(2), text_auto=True, color_continuous_scale="RdBu_r", zmin=-1.2, zmax=1.2,
                labels={"color": "elasticity"}, title="Elasticity of mean PET to each driver (T: per K)")
fig.show()

# %% [markdown]
# A zero means the method does not use that driver at all: Hargreaves and Oudin cannot see
# a sunnier or drier year unless it is also warmer.
#
# ## Try it yourself
# 1. Add `"penman"` and `"turc"` to `METHODS`. Which one is closest to FAO-56?
# 2. Change `PERIOD` to a single dry year (2003, 2018) and to a wet year. Does the ranking change?
# 3. ZAMG measures wind at about 10 m, not 2 m. Convert it with `et.forcing.wind_2m(raw["vv"], 10)`
#    in step 2. Which methods change, and by how much?
