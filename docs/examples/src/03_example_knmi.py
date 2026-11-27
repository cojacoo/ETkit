# %% [markdown]
# # 03 Reproducing a weather service: Makkink at De Bilt (KNMI)
#
# **Data:** daily observations of the Royal Netherlands Meteorological Institute (KNMI) at De Bilt,
# 1980–2019, including KNMI's own reference evaporation `EV24` (Makkink).
#
# **You will learn to**
# - read a weather-service file with coded units (0.1 °C, J cm⁻², …),
# - reproduce an official PET product and quantify the agreement,
# - understand why two "Makkink" implementations differ (constants matter).

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices

# %%
YEARS = ("2018", "2018")      # first and last year to analyse (data: 1980-2019)
LAT_DEG = 52.10               # De Bilt [°N]
ELEVATION = 2                 # [m]
EXTRA_METHODS = ["pm_fao56", "priestley_taylor", "penman"]   # for the comparison in step 5

# %% [markdown]
# ## 2 Read the KNMI file
#
# KNMI stores most values as integers in tenths:
#
# | KNMI | meaning | unit in file | ETkit | conversion |
# |:--|:--|:--|:--|:--|
# | `TG`, `TX`, `TN` | mean, max, min temperature | 0.1 °C | `tmean`, `tmax`, `tmin` | ÷ 10 |
# | `UG` | mean relative humidity | % | `rh` | – |
# | `FG` | mean wind speed (10 m) | 0.1 m s⁻¹ | `wind` | ÷ 10, then to 2 m |
# | `Q` | global radiation | J cm⁻² d⁻¹ | `rs` | ÷ 100 |
# | `PG` | mean sea-level pressure | 0.1 hPa | – | not used (station is at sea level anyway) |
# | `EV24` | reference evaporation (Makkink) | 0.1 mm | – | ÷ 10 |

# %%
raw = pd.read_csv(DATA / "example_3" / "etmgeg_260.txt", skiprows=46, skipinitialspace=True,
                  index_col="YYYYMMDD", parse_dates=True).loc[YEARS[0]:YEARS[1]]

X = pd.DataFrame({
    "tmean": raw["TG"] / 10,
    "tmax": raw["TX"] / 10,
    "tmin": raw["TN"] / 10,
    "rh": raw["UG"],
    "wind": et.forcing.wind_2m(raw["FG"] / 10, 10),
    "rs": raw["Q"] / 100,
})
X.attrs = {"lat": np.deg2rad(LAT_DEG), "elevation": ELEVATION}
knmi = raw["EV24"] / 10          # KNMI Makkink [mm/d]
X.describe().round(1)

# %% [markdown]
# ## 3 Two ways to compute Makkink
#
# Makkink (1957): ET = C · Δ/(Δ+γ) · Rs/λ − offset.
# - `et.makkink` follows the general formulation with C = 0.65 and computes γ from the elevation.
# - `et.makkink_knmi` uses KNMI's operational constants (C = 0.65, fixed γ, λ and Δ formula).

# %%
makkink = et.forcing.call(et.makkink, X)
makkink_knmi = et.makkink_knmi(X.tmean, X.rs)

compare = pd.DataFrame({"KNMI EV24": knmi, "et.makkink": makkink, "et.makkink_knmi": makkink_knmi})
fig = px.line(compare, labels={"value": "PET [mm/d]", "index": "", "variable": ""},
              title="Makkink at De Bilt: KNMI vs ETkit")
fig.show()

# %% [markdown]
# ## 4 How close is close? Scatter and metrics
#
# KNMI rounds EV24 to 0.1 mm, so differences below 0.05 mm/d are rounding.

# %%
long = compare.melt(id_vars="KNMI EV24", var_name="ETkit", value_name="ETkit PET")
fig = px.scatter(long, x="KNMI EV24", y="ETkit PET", color="ETkit", opacity=0.6,
                 labels={"KNMI EV24": "KNMI EV24 [mm/d]", "ETkit PET": "ETkit [mm/d]"},
                 title="1:1 comparison")
fig.add_shape(type="line", x0=0, y0=0, x1=6, y1=6, line=dict(color="grey", dash="dash"))
fig.show()

pd.DataFrame({c: et.inspection.metrics(compare[c], knmi) for c in ["et.makkink", "et.makkink_knmi"]}).T.round(3)

# %% [markdown]
# **What to look for:** `makkink_knmi` should match EV24 up to rounding. The general `makkink`
# differs slightly and systematically: a different γ and λ, not a different method. Always check
# *which* constants a reference product uses before you call your own result "wrong".
#
# ## 5 Makkink in the family of methods
#
# How does the KNMI reference compare with other methods over the selected years?

# %%
others = pd.DataFrame({m: et.forcing.call(getattr(et, m), X) for m in EXTRA_METHODS})
others["KNMI EV24"] = knmi
totals = others.resample("YS").sum().mean().sort_values()
fig = px.bar(totals, orientation="h", labels={"value": "mean annual PET [mm/a]", "index": ""},
             title=f"Annual PET {YEARS[0]}–{YEARS[1]}")
fig.update_layout(showlegend=False)
fig.show()

# %% [markdown]
# ## Try it yourself
# 1. Set `YEARS = ("1980", "2019")`. Is the agreement equally good in all years?
# 2. Which months show the largest difference between Makkink and FAO-56? (Hint: group by
#    `index.month`.) What drives FAO-56 that Makkink ignores?
# 3. Remove the wind conversion to 2 m. Which of the methods in step 5 change?
