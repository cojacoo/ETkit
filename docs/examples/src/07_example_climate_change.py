# %% [markdown]
# # 07 PET in a warmer world with more CO₂
#
# **Data:** Graz Universität (ZAMG station 16412), daily, as in notebook 01.
#
# **Question.** Warming raises the evaporative demand. But plants close their stomata under higher
# CO₂, which raises the surface resistance and *lowers* transpiration. Yang et al. (2019, Nature
# Climate Change 9, 44–48) showed that ignoring this CO₂ effect exaggerates future drying.
#
# **You will learn to**
# - build simple "delta-change" scenarios (observed weather + ΔT, CO₂ level),
# - separate the warming effect from the CO₂ effect,
# - see why temperature-only methods give a different picture of the future.
#
# **How CO₂ enters** `et.pm`: the stomatal resistance grows linearly with CO₂,
# $r_s = r_l / LAI_{eff} \cdot \left(1 + S_{r_s}(CO_2 - 300)\right)$ with $S_{r_s} = 0.0009$ ppm⁻¹
# (Yang et al. 2019).

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices
#
# Each scenario is (temperature change [K], CO₂ [ppm]). The values are rough end-of-century
# levels for Central Europe, for illustration.

# %%
SCENARIOS = {
    "today": (0.0, 420),
    "SSP1-2.6": (1.5, 450),
    "SSP2-4.5": (2.5, 600),
    "SSP5-8.5": (4.5, 1000),
}
PERIOD = ("2010-01-01", "2020-12-31")       # the observed weather that is shifted
TEMPERATURE_METHOD = "oudin"                # a temperature-only method for comparison
LAT_DEG, ELEVATION = 47.0778, 367

# %% [markdown]
# ## 2 Observed weather

# %%
raw = pd.read_csv(DATA / "example_1" / "klima_daily.csv", index_col="time", parse_dates=True)
X = pd.DataFrame({"tmean": raw.t, "tmax": raw.tmax, "tmin": raw.tmin, "rh": raw.rel,
                  "wind": raw.vv, "rs": raw.strahl / 100}).loc[PERIOD[0]:PERIOD[1]]
X.attrs = {"lat": np.deg2rad(LAT_DEG), "elevation": ELEVATION}

# %% [markdown]
# ## 3 One function for one scenario
#
# The relative humidity is kept, so the actual vapour pressure rises with the temperature
# (a common, simple assumption).

# %%
def pet_scenario(dT, co2, use_co2=True):
    """Penman-Monteith PET for the observed weather warmed by dT, with or without the CO2 effect."""
    warm = X.copy()
    warm[["tmean", "tmax", "tmin"]] += dT
    return et.forcing.call(et.pm, warm, co2=co2 if use_co2 else 300)

annual = lambda s: s.resample("YS").sum().mean()

# %% [markdown]
# ## 4 Separate the two effects
#
# For every scenario: warming alone (CO₂ effect switched off), CO₂ alone (no warming), both.

# %%
base = annual(pet_scenario(0, 420))
rows = []
for name, (dT, co2) in SCENARIOS.items():
    rows.append(dict(scenario=name,
                     warming_only=annual(pet_scenario(dT, 420, use_co2=False)) - annual(pet_scenario(0, 420, use_co2=False)),
                     co2_only=annual(pet_scenario(0, co2)) - base,
                     both=annual(pet_scenario(dT, co2)) - base))
effects = pd.DataFrame(rows).set_index("scenario")
effects.round(0)

# %%
fig = px.bar(effects.reset_index().melt(id_vars="scenario", var_name="effect", value_name="dPET"),
             x="scenario", y="dPET", color="effect", barmode="group",
             labels={"dPET": "change in annual PET [mm/a]"},
             title="Warming raises PET, CO₂ lowers it (Penman-Monteith)")
fig.show()

# %% [markdown]
# **What to look for:** in the high-emission scenario the CO₂ effect cancels a large part of the
# warming effect. The two effects nearly add up (`warming_only + co2_only ≈ both`).
#
# ## 5 The same future seen by a temperature-only method

# %%
oudin = {name: annual(et.forcing.call(getattr(et, TEMPERATURE_METHOD), X.assign(tmean=X.tmean + dT)))
         for name, (dT, co2) in SCENARIOS.items()}
compare = pd.DataFrame({
    "Penman-Monteith with CO₂": effects["both"] / base * 100,
    f"{TEMPERATURE_METHOD} (temperature only)": (pd.Series(oudin) / oudin["today"] - 1) * 100,
})
fig = px.bar(compare.reset_index(names="scenario").melt(id_vars="scenario", var_name="method", value_name="change"),
             x="scenario", y="change", color="method", barmode="group",
             labels={"change": "change in annual PET [%]"}, title="Two methods, two futures")
fig.show()

# %% [markdown]
# A temperature-only method can only react to warming: it shows the largest increase. This is the
# argument of Sheffield et al. (2012, Nature 491, 435–438) about drought trends.
#
# ## 6 When in the year does PET change?

# %%
monthly = pd.DataFrame({name: pet_scenario(dT, co2).groupby(X.index.month).mean()
                        for name, (dT, co2) in SCENARIOS.items()})
fig = px.line(monthly, markers=True, labels={"value": "mean PET [mm/d]", "index": "month", "variable": "scenario"},
              title="Seasonal cycle of PET per scenario")
fig.show()

# %% [markdown]
# ## Try it yourself
# 1. Keep the actual vapour pressure (not RH) constant while warming: compute `ea` with
#    `et.calc_ea(tmean=..., rh=...)` before warming and pass it instead of `rh`. What changes?
# 2. Double `srs` (the CO₂ sensitivity) in `et.pm`. How sensitive is the conclusion to this one parameter?
# 3. Replace `oudin` by `hargreaves` or `thornthwaite`. Do all temperature methods react alike?
