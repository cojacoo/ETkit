# %% [markdown]
# # 13 ET from vegetation physiology: PT-JPL, PT-JPL-SM and an optimality model
#
# The methods so far describe the atmosphere's demand (PET) and reduce it with a soil bucket or a
# complementary relationship. The models here start from the **vegetation**:
#
# | model | idea | extra inputs |
# |:--|:--|:--|
# | PT-JPL (Fisher et al. 2008) | Priestley-Taylor ET, split into transpiration, soil evaporation and interception, each reduced by simple constraints (humidity, temperature, green canopy) | fAPAR |
# | PT-JPL-SM (Purdy et al. 2018) | as PT-JPL, but the soil and plant water constraints come from measured soil water | fAPAR, soil water |
# | Tan et al. (2023) | stomata trade carbon gain against water loss (P model): GPP → canopy conductance → Penman-Monteith transpiration → ET | fAPAR, PPFD, CO2, soil water |
#
# All three were built for satellite data. At the ICOS station DE-Tha (spruce forest, Tharandt) we
# can measure their inputs directly: fAPAR from PAR sensors above and below the canopy, CO2 from the
# eddy-covariance system, and the check comes from the same tower (eddy-covariance ET).
#
# Data citation (CC BY 4.0): ICOS RI et al. (2026), Ecosystem final quality (L2) product,
# INTERIM release 2026-2, https://doi.org/10.18160/JX1S-VXZQ
#
# **You will learn to**
# - derive fAPAR from PAR measurements,
# - read the ET partitioning of PT-JPL and see which constraint does the work,
# - follow the chain GPP → conductance → transpiration of an optimality model,
# - compare uncalibrated and calibrated models at daily, weekly and monthly scale.

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices

# %%
ICOS_FLUXES = DATA / "ICOSETC_DE-Tha_FLUXES_INTERIM_L2.zip"
ICOS_METEO = DATA / "ICOSETC_DE-Tha_METEOSENS_INTERIM_L2.zip"
SITE = dict(lat_deg=50.962597, lon=13.565333, elevation=388.0, wind_height=42.0)
PERIOD = ("2021-01-01", "2026-08-31")
CALIBRATION = ("2021-01-01", "2023-12-31")   # PT-JPL's alpha is fitted here, tested on the rest
CANOPY_HEIGHT = 28.0      # [m] spruce stand, needed by PT-JPL-SM
ET_PET = 0.75             # mean ET/PET of the site, sets the soil-water stress in the P model
FAPAR_SMOOTHING = 15      # [days] running median: a single below-canopy PAR sensor is noisy

# %% [markdown]
# ## 2 Data and fAPAR
#
# `et.forcing.icos.etc_l2` returns daily means. fAPAR is the share of incoming PAR that is neither
# reflected (PPFD_OUT) nor transmitted to the forest floor (PPFD_BC_IN). Soil water: the mean over
# the four depth levels, in vol-%.

# %%
tha = et.forcing.icos.etc_l2(ICOS_FLUXES, ICOS_METEO, SITE["lat_deg"], SITE["lon"], SITE["elevation"],
                             wind_height=SITE["wind_height"]).loc[PERIOD[0]:PERIOD[1]]
X = tha.copy()
X["wind"] = et.forcing.wind_2m(tha.wind, SITE["wind_height"])              # sonic at 42 m -> 2 m
X["swc"] = tha.filter(like="swc_level").mean(axis=1, skipna=False)
X["fapar"] = tha.fapar.rolling(FAPAR_SMOOTHING, center=True, min_periods=5).median()
X.attrs = tha.attrs
obs = X.et_obs_ebc                                                          # measured ET [mm/d]

fig = px.line(pd.DataFrame({"fAPAR (daily)": tha.fapar, f"fAPAR ({FAPAR_SMOOTHING}-day median)": X.fapar}),
              labels={"value": "fAPAR [-]", "index": ""}, title="fAPAR of the spruce canopy from PAR sensors")
fig.show()

# %% [markdown]
# **What to look for:** an evergreen canopy absorbs about 85–90 % of PAR all year. That matters below:
# PT-JPL uses the *seasonality* of fAPAR as its plant-water signal, and here there is almost none.
#
# ## 3 PT-JPL: which constraint does the work?

# %%
jpl = et.aet.pt_jpl(X.tmean, X.rh, X.rn, X.fapar, g=X.g, tmax=X.tmax, pressure=X.pressure, full=True)
seasonal = jpl[["T", "Ei", "Es"]].where(obs.notna(), axis=0)
seasonal = seasonal.groupby(seasonal.index.month).mean()
fig = go.Figure()
for col, name in [("T", "transpiration"), ("Ei", "interception"), ("Es", "soil evaporation")]:
    fig.add_bar(x=seasonal.index, y=seasonal[col], name=name)
tower = obs.groupby(obs.index.month).mean()
fig.add_scatter(x=tower.index, y=tower, name="tower ET (measured)", mode="lines+markers", line=dict(color="black"))
fig.update_layout(barmode="stack", title="PT-JPL (uncalibrated): mean seasonal cycle of the components",
                  xaxis_title="month", yaxis_title="ET [mm/d]")
fig.show()
(jpl[["ET", "T", "Ei", "Es", "PET"]][obs.notna()].mean() * 365).round(0).rename("mm/a").to_frame().T.assign(tower=round(obs.mean() * 365))

# %% [markdown]
# **What to look for**
# - Priestley-Taylor PET over this dark canopy is high (> 900 mm/a), because a forest absorbs much
#   more radiation than grass.
# - The constraints remove little: the temperature and plant-water factors are close to 1 (fAPAR
#   hardly changes), and with a mean RH of about 73 % the wetness factor RH⁴ sends ~0.4 of the
#   canopy energy to interception, rain or not.
# - Hardly any energy reaches the soil under LAI ≈ 4, so soil evaporation is small.
#
# ## 4 PT-JPL-SM: measured soil water instead of humidity proxies

# %%
jsm = et.aet.pt_jpl_sm(X.tmean, X.rh, X.rn, X.fapar, X.swc, canopy_height=CANOPY_HEIGHT, g=X.g,
                       tmax=X.tmax, pressure=X.pressure, full=True)
both = pd.DataFrame({"PT-JPL": jpl.ET, "PT-JPL-SM": jsm.ET, "tower": obs, "soil water [vol-%] / 10": X.swc / 10})
fig = px.line(both.resample("W").mean(), labels={"value": "mm/d", "index": ""},
              title="PT-JPL vs PT-JPL-SM vs measured ET (weekly means)")
fig.show()

# %% [markdown]
# **What to look for:** the two versions differ in dry spells only, and only a little. The
# soil-water term acts on soil evaporation (small under a closed canopy) and on transpiration via
# f_TRM. The bias both share comes from the PET level, not from the soil.
#
# ## 5 Tan et al. (2023): from photosynthesis to transpiration
#
# Weekly means, as in the paper. The chain:
# 1. χ = c_i/c_a from temperature, VPD and CO2 (the P model's least-cost optimum),
# 2. GPP from absorbed light, fAPAR · PPFD, with a light-use efficiency that follows from χ,
# 3. canopy conductance G_s = 1.6 GPP / (c_a (1 − χ)),
# 4. transpiration T from Penman-Monteith with G_s and the canopy share fAPAR · (R_n − G),
# 5. ET = T / (T:ET), with an empirical T:ET function.

# %%
W = X.resample("W").mean()
tan = et.aet.tan2023(W.tmean, W.rh, W.rn, W.wind, W.fapar, W.ppfd, W.co2, W.swc, g=W.g, et_pet=ET_PET,
                     pressure=W.pressure, full=True)
fig = px.line(tan[["GPP", "gs", "chi"]], facet_row="variable", height=600,
              labels={"value": "", "index": ""}, title="P model: GPP [g C m-2 d-1], G_s [mm/s], χ [-]")
fig.update_yaxes(matches=None)
fig.show()
weekly_obs = obs.resample("W").mean().where(obs.notna().resample("W").sum() >= 5)
fig = px.line(pd.DataFrame({"Tan et al. (2023)": tan.ET, "tower": weekly_obs}), labels={"value": "ET [mm/d]", "index": ""},
              title="Optimality ET vs measured ET (weekly)")
fig.show()
print(f"T:ET of eq. 8 (clipped to <= 1): mean {tan['T:ET'].mean():.2f}")

# %% [markdown]
# **What to look for:** for this dense canopy eq. 8 gives T:ET > 1 (fAPAR ≈ 0.88 alone contributes
# 1.0), so the clip sets ET = T: the empirical partition does not resolve dense forests. The
# transpiration part, with no site parameter at all, already lands close to the tower.
#
# ## 6 Evaluation at three time scales
#
# Uncalibrated first, then PT-JPL with its Priestley-Taylor α fitted on the calibration period and
# tested on the remaining years.

# %%
def scores(sim, ob):
    b = pd.concat([sim, ob], axis=1).dropna()
    return dict(n=len(b), r=b.corr().iloc[0, 1], KGE=et.inspection.kge(b.iloc[:, 1], b.iloc[:, 0]),
                bias=b.iloc[:, 0].mean() / b.iloc[:, 1].mean() - 1)

def at_scale(s, scale):
    return {"daily": s, "weekly": s.resample("W").mean(), "monthly": s.resample("MS").mean()}[scale]

def obs_at(scale):
    k = {"daily": 1, "weekly": 5, "monthly": 15}[scale]
    rule = {"weekly": "W", "monthly": "MS"}.get(scale)
    return obs if rule is None else obs.resample(rule).mean().where(obs.notna().resample(rule).sum() >= k)

test = slice(pd.Timestamp(CALIBRATION[1]) + pd.Timedelta("1D"), PERIOD[1])
fitted = {m: et.AET(m, **kw).fit(X.loc[obs.loc[CALIBRATION[0]:CALIBRATION[1]].dropna().index],
                                   obs.loc[CALIBRATION[0]:CALIBRATION[1]].dropna())
          for m, kw in [("pt_jpl", {}), ("pt_jpl_sm", dict(canopy_height=CANOPY_HEIGHT))]}
models = {"PT-JPL": jpl.ET, "PT-JPL-SM": jsm.ET, "Tan et al. 2023 (weekly)": tan.ET,
          "pm_fao56 (PET, reference)": et.forcing.call(et.pm_fao56, X)}
models.update({f"{m}, alpha = {e.params_['alpha']:.2f} (fitted)": pd.Series(e.predict(X), index=X.index)
               for m, e in fitted.items()})
rows = [dict(model=name, scale=sc, **scores(at_scale(s, sc).loc[test], obs_at(sc).loc[test]))
        for name, s in models.items() for sc in ("daily", "weekly", "monthly")
        if not (sc == "daily" and "weekly" in name)]
table = pd.DataFrame(rows)
fig = px.bar(table, x="model", y="KGE", color="scale", barmode="group",
             title=f"KGE against tower ET, test period {test.start.date()} to {PERIOD[1]}")
fig.show()
table.round(2)

# %% [markdown]
# **Reading the evaluation**
# - Correlations are high for all models (they all follow the radiation cycle). KGE separates them by
#   bias.
# - Uncalibrated, the optimality model is the only one near the tower; PT-JPL needs α ≈ 0.7 instead of
#   1.26 for this forest.
# - Weekly and monthly scores are higher than daily: day-to-day noise of the tower and of the forcing
#   averages out.
#
# ## Try it yourself
# 1. Set `FAPAR_SMOOTHING = 1`. How sensitive are the models to the noisy below-canopy sensor?
# 2. Change `ET_PET` to 0.4 and 1.0. When does the soil-water stress on GPP matter at DE-Tha?
# 3. In `et.aet.pt_jpl`, the wetness factor is RH⁴. The JPL code sets it to ~0 below RH = 0.7. Compute
#    interception both ways: how much of PT-JPL's bias does this explain?
# 4. Run the Tan model on daily instead of weekly means. Why does the paper insist on weekly steps?
