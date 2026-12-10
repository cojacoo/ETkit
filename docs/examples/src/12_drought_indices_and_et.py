# %% [markdown]
# # 12 Drought indices and the ET model behind them
#
# Drought indices look like pure precipitation statistics, but most contain an ET model:
#
# | index | ET inside | question |
# |:--|:--|:--|
# | SPI | none | precipitation only, the baseline |
# | SPEI | **PET** in the climatic water balance P − PET | which PET method? |
# | scPDSI | **PET** drives Palmer's two-layer soil bucket, which computes its own **actual ET** | which PET, which soil water capacity (AWC)? |
# | ESI | **actual ET / PET** | which AET model? |
#
# Sheffield, Wood & Roderick (2012, Nature 491, 435–438) showed that the choice of PET alone can
# turn a global drying trend into no trend. Here we test that near Tharandt (Saxony) and check the
# indices against **measurements**: soil water content and eddy-covariance ET at the ICOS station
# DE-Tha. (DWD's soil-moisture products are model output, so they cannot serve as an independent check.)
#
# **Two data sets, two jobs**
# - *Indices* need a long record for their statistics: DWD station Dresden-Klotzsche (22 km from the
#   tower), 1991–2026.
# - *Checks* need measurements: ICOS DE-Tha, 2021–2026, spruce forest.
#
# **You will learn to**
# - build the same index with different PET methods and quantify the spread,
# - open scPDSI's black box: its water balance, its actual ET and its soil storage,
# - test indices and their ET against measured soil water and ET, and choose defensibly.

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices

# %%
# --- long record for the indices (DWD) --------------------------------------------------
STATION = "Dresden-Klotzsche"           # full variable set; "Dippoldiswalde-Reinberg" is closer (11 km) but has no radiation/wind
PERIOD = ("1991-01-01", "2026-08-31")   # indices are standardised over this period
PET_METHODS = ["pm_fao56", "penman", "priestley_taylor", "makkink", "turc_wendling",
               "hargreaves", "thornthwaite", "oudin", "haude_daily"]
SPEI_SCALES = [1, 3, 6, 12]             # accumulation periods [months]
SPEI_SCALE = 3                          # the one used in the main figures
AWC_VALUES = [50, 100, 150, 250]        # soil water capacities tested for scPDSI [mm]
AWC = 100                               # AWC used in the main figures [mm]
AET_MODELS = ["szilagyi", "morton_crae", "lascam"]   # AET models for the Palmer and ESI checks

# --- measurements for the checks (ICOS DE-Tha) ------------------------------------------
ICOS_FLUXES = DATA / "ICOSETC_DE-Tha_FLUXES_INTERIM_L2.parquet"
ICOS_METEO = DATA / "ICOSETC_DE-Tha_METEOSENS_INTERIM_L2.parquet"
CHECK = ("2021-01-01", "2026-08-31")    # period with ICOS data
SWC_LEVEL = "swc_mean"                  # mean of the four levels, or swc_level1 (shallowest) … swc_level4 (deepest)
MIN_DAYS = 15                           # valid days needed for a monthly value
DROUGHT = ("2022-05-01", "2022-10-31")  # a dry summer inside the check period

# %% [markdown]
# ## 2 Data
#
# ### 2.1 Long record for the indices (DWD)

# %%
full = et.forcing.dwd.daily(STATION, start=PERIOD[0], end=PERIOD[1])
site = full.attrs
full["rs"] = full.rs.fillna(et.calc_rad_sol_in(full.n, site["lat"]))
full["pressure"] = full.pressure.fillna(et.calc_press(site["elevation"]))
X = full[["tmean", "tmax", "tmin", "rh", "ea", "wind", "rs", "n", "pressure", "precip"]].interpolate(limit=5)
X.attrs = site
P = X.precip.resample("MS").sum(min_count=25)
print(f"{site['name']}: {X.index[0].date()} to {X.index[-1].date()}, mean P {P.resample('YS').sum().mean():.0f} mm/a")

# %% [markdown]
# ### 2.2 Measurements for the checks (ICOS DE-Tha)
#
# `et.forcing.icos.etc_l2` gives daily soil water content at four depth levels (each the mean
# over four profiles) and ET from eddy covariance (`et_obs_ebc`: gap-filled, energy balance closed).
# Data citation (CC BY 4.0): ICOS RI et al. (2026), Ecosystem final quality (L2) product,
# INTERIM release 2026-2, https://doi.org/10.18160/JX1S-VXZQ

# %%
tha = et.forcing.icos.etc_l2(ICOS_FLUXES, ICOS_METEO, 50.962597, 13.565333, 388.0).loc[CHECK[0]:CHECK[1]]

def monthly_mean(s, k=MIN_DAYS):
    """Monthly mean of a daily series, NaN if fewer than k valid days."""
    return s.resample("MS").mean().where(s.notna().resample("MS").sum() >= k)

swc = pd.DataFrame({c: monthly_mean(tha[c]) for c in tha.filter(like="swc_level")})
swc["swc_mean"] = swc.mean(axis=1, skipna=False)          # profile-and-depth mean, the default check
et_obs = monthly_mean(tha.et_obs_ebc) * swc.index.days_in_month          # mm per month
fig = px.line(swc, labels={"value": "soil water content [vol-%]", "index": "", "variable": "depth level"},
              title="Measured soil water at DE-Tha (monthly means)")
fig.show()

# %% [markdown]
# **The check quantity: soil-water anomaly.** With only ~5 years we cannot standardise per calendar
# month as the indices do. Instead we remove the mean seasonal cycle and divide by the standard
# deviation of what remains: 0 means "normal for this month", negative means drier.

# %%
def anomaly(s):
    deseasonal = s - s.groupby(s.index.month).transform("mean")
    return deseasonal / deseasonal.std()

swc_anomaly = swc.apply(anomaly)
sm_anomaly = swc_anomaly[SWC_LEVEL]
print(f"months with soil water ({SWC_LEVEL}): {sm_anomaly.notna().sum()}; with ET: {et_obs.notna().sum()}")

# %% [markdown]
# **Caveat: station vs tower.** The indices use precipitation at Dresden-Klotzsche, the soil at the
# tower receives its own. How similar are they?

# %%
p_tower = tha.precip.resample("MS").sum(min_count=MIN_DAYS)
p_both = pd.DataFrame({f"DWD {site['name']}": P, "ICOS tower": p_tower}).loc[CHECK[0]:CHECK[1]].dropna()
fig = px.scatter(p_both, x=p_both.columns[0], y="ICOS tower", labels={"value": "mm/month"},
                 title=f"Monthly precipitation, station vs tower (r = {p_both.corr().iloc[0, 1]:.2f})")
fig.add_shape(type="line", x0=0, y0=0, x1=p_both.max().max(), y1=p_both.max().max(), line=dict(dash="dash", color="grey"))
fig.show()

# %% [markdown]
# ## 3 Step 1: PET from the methods
#
# The ensemble below enters all indices. Its spread and its **trend** are what Sheffield et al.
# worried about: a PET that rises faster makes the index drier over time.

# %%
pet_daily = pd.DataFrame({m: et.PET(m).predict(X) for m in PET_METHODS}, index=X.index)
pet = pet_daily.resample("MS").sum(min_count=25)
annual = pet.loc[:"2025"].resample("YS").sum()
trend = annual.apply(lambda s: np.polyfit(s.index.year, s.values, 1)[0] * 10)
summary = pd.DataFrame({"mean PET [mm/a]": annual.mean(), "trend [mm/decade]": trend,
                        "family": et.registry.query().family.reindex(PET_METHODS)})
fig = px.bar(summary.reset_index(names="method"), x="method", y="trend [mm/decade]", color="family",
             hover_data=["mean PET [mm/a]"], title=f"Trend of annual PET 1991–2025, {site['name']}")
fig.show()
summary.round(0)

# %% [markdown]
# **Sanity check: PET must not fall below measured ET in summer.** The tower measures *actual* ET of
# a forest. From May to September a potential rate below it is physically implausible. (In winter a
# rough, wet spruce canopy can evaporate intercepted water faster than a grass-reference PET, so
# winter months are excluded.)
#
# This check caught an input error: Haude's method needs the 14:00 temperature and humidity. Fed
# with daily *means* (`haude`), it halves the vapour pressure deficit and falls below the tower ET in
# several summer months. `haude_daily` uses the daily proxies T14 ≈ tmax and e14 ≈ daily mean vapour
# pressure. Swap `"haude"` for `"haude_daily"` in your choices to see the effect.

# %%
months = et_obs.dropna().index
months = months[months.month.isin(range(5, 10))]
print("May-September months with PET < measured tower ET (of", len(months), "):")
(pet.reindex(months).lt(et_obs[months], axis=0)).sum()

# %% [markdown]
# ## 4 SPEI with every PET
#
# SPEI standardises the accumulated climatic water balance P − PET (Vicente-Serrano et al. 2010).
# All indices are computed on the whole record and then compared with the measurements in the check period.
#
# **Why the PET method hardly changes SPEI:** the standardisation is done per calendar month, so a
# constant bias of a PET method cancels out. Only the PET *anomalies* remain, and here they are much
# smaller than the precipitation anomalies:

# %%
def monthly_anomaly_sd(s):
    """Standard deviation of the anomalies from the mean seasonal cycle, April-October."""
    a = s - s.groupby(s.index.month).transform("mean")
    return a[a.index.month.isin(range(4, 11))].std()

pd.concat([pet.apply(monthly_anomaly_sd), pd.Series({"precipitation": monthly_anomaly_sd(P)})]
          ).round(1).rename("sd of monthly anomalies, Apr-Oct [mm]")

# %%
spei = {(m, k): et.indices.compute_spei(P, pet[m], scale=k) for m in PET_METHODS for k in SPEI_SCALES}
spei = pd.DataFrame(spei)
spei.columns.names = ["pet", "scale"]
spi = pd.DataFrame({k: et.indices.compute_spi(P, scale=k) for k in SPEI_SCALES})
s3 = spei.xs(SPEI_SCALE, axis=1, level="scale").loc[CHECK[0]:CHECK[1]]

fig = go.Figure()
fig.add_scatter(x=s3.index, y=s3.max(axis=1), line=dict(width=0), showlegend=False, hoverinfo="skip")
fig.add_scatter(x=s3.index, y=s3.min(axis=1), fill="tonexty", fillcolor="rgba(37,125,224,0.25)",
                line=dict(width=0), name=f"SPEI-{SPEI_SCALE}, range of all PET methods")
fig.add_scatter(x=s3.index, y=s3["pm_fao56"], name=f"SPEI-{SPEI_SCALE}, pm_fao56", line=dict(color=COLORS[0]))
fig.add_scatter(x=sm_anomaly.index, y=sm_anomaly, name=f"measured soil-water anomaly ({SWC_LEVEL})",
                mode="lines+markers", line=dict(color="black", width=2))
fig.add_vrect(x0=DROUGHT[0], x1=DROUGHT[1], fillcolor="grey", opacity=0.12, line_width=0)
fig.update_layout(title="SPEI (DWD station) vs measured soil water (ICOS tower)", yaxis_title="index / anomaly")
fig.show()

# %% [markdown]
# ## 5 Which index time scale matches which soil depth?
#
# Correlation of SPI and SPEI (FAO-56 PET) at each accumulation period with the measured anomaly
# at each depth level. Deeper soil integrates over longer periods. We use the mean over all levels
# as the default check, not the best-matching level: choosing the level that agrees best would be
# cherry-picking.

# %%
def corr_with(series, target):
    both = pd.concat([pd.Series(np.asarray(series, float), index=series.index), target], axis=1).dropna()
    return both.corr().iloc[0, 1] if len(both) > 10 else np.nan

rows = {}
for k in SPEI_SCALES:
    rows[f"SPI-{k}"] = {lvl: corr_with(spi[k], swc_anomaly[lvl]) for lvl in swc_anomaly}
    rows[f"SPEI-{k} (pm_fao56)"] = {lvl: corr_with(spei[("pm_fao56", k)], swc_anomaly[lvl]) for lvl in swc_anomaly}
fig = px.imshow(pd.DataFrame(rows).T.round(2), text_auto=True, color_continuous_scale="Blues", aspect="auto",
                labels={"x": "depth level (1 = shallowest)", "y": "", "color": "r"},
                title="Correlation with the measured soil-water anomaly")
fig.show()

# %% [markdown]
# ## 6 scPDSI with every PET and every AWC
#
# The self-calibrating Palmer index (Wells et al. 2004) runs a monthly two-layer soil bucket of
# capacity AWC, with PET as the demand. Palmer (1965) used Thornthwaite.

# %%
scpdsi = {(m, awc): et.indices.compute_scpdsi(P, pet[m], awc_mm=awc)["scpdsi"]
          for m in PET_METHODS for awc in AWC_VALUES}
scpdsi = pd.DataFrame(scpdsi)
scpdsi.columns.names = ["pet", "awc"]
r_sm = scpdsi.apply(lambda s: corr_with(s, sm_anomaly)).unstack("awc")
fig = px.imshow(r_sm.round(2), text_auto=True, color_continuous_scale="Blues", aspect="auto",
                labels={"x": "AWC [mm]", "y": "PET method", "color": "r"},
                title=f"scPDSI vs measured soil-water anomaly ({SWC_LEVEL}) for every PET × AWC")
fig.show()

# %% [markdown]
# **What to look for:** does the PET method or the AWC matter more? A row that stays dark across
# all AWC means a robust PET choice; a strong left-right gradient means the soil parameter dominates.
#
# ## 7 Inside scPDSI: its actual ET and its soil water, against measurements
#
# `et.indices.palmer_water_balance` returns the bucket that scPDSI runs internally. Two checks:
# 1. **Palmer's actual ET** against eddy-covariance ET at the tower and against our AET models,
# 2. **Palmer's soil storage** against the measured soil water content.
#
# Keep in mind: the tower stands in a spruce forest, the DWD station on open land; forest ET is
# typically higher. A gap of tens of mm is expected, a factor is not.

# %%
palmer = {m: et.indices.palmer_water_balance(P, pet[m], awc_mm=AWC) for m in PET_METHODS}

Xm = X.resample("MS").mean()
Xm.attrs = site
days = lambda s: s.mul(s.index.days_in_month, axis=0)          # mm/d -> mm/month
tower_cal = slice(CHECK[0], "2023-12-31")                       # the lascam bucket is calibrated to tower ET here
bucket = et.Pipeline(et.PET("pm_fao56"), et.AET("lascam")).fit(X.loc[tower_cal], tha.et_obs_ebc.loc[tower_cal])
our_aet = pd.DataFrame({
    "szilagyi (CR)": days(pd.Series(et.AET("szilagyi").predict(Xm), index=Xm.index)).fillna(0),
    "morton_crae (CR)": days(pd.Series(et.AET("morton_crae").predict(Xm), index=Xm.index)),
    "lascam bucket (calibrated to tower ET 2021-23)": pd.Series(bucket.predict(X), index=X.index).resample("MS").sum(),
})
ck = slice(CHECK[0], CHECK[1])
per_year = lambda s: s.loc[ck].where(et_obs.notna()).mean() * 12      # mean over months with tower ET, per year

checks = pd.DataFrame({
    m: {"PET [mm/a]": pet[m].loc[ck].mean() * 12,
        "AET [mm/a] (tower months)": per_year(w.aet),
        "r(AET, tower ET), monthly": corr_with(w.aet.loc[ck], et_obs),
        "r(storage, measured soil water)": corr_with(w.storage.loc[ck], swc[SWC_LEVEL]),
        "r(scPDSI, soil-water anomaly)": corr_with(scpdsi[(m, AWC)].loc[ck], sm_anomaly)}
    for m, w in palmer.items()}).T
checks.index = [f"Palmer, PET = {m}" for m in checks.index]
for name, s in our_aet.items():
    checks.loc[name, ["AET [mm/a] (tower months)", "r(AET, tower ET), monthly"]] = [per_year(s), corr_with(s.loc[ck], et_obs)]
checks.loc["ICOS tower (measured)", "AET [mm/a] (tower months)"] = et_obs.mean() * 12
checks.round(2)

# %%
seasonal = pd.DataFrame({f"Palmer ({m})": w.aet.loc[ck] for m, w in palmer.items() if m in ("pm_fao56", "thornthwaite", "haude_daily")})
seasonal = seasonal.join(our_aet.loc[ck]).assign(**{"ICOS tower ET (measured)": et_obs})
seasonal = seasonal.where(et_obs.notna(), axis=0)
seasonal = seasonal.groupby(seasonal.index.month).mean()
fig = px.line(seasonal, markers=True, labels={"value": "ET [mm/month]", "index": "month", "variable": ""},
              title="Actual ET inside scPDSI and of the AET models vs measured ET (mean seasonal cycle)")
fig.show()

# %%
w = palmer["pm_fao56"]
rel = lambda s: (s - s.min()) / (s.max() - s.min())
fig = go.Figure()
fig.add_scatter(x=w.loc[ck].index, y=w.storage.loc[ck] / AWC, name=f"Palmer storage / AWC (PET = pm_fao56, AWC = {AWC} mm)")
fig.add_scatter(x=swc.index, y=rel(swc[SWC_LEVEL]), name=f"measured soil water, {SWC_LEVEL} (min-max scaled)",
                mode="lines+markers", line=dict(color="black"))
fig.add_vrect(x0=DROUGHT[0], x1=DROUGHT[1], fillcolor="grey", opacity=0.12, line_width=0)
fig.update_layout(title="The soil water inside scPDSI vs measured soil water", yaxis_title="relative wetness [-]")
fig.show()

# %% [markdown]
# **What to look for**
# - Palmer's bucket evaporates its 1-inch surface layer at the potential rate. With a high PET it
#   gives too much summer ET and empties too fast; with a low PET it barely dries.
# - If *all* plausible PET methods give a Palmer ET above the measurement, the bucket itself is the
#   problem. Palmer's bucket drains only when it is full. Where annual PET exceeds P (here), it
#   rarely fills, so runoff is almost zero and Palmer's AET ≈ P, whatever the PET. The real forest
#   soil drains all year: the tower ET is only about 60–75 % of P.
# - What scPDSI self-calibrates are the climatic characteristic K and the duration factors of the
#   index recursion (Wells et al. 2004), not the soil store: AWC stays your choice.
# - Beware of the PET that "fixes" Palmer's ET: a PET that is too low (e.g. Haude with daily means)
#   compensates the bucket error. Right answer, wrong reason. Judge the PET first on its own (section 3).
#
# ## 8 ESI: from models and from the measurement
#
# The Evaporative Stress Index (Anderson et al. 2011) is the anomaly of AET/PET. With eddy
# covariance we can compute an **observed** ESI and see which model reproduces it.
# Same short-record anomaly definition as for the soil water.

# %%
pet_ref = pet["pm_fao56"].loc[ck]
ratio = pd.DataFrame({name: s.loc[ck] / pet_ref for name, s in our_aet.items()})
ratio["observed (tower ET / PET)"] = et_obs / pet_ref
warm = ratio.index.month.isin(range(4, 11))           # ET/PET is meaningless when PET is ~0 (winter)
esi = ratio[warm].apply(anomaly).reindex(ratio.index)
fig = px.line(esi, markers=True, labels={"value": "ESI (anomaly of AET/PET)", "index": "", "variable": "AET from"},
              title="ESI, April–October, from models and from the measurement")
fig.add_vrect(x0=DROUGHT[0], x1=DROUGHT[1], fillcolor="grey", opacity=0.12, line_width=0)
fig.show()
pd.DataFrame({"r with observed ESI": esi.corr()["observed (tower ET / PET)"],
              "r with soil-water anomaly": esi.apply(lambda s: corr_with(s, sm_anomaly))}).round(2)

# %% [markdown]
# ## 9 Combined indicators: precipitation, soil water and vegetation together
#
# Drought moves through a chain: rain fails, the soil dries, the vegetation suffers. The **Combined
# Drought Indicator** of the European Drought Observatory (CDI v4.1, EDO 2026; after
# Cammalleri et al. 2021) follows it every dekad (10 days):
#
# | stage | condition |
# |:--|:--|
# | 1 watch | rain dry: SPI-3 ≤ −1 or SPI-1 ≤ −2 |
# | 2 warning | soil water dry: z ≤ −1, and rain not clearly above normal |
# | 3 alert | vegetation stressed: fAPAR z ≤ −1, and rain or soil dry |
# | 4 full recovery | all normal again |
# | 5, 6 temporary recovery | soil water (5) or fAPAR (6) back between −0.5 and 0, for one dekad |
#
# Dry rain or dry soil *starts* an event. Once started, dry soil or stressed vegetation keeps it going. Vegetation
# is ignored when the month was very wet (SPI-1 > 1).
#
# ### 9.1 At the tower, from measurements
#
# SPI from the long DWD record; soil water and fAPAR measured at DE-Tha.

# %%
STAGE_COLORS = {"no drought": "#e8e8e8", "watch": "#ffe600", "warning": "#ffa500", "alert": "#e60000",
                "full recovery": "#9ff0d8", "temporary soil-moisture recovery": "#d9b84a", "temporary fAPAR recovery": "#e88080"}

def stage_chart(c, title):
    """Dekads as tiles, one row per year."""
    d = c.dropna(subset="cdi")
    codes = {v: k for k, v in et.indices.CDI_CLASSES.items()}
    dekad = (d.index.month - 1) * 3 + (d.index.day - 1) // 10
    grid = d.assign(year=d.index.year, dekad=dekad).pivot(index="year", columns="dekad", values="cdi").reindex(columns=range(36))
    steps = [(x, col) for name, col in STAGE_COLORS.items() for x in (codes[name] / 7, (codes[name] + 1) / 7)]
    steps = sorted(steps, key=lambda t: t[0])
    fig = go.Figure(go.Heatmap(z=grid, x=grid.columns / 3 + 1, y=grid.index, zmin=-0.5, zmax=6.5, colorscale=steps, xgap=1, ygap=1,
                               colorbar=dict(tickvals=list(range(7)), ticktext=list(et.indices.CDI_CLASSES.values()))))
    fig.update_layout(title=title, xaxis=dict(title="month", dtick=1), yaxis=dict(autorange="reversed", dtick=1), height=200 + 22 * len(grid))
    return fig

fapar = tha.fapar.rolling(15, center=True, min_periods=5).median()     # one below-canopy sensor is noisy
swc_daily = tha.filter(like="swc_level").mean(axis=1, skipna=False)
cdi_tha = et.indices.compute_cdi(X.precip, swc_daily, fapar)
stage_chart(cdi_tha, "CDI at DE-Tha from measured soil water and fAPAR").show()
cdi_tha.loc[DROUGHT[0]:DROUGHT[1]].round(2)

# %% [markdown]
# **What to look for**
# - The dry summer 2022: watch in May, alert from June, recovery in September (heavy rain). It skips the
#   warning stage because fAPAR fell below −1 one dekad before the soil water did.
# - Alerts in *winter* are doubtful. fAPAR of an evergreen forest hardly varies,
#   so its z-score magnifies sensor noise and drift (one PAR sensor below the canopy). The CDI was made for
#   satellite fAPAR over farmland; read it here from April to October.
# - The baseline is only 5-6 years (EDO: 18-24). A z-score from 5 years cannot go below −1.8, and
#   every series has its "driest of five" whether or not it was a drought.
#
# ### 9.2 The long record: does it find the known droughts?
#
# Without long fAPAR we use watch and warning only, with the soil water of the calibrated `lascam` bucket.
# Central European droughts to look for: 2003, 2015, 2018-2020, 2022. Is one missing? A drought by
# heat and evaporation shows up late, when the soil is already dry, or not at all. Compare with SPEI.

# %%
bucket_run = et.registry.get("lascam").func(X.precip, pet_daily["pm_fao56"], full=True, **bucket.aet.params_)
storage = pd.Series(np.asarray(bucket_run.storage), index=X.index)
cdi_long = et.indices.compute_cdi(X.precip, storage)
stage_chart(cdi_long, f"CDI without fAPAR, {site['name']}, soil water from the lascam bucket").show()
share = cdi_long.cdi.isin([1, 2, 5]).where(cdi_long.cdi.notna())
share = share[share.index.month.isin(range(4, 11))].astype(float)
share.groupby(share.index.year).mean().sort_values(ascending=False).head(8).mul(100).round(0).rename("% of Apr-Oct dekads in drought").to_frame().T

# %% [markdown]
# ### 9.3 Other ways to combine, and drought events
#
# - **MSDI** (Hao & AghaKouchak 2014): the joint rank of precipitation and soil water.
# - **Percentile CDI** (the Australian monitor, Guillory et al. 2023): weighted mean of the ranks of
#   SPI-3, soil water, PET (inverted) and, if available, fAPAR.
# - **EDI** (Byun & Wilhite 1999): daily, from precipitation only, recent rain counts most.
# - `et.indices.events` turns any index into a list of droughts (McKee: below 0 and reaching −1).

# %%
combined = pd.DataFrame({
    "MSDI (P + bucket)": et.indices.msdi(X.precip, storage),
    "percentile CDI (P + bucket + PET)": et.indices.percentile_cdi(X.precip, storage, pet_daily["pm_fao56"]),
    "EDI (monthly mean)": et.indices.edi(X.precip).resample("MS").mean(),
    "bucket storage alone": et.indices.standardized(storage),
    f"SPI-{SPEI_SCALE}": spi[SPEI_SCALE],
    f"SPEI-{SPEI_SCALE}, log-logistic": et.indices.compute_spei(P, pet["pm_fao56"], scale=SPEI_SCALE, distribution="log-logistic"),
})
r_combined = combined.loc[ck].apply(lambda s: corr_with(s, sm_anomaly)).rename("r with measured soil-water anomaly")
r_combined.sort_values(ascending=False).round(2).to_frame()

# %%
drought_events = et.indices.events(combined[f"SPEI-{SPEI_SCALE}, log-logistic"])
drought_events.sort_values("severity", ascending=False).head(8).round({"severity": 1, "peak": 1})

# %% [markdown]
# **What to look for:** combining is not automatically better. At this site the MSDI and the percentile
# CDI follow the measured soil water *less* well than plain SPI or SPEI, because they inherit the errors
# of the bucket model, whose storage alone tracks it only weakly. A combined indicator needs good,
# independent inputs. And with ~5 years of checks, differences below about 0.15 are ties.

# %% [markdown]
# ## 10 Synthesis: which index variant tracks the measured soil water?
#
# Every variant on two criteria: correlation with the measured soil-water anomaly (x) and the
# minimum during the dry summer (y, more negative = more severe). Colour = index; the labels name
# the PET (SPEI, scPDSI) or AET model (ESI). The indices have different scales (scPDSI reaches −5,
# SPEI about −3), so compare severities only *within* one index.

# %%
def row(kind, name, s):
    s = pd.Series(np.asarray(s, float), index=s.index)
    return dict(index=kind, variant=name, r=corr_with(s.loc[ck], sm_anomaly),
                drought_min=s.loc[DROUGHT[0]:DROUGHT[1]].min())

rows = [row(f"SPEI-{SPEI_SCALE}", m, spei[(m, SPEI_SCALE)]) for m in PET_METHODS]
rows += [row("scPDSI", m, scpdsi[(m, AWC)]) for m in PET_METHODS]
rows += [row(f"SPI-{SPEI_SCALE}", "precipitation only", spi[SPEI_SCALE])]
rows += [row("ESI", n, esi[n]) for n in esi]
synth = pd.DataFrame(rows)
fig = px.scatter(synth, x="r", y="drought_min", color="index", text="variant", hover_name="variant",
                 labels={"r": "correlation with measured soil-water anomaly", "drought_min": f"minimum {DROUGHT[0][:7]} … {DROUGHT[1][:7]}"},
                 title="Index variants vs measured soil water (ICOS DE-Tha)", height=600)
fig.update_traces(marker_size=10, textposition="top center", textfont_size=9)
fig.show()
synth.sort_values("r", ascending=False).round(2)

# %% [markdown]
# **Reading the synthesis**
# - Variants on the right track the measured soil water best. Is that the same PET for SPEI and scPDSI?
# - The vertical spread within one index is the uncertainty of "how severe was the dry summer" that
#   comes only from the ET model.
# - With ~5 years of measurements the correlations are uncertain (roughly ±0.15). Treat
#   differences smaller than that as ties.
# - Station and tower precipitation agree only moderately (section 2.2). That limits *every*
#   index here, whatever the ET model: the soil at the tower responds to its own rain.
# - The `lascam` bucket was calibrated to tower ET (2021–2023), so its ESI is not independent of the
#   observed ESI in those years; its correlation with soil water still is.
#
# ## Try it yourself
# 1. Change `SWC_LEVEL` to `swc_level1` and `swc_level4`, and `SPEI_SCALE` to 1 and 12. Does the best
#    scale follow the depth?
# 2. Set `STATION = "Dippoldiswalde-Reinberg"` (closer, but only temperature and humidity) and keep only
#    `PET_METHODS = ["hargreaves", "thornthwaite", "oudin", "haude_daily"]`. Does the closer station track the
#    tower better?
# 3. Calibrate a PET method to FAO-56 (notebook 05) before computing the indices. Do the indices then agree?
# 4. Which AWC makes Palmer's storage track the measured soil water best? Is it physically plausible for
#    a stony forest soil?
