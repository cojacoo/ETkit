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
# turn a global drying trend into no trend. Here we test that at one station, and check the indices
# against an independent quantity: **soil moisture** (DWD AMBAV, grass on loam).
#
# **You will learn to**
# - build the same index with different PET methods and quantify the spread,
# - open scPDSI's black box: its water balance, its actual ET and its soil storage,
# - test indices and their ET against soil moisture, and choose defensibly.

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices

# %%
STATION = "Chemnitz"
PERIOD = ("1991-01-01", "2025-12-31")      # indices are standardised over this whole period
PET_METHODS = ["pm_fao56", "penman", "priestley_taylor", "makkink", "turc_wendling",
               "hargreaves", "thornthwaite", "oudin", "haude"]
SPEI_SCALE = 3                            # accumulation period [months]
AWC_VALUES = [50, 100, 150, 250]          # soil water capacities tested for scPDSI [mm]
AWC = 150                                 # AWC used in the figures [mm]
SOIL_MOISTURE = "sm_grass_loam"           # AMBAV soil moisture used as the independent check
REFERENCE_AET = "aet_grass_loam"          # AMBAV actual ET, for the Palmer ET check
AET_MODELS = ["szilagyi", "morton_crae", "lascam"]   # AET models for ESI (lascam = MARRMoT evap_19)
DROUGHT = ("2018-04-01", "2020-10-31")    # an event to look at

# %% [markdown]
# ## 2 Data
#
# Daily DWD weather (same preparation as notebook 11) and AMBAV output; everything is analysed
# as monthly values.

# %%
full = et.forcing.dwd.daily(STATION, start=PERIOD[0], end=PERIOD[1])
ambav = et.forcing.dwd.ambav(STATION, start=PERIOD[0], end=PERIOD[1])
site = full.attrs
full["rs"] = full.rs.fillna(et.calc_rad_sol_in(full.n, site["lat"]))
full["pressure"] = full.pressure.fillna(et.calc_press(site["elevation"]))
X = full[["tmean", "tmax", "tmin", "rh", "wind", "rs", "n", "pressure", "precip"]].interpolate(limit=5)
X.attrs = site
monthly_sum = lambda s: s.resample("MS").sum(min_count=25)
P = monthly_sum(X.precip)
print(f"{site['name']}: {X.index[0].date()} to {X.index[-1].date()}, mean P {P.resample('YS').sum().mean():.0f} mm/a")

# %% [markdown]
# **The independent check: soil-moisture anomalies.** AMBAV soil moisture (in % of available water)
# is standardised per calendar month, so that it is comparable with the indices (0 = normal for that month).

# %%
sm = ambav[SOIL_MOISTURE].resample("MS").mean()
sm_anomaly = (sm - sm.groupby(sm.index.month).transform("mean")) / sm.groupby(sm.index.month).transform("std")
fig = px.area(sm_anomaly, labels={"value": "standardised anomaly", "index": ""},
              title=f"Soil-moisture anomaly ({SOIL_MOISTURE}, AMBAV)")
fig.update_layout(showlegend=False)
fig.show()

# %% [markdown]
# ## 3 Step 1: PET from the methods
#
# The ensemble below enters all indices. Its spread and its **trend** are what Sheffield et al.
# worried about: a PET that rises faster makes the index drier over time.

# %%
pet_daily = pd.DataFrame({m: et.PET(m).predict(X) for m in PET_METHODS}, index=X.index)
pet = pet_daily.resample("MS").sum(min_count=25)
annual = pet.resample("YS").sum()
trend = annual.apply(lambda s: np.polyfit(s.index.year, s.values, 1)[0] * 10)
summary = pd.DataFrame({"mean PET [mm/a]": annual.mean(), "trend [mm/decade]": trend,
                        "family": et.registry.query().family.reindex(PET_METHODS)})
fig = px.bar(summary.reset_index(names="method"), x="method", y="trend [mm/decade]", color="family",
             hover_data=["mean PET [mm/a]"], title=f"Trend of annual PET {PERIOD[0][:4]}–{PERIOD[1][:4]}")
fig.show()
summary.round(0)

# %% [markdown]
# ## 4 SPEI with every PET
#
# SPEI standardises the accumulated climatic water balance P − PET (Vicente-Serrano et al. 2010).

# %%
spei = pd.DataFrame({m: et.indices.compute_spei(P, pet[m], scale=SPEI_SCALE) for m in PET_METHODS})
spi = et.indices.compute_spi(P, scale=SPEI_SCALE)

fig = go.Figure()
fig.add_scatter(x=spei.index, y=spei.max(axis=1), line=dict(width=0), showlegend=False, hoverinfo="skip")
fig.add_scatter(x=spei.index, y=spei.min(axis=1), fill="tonexty", fillcolor="rgba(37,125,224,0.25)",
                line=dict(width=0), name="range of all PET methods")
for m, c in [("pm_fao56", COLORS[0]), ("thornthwaite", COLORS[1])]:
    fig.add_scatter(x=spei.index, y=spei[m], name=f"SPEI-{SPEI_SCALE}, {m}", line=dict(color=c, width=1.5))
fig.add_scatter(x=spi.index, y=spi, name=f"SPI-{SPEI_SCALE} (no ET)", line=dict(color="black", width=1, dash="dot"))
fig.add_vrect(x0=DROUGHT[0], x1=DROUGHT[1], fillcolor="grey", opacity=0.12, line_width=0)
fig.update_layout(title=f"SPEI-{SPEI_SCALE}: the band is the PET-method uncertainty", yaxis_title="index")
fig.show()

# %% [markdown]
# ## 5 scPDSI with every PET and every AWC
#
# The self-calibrating Palmer index (Wells et al. 2004) runs a monthly two-layer soil bucket of
# capacity AWC. PET is the demand on that bucket. Palmer (1965) used Thornthwaite.

# %%
scpdsi = {(m, awc): et.indices.compute_scpdsi(P, pet[m], awc_mm=awc)["scpdsi"]
          for m in PET_METHODS for awc in AWC_VALUES}
scpdsi = pd.DataFrame(scpdsi)
scpdsi.columns.names = ["pet", "awc"]

r_sm = scpdsi.apply(lambda s: s.corr(sm_anomaly)).unstack("awc")
fig = px.imshow(r_sm.round(2), text_auto=True, color_continuous_scale="Blues", aspect="auto",
                labels={"x": "AWC [mm]", "y": "PET method", "color": "r"},
                title="scPDSI vs soil-moisture anomaly: correlation for every PET × AWC")
fig.show()

# %% [markdown]
# **What to look for:** does the PET method or the AWC matter more? A row that stays dark across
# all AWC means a robust PET choice; a strong left-right gradient means the soil parameter dominates.
#
# ## 6 Inside scPDSI: its water balance and its actual ET
#
# `et.indices.palmer_water_balance` returns the bucket that scPDSI runs internally. Two checks
# against independent data:
# 1. **Palmer's actual ET** against AMBAV actual ET and our own AET models,
# 2. **Palmer's soil storage** against AMBAV soil moisture.

# %%
palmer = {m: et.indices.palmer_water_balance(P, pet[m], awc_mm=AWC) for m in PET_METHODS}

aet_ref = ambav[REFERENCE_AET].resample("MS").sum()
Xm = X.resample("MS").mean()
Xm.attrs = site
days = lambda s: s * s.index.days_in_month
bucket = et.Pipeline(et.PET("pm_fao56"), et.AET("lascam")).fit(X.loc[:"2010"], ambav[REFERENCE_AET].loc[:"2010"])
our_aet = pd.DataFrame({
    "szilagyi (CR)": days(pd.Series(et.AET("szilagyi").predict(Xm), index=Xm.index)).fillna(0),
    "morton_crae (CR)": days(pd.Series(et.AET("morton_crae").predict(Xm), index=Xm.index)),
    "lascam bucket (calibrated to 1991-2010)": pd.Series(bucket.predict(X), index=X.index).resample("MS").sum(),
})

checks = pd.DataFrame({
    m: {"PET [mm/a]": pet[m].resample("YS").sum().mean(),
        "Palmer AET [mm/a]": w.aet.resample("YS").sum().mean(),
        "r(Palmer AET, AMBAV AET), monthly": w.aet.corr(aet_ref),
        "r(Palmer storage, AMBAV soil moisture)": w.storage.corr(sm),
        "r(scPDSI, soil-moisture anomaly)": scpdsi[(m, AWC)].corr(sm_anomaly)}
    for m, w in palmer.items()}).T
checks.loc["AMBAV (reference)", "Palmer AET [mm/a]"] = aet_ref.resample("YS").sum().mean()
for name, s in our_aet.items():
    checks.loc[name, "Palmer AET [mm/a]"] = s.resample("YS").sum().mean()
    checks.loc[name, "r(Palmer AET, AMBAV AET), monthly"] = s.corr(aet_ref)
checks.round(2)

# %% [markdown]
# Rows above the line are scPDSI with different PET; the last rows are independent AET models in
# the same columns, for comparison (their "Palmer AET" column holds their own AET).

# %%
seasonal = pd.DataFrame({f"Palmer ({m})": w.aet for m, w in palmer.items() if m in ("pm_fao56", "thornthwaite", "hargreaves")})
seasonal = seasonal.join(our_aet).assign(**{"AMBAV": aet_ref})
seasonal = seasonal.groupby(seasonal.index.month).mean()
fig = px.line(seasonal, markers=True, labels={"value": "AET [mm/month]", "index": "month", "variable": ""},
              title="Actual ET inside scPDSI vs AET models: mean seasonal cycle")
fig.show()

# %%
w = palmer["pm_fao56"]
fig = go.Figure()
fig.add_scatter(x=w.index, y=w.storage / AWC, name=f"Palmer storage / AWC (PET = pm_fao56, AWC = {AWC} mm)")
fig.add_scatter(x=sm.index, y=sm / sm.max(), name=f"AMBAV {SOIL_MOISTURE} (scaled to its maximum)")
fig.add_vrect(x0=DROUGHT[0], x1=DROUGHT[1], fillcolor="grey", opacity=0.12, line_width=0)
fig.update_layout(title="The soil water inside scPDSI vs a soil-water model", yaxis_title="relative wetness [-]")
fig.show()

# %% [markdown]
# **What to look for**
# - Palmer's bucket evaporates the surface inch at the potential rate. With a high PET it gives
#   too much summer AET and empties too fast; with a low PET the bucket barely dries.
# - The PET that makes Palmer's AET closest to AMBAV and to the independent AET models is the
#   most defensible input for scPDSI at this site, whatever its own name.
# - If *all* PET methods give a Palmer AET well above the AET models, the bucket itself is the
#   problem (too little runoff and deep drainage in a humid climate), not the PET.
#
# ## 7 ESI from our AET models
#
# The Evaporative Stress Index (Anderson et al. 2011) is the standardised anomaly of AET/PET.
# AET from different models gives different stress signals.

# %%
pet_fao_m = pet["pm_fao56"]
esi = pd.DataFrame({name: et.indices.esi(s, pet_fao_m, scale=1) for name, s in our_aet.items()})
esi["AMBAV AET / AMBAV PET"] = et.indices.esi(aet_ref, ambav["pet_fao"].resample("MS").sum(), scale=1)
fig = px.line(esi.loc["2015":], labels={"value": "ESI", "index": "", "variable": "AET from"},
              title="ESI-1 with AET from different models")
fig.add_vrect(x0=DROUGHT[0], x1=DROUGHT[1], fillcolor="grey", opacity=0.12, line_width=0)
fig.show()

# %% [markdown]
# ## 8 Synthesis: which index variant tracks the soil?
#
# Every variant on two criteria: correlation with the soil-moisture anomaly (x) and the minimum
# during the drought event (y, more negative = more severe). Colour = index; the labels name the
# PET (SPEI, scPDSI) or AET model (ESI). The indices have different scales (scPDSI reaches −5,
# SPEI about −3), so compare severities only *within* one index.

# %%
def row(kind, name, s):
    s = pd.Series(np.asarray(s, float), index=s.index)
    return dict(index=kind, variant=name, r=s.corr(sm_anomaly), drought_min=s.loc[DROUGHT[0]:DROUGHT[1]].min())

rows = [row(f"SPEI-{SPEI_SCALE}", m, spei[m]) for m in PET_METHODS]
rows += [row("scPDSI", m, scpdsi[(m, AWC)]) for m in PET_METHODS]
rows += [row(f"SPI-{SPEI_SCALE}", "precipitation only", spi)]
rows += [row("ESI-1", n, esi[n]) for n in esi]
synth = pd.DataFrame(rows)
fig = px.scatter(synth, x="r", y="drought_min", color="index", text="variant", hover_name="variant",
                 labels={"r": "correlation with soil-moisture anomaly", "drought_min": f"minimum {DROUGHT[0][:7]} … {DROUGHT[1][:7]}"},
                 title="Index variants: agreement with the soil vs. drought severity", height=600)
fig.update_traces(marker_size=10, textposition="top center", textfont_size=9)
fig.show()
synth.sort_values("r", ascending=False).round(2)

# %% [markdown]
# **A circularity to keep in mind:** the `lascam` bucket was calibrated to AMBAV actual ET, and
# the check here is AMBAV soil moisture, i.e. the *same* model. Its high correlation is partly built
# in. Only the CR models and the uncalibrated indices are independent of AMBAV.
#
# **Reading the synthesis**
# - Variants on the right track the soil best. Is that the same PET for SPEI and for scPDSI?
# - The vertical spread within one index is the uncertainty of "how severe was 2018–2020" that
#   comes only from the ET model.
# - Temperature-based PET (Thornthwaite, Hargreaves, Oudin) often shows the strongest drying,
#   the effect discussed by Sheffield et al. (2012).
#
# ## Try it yourself
# 1. Set `SPEI_SCALE = 6` or `12`. Which scale correlates best with soil moisture?
# 2. Use `SOIL_MOISTURE = "sm_grass_sand"` and `AWC_VALUES = [30, 60, 90]`. Does the best AWC follow the soil?
# 3. Add `"romanenko"` and `"abtew"` to `PET_METHODS`, or calibrated versions (`et.PET(m).fit(...)`, notebook 05).
#    Does calibrating PET to FAO-56 make the indices agree?
# 4. Replace the AMBAV check by ICOS soil water content (notebook 11, section 13) for a forest.
