# %% [markdown]
# # 11 ETkit at a DWD station: all methods, evaluation at two scales, driver importance
#
# **What this notebook does**
# 1. downloads daily weather of a German (DWD) station and DWD's AMBAV model output as a reference,
# 2. runs every ETkit method family: PET, actual ET (complementary relationship, Budyko, bucket
#    models), partitioning, drought indices,
# 3. evaluates PET and actual ET **at two scales, daily and annual, first separately and then together**,
# 4. asks which weather drivers the methods respond to,
# 5. (optional) evaluates actual ET against eddy-covariance data at ICOS DE-Tha (Tharandt).
#
# **How to use it**
# - All decisions sit in **section 1, "Your choices"**. Change them there, then *Run All*.
# - Every section starts with *why* and ends with *what to look for*. Read those first.
# - Figures are interactive: hover for values, click legend entries to hide them, drag to zoom,
#   double-click to reset.
# - Section 12 has an interactive explorer (needs a live Jupyter kernel).
# - Runtime: about 2–3 minutes; downloading the DWD data takes the first ~20 s.
#
# **About the reference.** AMBAV is DWD's agrometeorological water-balance *model*, not a
# measurement. Comparing with it tests how close a method comes to an established operational
# model; it is not a validation against reality. Section 11 does that with eddy-covariance data.

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices

# %%
# --- site and period -------------------------------------------------------------------
STATION = "Chemnitz"                 # any DWD station with daily "kl" data, e.g. "Dresden-Klotzsche", "Görlitz"
PERIOD = ("2015-01-01", "2025-12-31")  # AMBAV reference data end on 2025-12-31
INDEX_START = "1991-01-01"           # drought indices are standardised over this longer record

# --- references (AMBAV columns, see et.forcing.dwd.ambav) -------------------------------
REFERENCE_PET = "pet_fao"            # DWD's FAO-56 grass reference ET
REFERENCE_AET = "aet_grass_loam"     # also: aet_grass_sand, aet_wheat_loam, aet_maize_loam, ...

# --- calibration: fit on these years, test on the others --------------------------------
CALIBRATION_YEARS = ("2015", "2020")
TEST_YEARS = ("2021", "2025")

# --- methods ----------------------------------------------------------------------------
PET_METHODS = "all"                  # "all" or a list, e.g. ["pm_fao56", "makkink", "hargreaves"]
BUCKET_METHODS = ["hbv", "vic", "gr4j", "lascam", "xinanjiang", "ihm"]   # MARRMoT stress functions, see et.aet.bucket.catalogue()
CR_METHODS = ["szilagyi", "szilagyi_jozsa", "brutsaert_stricker", "granger_gray", "morton_crae"]   # monthly methods
BUCKET_PET = "pm_fao56"              # the PET that drives the bucket models

# --- driver importance (sections 11 and 13) -----------------------------------------------
DRIVERS = ["tmean", "rs", "ea", "wind", "precip"]   # ea = vapour pressure: humidity independent of temperature
INTERACTION_MODELS = ["pm_fao56", "priestley_taylor", "hargreaves", "lascam"]   # pairwise interactions for these

# %% [markdown]
# ## 2 Data
#
# ### 2.1 Download
#
# `et.forcing.dwd.daily` returns the standard ETkit columns (temperatures, humidity, wind at 2 m,
# radiation, sunshine, pressure, precipitation) and the site data in `.attrs`.

# %%
full = et.forcing.dwd.daily(STATION, start=INDEX_START, end=PERIOD[1])
ref_full = et.forcing.dwd.ambav(STATION, start=INDEX_START, end=PERIOD[1])
site = full.attrs
print(f"{site['name']} (DWD {site['station_id']}): {site['lat_deg']:.2f} °N, {site['lon']:.2f} °E, {site['elevation']:.0f} m")

# %% [markdown]
# ### 2.2 Data quality and gap filling
#
# Methods need complete inputs. We fill
# - global radiation `rs` from sunshine duration `n` (Ångström, FAO-56 eq. 35) where it is missing,
# - pressure from the elevation,
# - gaps of up to 5 days by linear interpolation.

# %%
COLS = ["tmean", "tmax", "tmin", "rh", "wind", "rs", "n", "pressure", "precip"]
coverage = full.loc[PERIOD[0]:PERIOD[1], COLS].notna().mean().mul(100).round(1)
full["rs"] = full.rs.fillna(et.calc_rad_sol_in(full.n, site["lat"]))
full["pressure"] = full.pressure.fillna(et.calc_press(site["elevation"]))
data = full[COLS].interpolate(limit=5)
data.attrs = site
X = data.loc[PERIOD[0]:PERIOD[1]].copy()
X.attrs = site
ref = ref_full.loc[PERIOD[0]:PERIOD[1]]
pd.DataFrame({"before filling": coverage, "after filling": X.notna().mean().mul(100).round(1)}).T

# %%
monthly_forcing = X.resample("MS").mean()
fig = px.line(monthly_forcing.drop(columns=["tmax", "tmin", "n"]), facet_row="variable", height=750,
              labels={"value": "", "index": ""}, title=f"Monthly mean forcing at {site['name']}")
fig.update_yaxes(matches=None)
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.update_layout(showlegend=False)
fig.show()

# %% [markdown]
# ## 3 The methods and their genealogy
#
# The registry knows every method's family, year, parents and inputs. The graph shows how methods
# derive from each other (arrows parent → child).

# %%
reg = et.registry.query()
reg.groupby(["kind", "family"]).size().rename("methods").to_frame().T

# %%
g = reg[(reg.family != "bucket") & (reg.kind != "index")].copy()
families = list(dict.fromkeys(g.sort_values("year").family))
g["y"] = [families.index(f) for f in g.family]
g["y"] += g.groupby("family").cumcount().mod(3).sub(1).mul(0.28)     # spread names within a family
edges_x, edges_y = [], []
for parent, child in et.registry.genealogy().itertuples(index=False):
    if parent in g.index and child in g.index:
        edges_x += [g.year[parent], g.year[child], None]
        edges_y += [g.y[parent], g.y[child], None]
fig = go.Figure(go.Scatter(x=edges_x, y=edges_y, mode="lines", line=dict(color="#bbbbbb", width=1),
                           hoverinfo="skip", showlegend=False))
for kind, sub in g.groupby("kind"):
    fig.add_scatter(x=sub.year, y=sub.y, mode="markers+text", text=sub.index, textposition="top center",
                    textfont_size=9, marker=dict(size=10, line=dict(color="white", width=2)), name=kind,
                    customdata=sub[["family"]], hovertemplate="%{text}<br>%{customdata[0]}, %{x}")
fig.update_layout(height=600, title="Method genealogy (bucket models and drought indices omitted)",
                  yaxis=dict(tickvals=list(range(len(families))), ticktext=families), xaxis_title="year")
fig.show()

# %% [markdown]
# ## 4 Potential ET: all methods
#
# All PET methods whose inputs are available at this station:

# %%
available = et.registry.query(kind="PET", needs=set(X.columns) | set(X.attrs)).index
pet_names = list(available) if PET_METHODS == "all" else PET_METHODS
pet_names = [m for m in pet_names if m not in ("mcnaughton_black", "morton_crwe", "penman_open_water")]  # forest / water
pet = pd.DataFrame({m: et.PET(m).predict(X) for m in pet_names}, index=X.index)
print(len(pet_names), "methods:", ", ".join(pet_names))

# %%
annual_pet = pet.resample("YS").sum(min_count=360).mean().sort_values()
annual_ref = ref[REFERENCE_PET].resample("YS").sum().mean()
bar = pd.DataFrame({"PET": annual_pet, "family": reg.family.reindex(annual_pet.index)}).reset_index(names="method")
fig = px.bar(bar, x="PET", y="method", color="family", orientation="h", height=650,
             labels={"PET": "mean annual PET [mm/a]"}, title=f"Annual PET {PERIOD[0][:4]}–{PERIOD[1][:4]}")
fig.add_vline(x=annual_ref, line_dash="dash", annotation_text=f"DWD {REFERENCE_PET}")
fig.update_layout(yaxis=dict(categoryorder="total ascending"))
fig.show()

# %%
season = pet.groupby(pet.index.month).mean()
season_long = season.reset_index(names="month").melt(id_vars="month", var_name="method", value_name="PET")
season_long["family"] = reg.family.reindex(season_long.method).values
fig = px.line(season_long, x="month", y="PET", color="method", facet_col="family", facet_col_wrap=3,
              labels={"PET": "mean PET [mm/d]"}, height=500, title="Seasonal cycle by family")
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()

# %% [markdown]
# **What to look for:** a spread of several hundred mm/a between methods at the *same* station.
# Temperature- and humidity-only methods scatter most: they were calibrated in other climates.
#
# ## 5 Actual ET
#
# Three families, at their own natural time scale:
# - **complementary relationship (CR):** monthly means (Szilagyi 2021); Morton's CRAE too,
# - **Budyko curves:** long-term means only,
# - **bucket models:** daily soil-water balance, `PET → et.Pipeline → AET`. The 23 MARRMoT stress
#   functions carry the names of the models they come from (Knoben et al. 2019; Burns et al. 2026):

# %%
et.aet.bucket.catalogue().drop(columns="description")

# %%
Xm = X.resample("MS").mean()
Xm.attrs = site
days = lambda s: s.mul(s.index.days_in_month, axis=0)   # mm/d -> mm/month (Series or DataFrame)

cr_monthly = pd.DataFrame({m: days(pd.Series(et.AET(m).predict(Xm), index=Xm.index)) for m in CR_METHODS})
buckets = pd.DataFrame({m: et.Pipeline(et.PET(BUCKET_PET), et.AET(m)).predict(X) for m in BUCKET_METHODS}, index=X.index)
P = X.precip.resample("YS").sum().mean()
E0 = pet[BUCKET_PET].resample("YS").sum().mean()
budyko = pd.Series({m: et.registry.get(m).func(P, E0) for m in et.registry.query(family="budyko").index})

aet_annual = pd.concat([cr_monthly.resample("YS").sum(min_count=12).mean().rename(lambda m: f"{m} (CR, monthly)"),
                        budyko.rename(lambda m: f"{m} (Budyko)"),
                        buckets.resample("YS").sum(min_count=360).mean().rename(lambda m: f"{m} (bucket, default)")])
aet_ref = ref[REFERENCE_AET].resample("YS").sum().mean()
print(f"P = {P:.0f} mm/a, {BUCKET_PET} = {E0:.0f} mm/a, aridity index PET/P = {E0 / P:.2f}, AMBAV {REFERENCE_AET} = {aet_ref:.0f} mm/a")
fig = px.bar(aet_annual.sort_values(), orientation="h", height=550, labels={"value": "mean annual AET [mm/a]", "index": ""},
             title="Actual ET: three families")
fig.add_vline(x=aet_ref, line_dash="dash", annotation_text=f"AMBAV {REFERENCE_AET}")
fig.update_layout(showlegend=False)
fig.show()

# %% [markdown]
# **Reading the CR results**
# - *Szilagyi* is low mainly in winter: when monthly net radiation is ≈ 0 an energy-based CR gives
#   almost no ET, while real winter ET (≈ 30 mm in Dec–Feb here) is driven by advected energy.
# - *Morton's CRAE* uses its own radiation and albedo scheme from sunshine duration, which its
#   constants were calibrated with. ETkit does not feed measured radiation into it unless you ask
#   (`rs_measured=`); doing so raises CRAE by about 11 % here. CR methods react to dry *air*: in dry
#   years (2018–2019) they drop more than a soil-water model, a different, not necessarily wrong, signal.
#
# ## 6 Partitioning: soil evaporation, transpiration, interception, sublimation
#
# Illustrative settings for grass (dual Kc, Shuttleworth-Wallace), bare soil (Ritchie, Black,
# Boesten-Stroosnijder), a spruce stand (Gash) and frost days (Kuzmin). Change them in the cell.

# %%
eto = pet["pm_fao56"]
ea = et.calc_ea(tmean=X.tmean, rh=X.rh)
rhmin = (100 * ea / et.calc_e0(X.tmax)).clip(5, 100)
dual = et.partition.fao56_dual_kc(eto, X.precip, kcb=0.9, wind=X.wind, rhmin=rhmin, h=0.1, fc=0.8, zr=0.4)
lai = 2.5 - 1.5 * np.cos(2 * np.pi * (X.index.dayofyear - 15) / 365)          # grass LAI over the year
rn = et.calc_rad_net(X.tmean, rs=X.rs, lat=site["lat"], tmax=X.tmax, tmin=X.tmin, rh=X.rh, elevation=site["elevation"])
sw = et.partition.shuttleworth_wallace(X.tmean, rn, ea, X.wind, lai, elevation=site["elevation"], croph=0.3)
soil = pd.DataFrame({f.__name__: f(eto, X.precip) for f in
                     (et.partition.ritchie, et.partition.black, et.partition.boesten_stroosnijder)})
interception = et.partition.gash(X.precip, s=2.0, c=0.9, er=0.15)
sublimation = et.partition.kuzmin(X.tmean, X.wind, ea).where(X.tmean < 0, 0)
yr = lambda s: s.resample("YS").sum(min_count=300).mean()
pd.Series({"dual Kc: soil E": yr(dual.E), "dual Kc: T": yr(dual["T"]), "Shuttleworth-Wallace: soil E": yr(sw.E),
           "Shuttleworth-Wallace: T": yr(sw["T"]), **{f"bare soil ({k})": yr(v) for k, v in soil.items()},
           "interception, spruce (Gash)": yr(interception), "sublimation, frost days (Kuzmin)": yr(sublimation)}
          ).round(0).rename("mm/a").to_frame().T

# %%
parts = pd.concat({"FAO-56 dual Kc": dual[["T", "E"]], "Shuttleworth-Wallace": sw[["T", "E"]]}, names=["model", "date"])
parts = parts.groupby([parts.index.get_level_values(0), parts.index.get_level_values(1).month]).mean()
parts.index.names = ["model", "month"]
fig = px.bar(parts.reset_index().melt(id_vars=["model", "month"], var_name="flux", value_name="mm/d"),
             x="month", y="mm/d", color="flux", facet_col="model", title="Mean seasonal E and T (grass)",
             color_discrete_map={"T": COLORS[5], "E": COLORS[3]})
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()

# %% [markdown]
# Caveats: Shuttleworth-Wallace runs here without soil-water limitation (close to potential T),
# and Gash with one storm per rain day overestimates interception on drizzle days.
#
# ## 7 Drought indices
#
# Monthly indices, standardised over the long record (`INDEX_START` …), shown for `PERIOD`.
# Negative = dry, except EDDI (positive = high evaporative demand; plotted with flipped sign).
# How much these indices depend on the ET model inside them is the topic of **notebook 12**.

# %%
eto_long = et.forcing.call(et.pm_fao56, data)
indices = pd.DataFrame({
    "SPI-3": et.indices.compute_spi(data.precip, scale=3),
    "SPEI-3": et.indices.compute_spei(data.precip, eto_long, scale=3),
    "scPDSI": et.indices.compute_scpdsi(data.precip, eto_long, awc_mm=150)["scpdsi"],
    "RDI-3": et.indices.rdi(data.precip, eto_long, scale=3),
    "EDDI-1 (sign flipped)": -et.indices.eddi(eto_long, scale=1),
    "ESI-1": et.indices.esi(ref_full[REFERENCE_AET], ref_full[REFERENCE_PET], scale=1),
}).loc[PERIOD[0]:PERIOD[1]]
long = indices.reset_index(names="month").melt(id_vars="month", var_name="index", value_name="value")
long["state"] = np.where(long.value < 0, "dry", "wet")
fig = px.bar(long, x="month", y="value", color="state", facet_row="index", height=850,
             color_discrete_map={"dry": COLORS[7], "wet": COLORS[0]}, title="Drought indices")
fig.update_yaxes(matches=None)
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()
indices.corr().round(2)

# %% [markdown]
# ## 8 Evaluation, level 1: **daily**
#
# The daily scale tests the *dynamics*: does a method follow the weather from day to day?
# Metrics: Kling-Gupta efficiency KGE (1 = perfect; combines correlation r, variability and bias),
# r and RMSE.
#
# Each method is evaluated twice: with its published coefficients over the whole period, and after
# calibrating its free coefficients on `CALIBRATION_YEARS` (scored on `TEST_YEARS` only).
#
# The CR methods are **monthly** methods (Morton 1983; Szilagyi 2021). Running them on daily data
# would be a misuse, so their level 1 is their finest valid scale: monthly means.

# %%
test = slice(*TEST_YEARS)
cal = slice(*CALIBRATION_YEARS)

def make(name):
    """A fresh estimator: buckets get their PET through a pipeline."""
    return et.Pipeline(et.PET(BUCKET_PET), et.AET(name)) if name in BUCKET_METHODS else (
        et.PET(name) if et.registry.get(name).kind == "PET" else et.AET(name))

def simulate(names, X, y):
    """Daily simulations: default over the whole period, calibrated (fit on cal) for all days."""
    sims = {}
    for n in names:
        sims[(n, "default")] = pd.Series(make(n).predict(X), index=X.index)
        sims[(n, "calibrated")] = pd.Series(make(n).fit(X.loc[cal], y.loc[cal]).predict(X), index=X.index)
    return pd.DataFrame(sims)

ref_aet_monthly = ref[REFERENCE_AET].resample("MS").mean()
sim_pet = simulate(pet_names, X, ref[REFERENCE_PET])
sim_aet = simulate(BUCKET_METHODS, X, ref[REFERENCE_AET])
sim_cr = simulate(CR_METHODS, Xm, ref_aet_monthly)          # monthly methods on monthly means [mm/d]

def daily_scores(sims, y):
    out = {}
    for (n, version), s in sims.items():
        period = slice(None) if version == "default" else test
        out[(n, version)] = et.inspection.metrics(s.loc[period], y.loc[period])[["KGE", "r", "RMSE"]]
    return pd.DataFrame(out).T

daily_pet = daily_scores(sim_pet, ref[REFERENCE_PET])
daily_aet = pd.concat([daily_scores(sim_aet, ref[REFERENCE_AET]),
                       daily_scores(sim_cr, ref_aet_monthly)])            # CR: monthly scale
daily_pet.xs("default", level=1).sort_values("KGE", ascending=False).round(2).T

# %%
d = pd.concat({"PET": daily_pet, "AET": daily_aet}, names=["what", "method", "version"]).reset_index()
fig = px.bar(d, x="method", y="KGE", color="version", barmode="group", facet_row="what", height=650,
             title="Level 1: daily KGE (CR methods: monthly; default: whole period; calibrated: test years)")
fig.update_xaxes(matches=None, showticklabels=True)
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()

# %% [markdown]
# **What to look for:** a high daily r means the method has the right *drivers*; calibration can
# fix a bias but hardly changes r.
#
# ## 9 Evaluation, level 2: **annual**
#
# The annual scale tests the *water balance*: does a method give the right annual total, and does
# it rank wet and dry years correctly? Daily errors can cancel within a year, or add up.
# Metrics on the annual sums: percent bias, interannual correlation r, and KGE.
#
# Note: the CR methods are undefined on days with net radiation ≈ 0 (winter). For annual sums
# these days count as 0 mm (their true ET is tiny).

# %%
def annual_scores(sims, y):
    ya = y.resample("YS").sum(min_count=360)
    out = {}
    for (n, version), s in sims.items():
        years = slice(None) if version == "default" else test
        sa = s.where(y.notna()).fillna(0).resample("YS").sum().where(ya.notna())   # undefined days count as 0
        out[(n, version)] = et.inspection.metrics(sa.loc[years], ya.loc[years])[["KGE", "r", "pbias"]]
    return pd.DataFrame(out).T

annual_pet_scores = annual_scores(sim_pet, ref[REFERENCE_PET])
annual_aet_scores = annual_scores(sim_aet, ref[REFERENCE_AET])

# CR methods: monthly simulations [mm/d] -> monthly sums -> annual sums
ya = ref[REFERENCE_AET].resample("YS").sum(min_count=360)
for (m, version), s in sim_cr.items():
    years = slice(None) if version == "default" else test
    sa = days(s.fillna(0)).resample("YS").sum()
    annual_aet_scores.loc[(m, version), :] = et.inspection.metrics(sa.loc[years], ya.loc[years])[["KGE", "r", "pbias"]]
cr_years = days(sim_cr.xs("default", axis=1, level=1).fillna(0)).resample("YS").sum()
annual_pet_scores.xs("default", level=1).sort_values("pbias").round(2).T

# %%
yearly = pd.concat({"AMBAV (reference)": ya,
                    "lascam bucket (calibrated)": sim_aet[("lascam", "calibrated")].resample("YS").sum(),
                    "szilagyi (calibrated)": days(sim_cr[("szilagyi", "calibrated")].fillna(0)).resample("YS").sum(),
                    "morton_crae": cr_years["morton_crae"]}, axis=1)
fig = px.line(yearly, markers=True, labels={"value": "AET [mm/a]", "index": "", "variable": ""},
              title="Level 2: annual actual ET, year by year")
fig.add_vrect(x0=f"{TEST_YEARS[0]}-01-01", x1=f"{TEST_YEARS[1]}-12-31", fillcolor="grey", opacity=0.1,
              annotation_text="test years", line_width=0)
fig.show()

# %% [markdown]
# **What to look for:** with only ~10 years the annual r is uncertain; the bias is the robust
# annual metric. Methods that exist only at long time scales (Budyko, monthly CR) can be judged
# *only* here.
#
# ## 10 Integration: one picture of both scales
#
# Each point is a method: **x = daily KGE, y = annual KGE**. Arrows run from default to calibrated.
#
# | quadrant | meaning |
# |:--|:--|
# | upper right | good dynamics *and* good water balance |
# | lower right | right day-to-day pattern, wrong totals: fix with calibration (a bias) |
# | upper left | totals right, dynamics wrong: errors cancel over the year (risky for droughts, floods) |
# | lower left | not suitable here |

# %%
def integrate(daily, annual, what):
    both = daily[["KGE"]].join(annual[["KGE", "pbias"]], lsuffix="_daily", rsuffix="_annual").reset_index()
    both.columns = ["method", "version", "KGE daily", "KGE annual", "annual bias [%]"]
    both["what"] = what
    both["family"] = [et.registry.get(m).family for m in both.method]
    return both

integrated = pd.concat([integrate(daily_pet, annual_pet_scores, "PET"), integrate(daily_aet, annual_aet_scores, "AET")])
integrated["combined score"] = integrated[["KGE daily", "KGE annual"]].mean(axis=1)

fig = px.scatter(integrated.dropna(subset=["KGE daily"]), x="KGE daily", y="KGE annual", color="family",
                 symbol="version", facet_col="what", hover_name="method",
                 hover_data={"annual bias [%]": ":.1f", "combined score": ":.2f"}, height=550,
                 title="Integration: daily vs annual skill (arrows: default → calibrated)")
for i, what in enumerate(["PET", "AET"], start=1):
    sub = integrated[integrated.what == what].pivot(index="method", columns="version", values=["KGE daily", "KGE annual"]).dropna()
    for m, r in sub.iterrows():
        fig.add_annotation(x=r[("KGE daily", "calibrated")], y=r[("KGE annual", "calibrated")],
                           ax=r[("KGE daily", "default")], ay=r[("KGE annual", "default")],
                           axref=f"x{'' if i == 1 else i}", ayref=f"y{'' if i == 1 else i}",
                           xref=f"x{'' if i == 1 else i}", yref=f"y{'' if i == 1 else i}",
                           showarrow=True, arrowhead=2, arrowcolor="#bbbbbb", arrowwidth=1)
fig.add_hline(y=0.5, line_dash="dot", line_color="grey")
fig.add_vline(x=0.5, line_dash="dot", line_color="grey")
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]) if "=" in str(a.text) else None)
fig.show()

# %%
ranking = (integrated[integrated.version == "calibrated"].dropna(subset=["KGE daily", "KGE annual"])
           .sort_values(["what", "combined score"], ascending=[True, False])
           .set_index(["what", "method"])[["KGE daily", "KGE annual", "annual bias [%]", "combined score"]])
ranking.round(2)

# %% [markdown]
# **What to look for**
# - Methods near the diagonal behave the same at both scales.
# - Points far *below* the diagonal (good daily, poor annual) usually carry a bias. Their arrow
#   should point up after calibration.
# - Points far *above* it are suspicious: compensating errors.
# - The combined score (mean of daily and annual KGE, calibrated, test years) is one simple way to
#   rank. Change it, e.g. weight the annual scale higher for water-balance studies.
#
# ## 11 Which drivers matter, at which time scale? (model view)
#
# Two different questions are easily mixed up:
# 1. **Model view:** which input moves a model's output? This depends on the model's equations,
#    e.g. Penman-Monteith reacts to wind because wind is in the formula.
# 2. **Data view:** which variable carries information about the *real* ET? Only measurements can
#    answer that (section 13, eddy covariance).
#
# Both are asked per **time scale**. Every series is split into components that add up to it:
# day-to-day fluctuations (deviation from the monthly mean), the mean seasonal cycle (mean of each
# calendar month), and anomalies (wet or hot months, differences between years):

# %%
Xi = X.copy()
Xi["ea"] = full.ea.loc[X.index].interpolate(limit=5)          # vapour pressure [kPa]
Xi.attrs = site
example = et.inspection.scale_components(pet["pm_fao56"])
fig = px.line(example.loc["2018"], facet_row="variable", height=550, labels={"value": "mm/d", "index": ""},
              title="pm_fao56 PET in 2018, split into time-scale components (they add up to the PET)")
fig.update_yaxes(matches=None)
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()
cascade = pd.DataFrame({name: et.inspection.variance_cascade(s) for name, s in
                        {"PET pm_fao56": pet["pm_fao56"], f"AET AMBAV ({REFERENCE_AET})": ref[REFERENCE_AET],
                         **{f"driver {d}": Xi[d] for d in DRIVERS}}.items()}).T
fig = px.bar(cascade, orientation="h", labels={"value": "share of variance", "index": ""},
             title="Where does the variance sit? (daily data)")
fig.show()

# %% [markdown]
# **Importance by removal.** For each model, driver and time scale we remove that component from the
# driver (e.g. its day-to-day fluctuations, or its seasonal cycle), run the model again and ask which
# share of the output's variance *at that scale* is lost:
#
# S = Var(y − y_without) / Var(y), computed on the same component of the output.
#
# 0 means the driver's variability at this scale does not matter, 1 that it explains all of it
# (values > 1 occur when removing a driver creates new, compensating variability). Dependent
# inputs are kept consistent by `scale_importance` itself (`et.inspection.consistent`): tmax and
# tmin move with tmean, RH follows from ea and T, sunshine follows radiation. All models of the earlier sections take part: PET methods, buckets
# (driven by `BUCKET_PET`) and the monthly CR methods (no day-to-day level).

# %%
base_d, base_m = Xi, Xi.resample("MS").mean()
base_m.attrs = site

def on(base, est):
    """The model as a function of the forcing (scale_importance keeps tmax/tmin, rh and n consistent)."""
    return lambda Xa: est.predict(Xa)

all_models = {**{(m, "PET"): on(base_d, et.PET(m)) for m in pet_names},
              **{(m, "AET bucket"): on(base_d, et.Pipeline(et.PET(BUCKET_PET), et.AET(m))) for m in BUCKET_METHODS},
              **{(m, "AET CR (monthly)"): on(base_m, et.AET(m)) for m in CR_METHODS}}
importance = pd.concat({key: et.inspection.scale_importance(f, base_m if "CR" in key[1] else base_d, DRIVERS,
                                                            windows=() if "CR" in key[1] else ("M",))
                        for key, f in all_models.items()}, names=["model", "kind", "driver"])
imp_long = importance.reset_index().melt(id_vars=["model", "kind", "driver"], var_name="time scale", value_name="S")
imp_long["model"] = imp_long.model + " (" + imp_long.kind + ")"
fig = px.density_heatmap(imp_long, x="driver", y="model", z="S", facet_col="time scale", histfunc="avg",
                         color_continuous_scale="Blues", range_color=(0, 1), height=1000, text_auto=".2f",
                         category_orders={"driver": DRIVERS, "time scale": ["day-to-day", "seasonal cycle", "anomalies"]},
                         title="Model view: share of output variance lost when a driver's component is removed")
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.update_layout(coloraxis_colorbar_title="S")
fig.show()

# %% [markdown]
# **What to look for**
# - Each method responds to what is in its formula: Hargreaves, Oudin, Thornthwaite only to
#   temperature, Makkink and Priestley-Taylor mostly to radiation, the combination methods to
#   temperature, radiation and (less) wind.
# - The buckets add **precipitation**, and only at the slow scales (anomalies): soil water integrates rain.
# - The CR methods react strongly to humidity: moist air signals a wet landscape.
# - Temperature dominates many rows at every scale. Section 13 asks whether real ET agrees.
#
# **Interactions.** Removing two drivers together: I = S(both) − S(first) − S(second).
# I < 0: the pair is redundant (they act through the same mechanism, e.g. T and ea through the
# vapour pressure deficit); I > 0: synergy (the effect of one depends on the other).

# %%
inter = {}
for m in INTERACTION_MODELS:
    key = next(k for k in all_models if k[0] == m)
    _, inter[m] = et.inspection.scale_importance(all_models[key], base_d, DRIVERS, interactions=True)
scales = ["day-to-day", "seasonal cycle"]
arr = np.stack([[inter[m][c].values for c in scales] for m in INTERACTION_MODELS])     # model, scale, d, d
fig = px.imshow(arr.reshape(-1, len(DRIVERS), len(DRIVERS)), facet_col=0, facet_col_wrap=len(scales),
                x=DRIVERS, y=DRIVERS, color_continuous_scale="RdBu", zmin=-1, zmax=1, text_auto=".2f",
                height=320 * len(INTERACTION_MODELS), title="Pairwise interaction I (blue: synergy, red: redundancy)")
labels = [f"{m}, {c}" for m in INTERACTION_MODELS for c in scales]
fig.for_each_annotation(lambda a: a.update(text=labels[int(a.text.split("=")[1])]))
fig.show()

# %% [markdown]
# **What to look for:** temperature and vapour pressure are strongly redundant in Penman-Monteith
# and the bucket: removing either one already destroys the vapour pressure deficit. Radiation and
# temperature are synergistic: warm *and* sunny days evaporate more than the sum of both effects.

# %% [markdown]
# ## 12 Explorer: one method, any scale (live kernel)
#
# Pick a method and a time scale; the plot compares it with the AMBAV reference.

# %%
import ipywidgets as widgets

def explore(method, scale, version):
    if method in pet_names:
        sims, y = sim_pet, ref[REFERENCE_PET]
    elif method in CR_METHODS:            # monthly method: monthly series in mm/d -> back to mm per month below
        sims, y = sim_cr, ref_aet_monthly
        if scale == "daily":
            scale = "monthly"
    else:
        sims, y = sim_aet, ref[REFERENCE_AET]
    s = sims[(method, version)]
    rule = {"daily": None, "monthly": "MS", "annual": "YS"}[scale]
    both = pd.DataFrame({"reference (AMBAV)": y, method: s})
    if method in CR_METHODS:
        both = days(both)                  # mm/d monthly means -> mm per month
        rule = "YS" if scale == "annual" else None
    if rule:
        both = both.resample(rule).sum(min_count=1)
    k = et.inspection.kge(both[method], both["reference (AMBAV)"])
    px.line(both, labels={"value": f"ET [mm per {scale[:-2] if scale != 'daily' else 'day'}]", "index": ""},
            title=f"{method} ({version}) vs reference, {scale}: KGE = {k:.2f}").show()

widgets.interact(explore, method=widgets.Dropdown(options=pet_names + BUCKET_METHODS + CR_METHODS, value="makkink"),
                 scale=widgets.ToggleButtons(options=["daily", "monthly", "annual"], value="monthly"),
                 version=widgets.ToggleButtons(options=["default", "calibrated"]));

# %% [markdown]
# ## 13 Eddy covariance: ICOS DE-Tha (Tharandt), optional
#
# AMBAV is a model; eddy covariance measures ET. ICOS DE-Tha is a spruce forest about 25 km SW of
# Dresden (50.96° N, 13.57° E, 388 m). Download the two ICOS ETC L2 interim zips into `docs/examples/data/` and run `src/icos_zip_to_parquet.py`:
# - `ICOSETC_DE-Tha_FLUXES_INTERIM_L2.parquet`
# - `ICOSETC_DE-Tha_METEOSENS_INTERIM_L2.parquet`
#
# `et.forcing.icos.etc_l2` builds daily forcing from the tower meteorology. Observed ET comes from
# LE, gap-filled from the mean diurnal course. `et_obs_ebc` also closes the energy balance
# (Bowen ratio kept).
#
# Again two scales: **daily** and **monthly** (5 years are too few for an annual level).
#
# **Data citation (required, CC BY 4.0):** ICOS RI et al. (2026): *Ecosystem final quality (L2)
# product in ETC-Archive and associated formats, INTERIM release 2026-2*. ICOS ERIC, Carbon Portal.
# https://doi.org/10.18160/JX1S-VXZQ

# %%
FLX = DATA / "ICOSETC_DE-Tha_FLUXES_INTERIM_L2.parquet"
MET = DATA / "ICOSETC_DE-Tha_METEOSENS_INTERIM_L2.parquet"
HAVE_ICOS = FLX.exists() and MET.exists()
if HAVE_ICOS:
    tha = et.forcing.icos.etc_l2(FLX, MET, 50.962597, 13.565333, 388.0, wind_height=42.0).loc["2021":"2026-08"]
    # the reader converts the 42 m sonic wind to 2 m (FAO grass profile: only a convention over forest)
    N = et.daylight_hours(tha.index, tha.attrs["lat"])
    ra = et.extraterrestrial_r(tha.index, tha.attrs["lat"])
    tha["n"] = (N * ((tha.rs / ra - 0.25) / 0.5).clip(0, 1)).to_numpy()   # sunshine from SW_IN (for Morton)
    Xt = tha.drop(columns=["et_obs", "et_obs_ebc", "et_cov", "swc"])
    Xt.attrs = tha.attrs
    yt = tha.et_obs_ebc
    print(f"days with observed ET: {yt.notna().sum()}; ET (EBC) {yt.mean() * 365:.0f} mm/a, raw {tha.et_obs.mean() * 365:.0f} mm/a")
else:
    print("ICOS files not found: section 13 is skipped.")

# %%
if HAVE_ICOS:
    tcal, ttest = slice("2021", "2023"), slice("2024", "2026")
    monthly_mean = lambda s, k=15: s.resample("MS").mean().where(s.notna().resample("MS").sum() >= k)
    Xtm = Xt.resample("MS").mean()
    Xtm.attrs = Xt.attrs
    names = ["szilagyi", "morton_crae", "granger_gray", "mcnaughton_black", "lascam"]
    rows = []
    for n in names:
        est = make(n) if n != "mcnaughton_black" else et.PET(n)
        if n in ("lascam", "mcnaughton_black"):              # daily models, aggregated to months
            est.fit(Xt.loc[tcal], yt.loc[tcal])
            d_sim = pd.Series(est.predict(Xt), index=Xt.index)
            m_sim = monthly_mean(d_sim.where(yt.notna()), 1)
        else:                                                # monthly CR methods: no daily level
            est.fit(Xtm.loc[tcal], monthly_mean(yt).loc[tcal])
            m_sim = pd.Series(est.predict(Xtm), index=Xtm.index)
            d_sim = pd.Series(np.nan, index=Xt.index)
        rows.append({"method": n,
                     "KGE daily": et.inspection.kge(d_sim.loc[ttest], yt.loc[ttest]) if d_sim.notna().any() else np.nan,
                     "KGE monthly": et.inspection.kge(m_sim.loc[ttest], monthly_mean(yt).loc[ttest])})
    icos_scores = pd.DataFrame(rows).set_index("method")
    fig = px.bar(icos_scores.reset_index().melt(id_vars="method", var_name="scale", value_name="KGE"),
                 x="method", y="KGE", color="scale", barmode="group",
                 title="DE-Tha, test years 2024–26 (calibrated on 2021–23); monthly CR methods have no daily score")
    fig.show()
    display(icos_scores.round(2))

# %% [markdown]
# ### 13.2 From half-hours to seasons: the scale transition at two towers (data view)
#
# ET happens in the diurnal course: driven by the sun, limited by stomata and soil water. Daily
# sums, weeks, months and seasons are averages of that process. Which drivers still matter after
# averaging? Two ICOS stations, half-hourly, measured:
#
# | station | surface | data product |
# |:--|:--|:--|
# | DE-Tha (Tharandt) | spruce forest, 28 m, tower 42 m | ETC L2 interim (above) |
# | DE-RuS (Selhausen, near Jülich) | crop rotation | FLUXNET HH product: gap-filled, LE_CORR (energy balance closed) |
#
# **Data citations** (ICOS CC BY 4.0 licence; cite when you use the data):
# - Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026).
#   ETC L2 Fluxes / ETC L2 Meteosens from Tharandt, 2019-12-31–2026-08-31, ICOS RI,
#   https://hdl.handle.net/11676/F22igefE9VGd6NvMWEEUpbUS and https://hdl.handle.net/11676/T6BDB6vk1ebUqqW-LmokEqgD
#   (ETC L2 INTERIM release 2026-2, https://doi.org/10.18160/JX1S-VXZQ)
# - Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., Kummer, S.,
#   Mattes, J. (2026). ETC L2 Fluxnet (half-hourly) from Selhausen Juelich, 2018-12-31–2026-08-31, ICOS RI,
#   https://hdl.handle.net/11676/Lq3pJflCf5HZs-gm-b-W03q9

# %%
RUS = DATA / "ICOSETC_DE-RuS_FLUXNET_FLUXMET_HH_2019-2026_v1.3_r1.parquet"
TOWER_DRIVERS = DRIVERS + ["swc"]                 # the towers also measure soil water content
towers = {}
if HAVE_ICOS:
    hh = et.forcing.icos.etc_l2_hh(FLX, MET, 50.962597, 13.565333, 388.0, wind_height=42.0).loc["2021":"2026-08"]
    hh["et"] = hh.et_obs * tha.ebc_ratio.reindex(hh.index, method="ffill")   # daily closure ratio, Bowen ratio kept
    towers["DE-Tha (spruce)"] = hh
if RUS.exists():
    hh = et.forcing.icos.fluxnet_hh(RUS, 50.865906, 6.4471445, 106.0).loc["2019":"2026-08"]
    hh["et"] = hh.et_obs_ebc
    towers["DE-RuS (crop)"] = hh
for name, hh in towers.items():
    hh["swc"] = hh.filter(like="swc_level").iloc[:, :4].mean(axis=1)            # upper four levels
    hh["ea"] = et.calc_e0(hh.tmean) * hh.rh / 100
    print(f"{name}: {hh.index[0].date()} to {hh.index[-1].date()}, half-hours with ET: {hh.et.notna().sum()}")

# %% [markdown]
# **1. Where does the variance sit?** Same decomposition as in section 11, with one more component:
# "diurnal" (deviation from the daily mean). Each step is an average over a calendar block, the
# same operation that turns half-hours into daily sums and days into monthly sums.

# %%
casc = []
for name, hh in towers.items():
    for v in ["et"] + TOWER_DRIVERS:
        casc.append(et.inspection.variance_cascade(hh[v], ("D", "M")).rename(f"{name}: {'ET (measured)' if v == 'et' else v}"))
casc = pd.DataFrame(casc)
fig = px.bar(casc, orientation="h", height=650, labels={"value": "share of variance", "index": ""},
             title="Variance by time scale, half-hourly data")
fig.update_layout(yaxis=dict(autorange="reversed"))
fig.show()

# %% [markdown]
# **What to look for:** about three quarters of ET's variance is diurnal, and only radiation has the
# same profile. Temperature and humidity vary mostly with the season, soil water with the season and
# between years. Averaging to days removes the diurnal part, averaging to months the day-to-day part:
# what is left are the slow components, where radiation, temperature and soil water vary together.
#
# **2. Skill against aggregation.** Models run on half-hours, compared with the tower at growing
# averaging windows.

# %%
WINDOWS = ["30min", "1D", "7D", "MS", "QS-DEC"]   # half-hour, day, week, month, season (DJF, MAM, ...)
skill = []
for name, hh in towers.items():
    sims = {"priestley_taylor (PET)": et.priestley_taylor(hh.tmean, rn=hh.rn, g=hh.g, pressure=hh.pressure, clip_zero=False),
            "stic (thermal AET)": et.aet.stic(hh.tsurf, hh.tmean, hh.rh, hh.rn, g=hh.g, pressure=hh.pressure)}
    for m, sim in sims.items():
        for w in WINDOWS:
            b = pd.concat([sim, hh.et], axis=1).dropna()
            b = b if w == "30min" else b.resample(w).mean().dropna()
            skill.append(dict(site=name, model=m, window=w, r=b.corr().iloc[0, 1],
                              KGE=et.inspection.kge(b.iloc[:, 0], b.iloc[:, 1])))
skill = pd.DataFrame(skill)
fig = px.line(skill, x="window", y="r", color="model", line_dash="site", markers=True,
              category_orders={"window": WINDOWS}, title="Correlation with measured ET vs averaging window")
fig.show()

# %% [markdown]
# Correlation rises with averaging: random errors of tower and model average out, and the slow
# components, which every radiation-based model gets right, take over. KGE (hover in `skill`) does not
# rise the same way: biases stay at every scale.
#
# **3. Which variables carry information about the measured ET, per scale?** A gradient-boosting
# model learns ET_c from the drivers' components (first two thirds of the record) and is tested on the
# last third. Importance: drop in test R² when a driver is shuffled, shown as share of the sum.
# The same lens is applied to the Priestley-Taylor *output*: a model that only knows radiation must
# show only radiation; differences to the measurement show what the model misses.

# %%
rows, test_r2, obs_inter = [], {}, {}
for name, hh in towers.items():
    targets = {"measured ET": hh.et,
               "priestley_taylor": et.priestley_taylor(hh.tmean, rn=hh.rn, g=hh.g, pressure=hh.pressure, clip_zero=False)}
    for t, y in targets.items():
        res = et.inspection.observed_importance(y, hh, TOWER_DRIVERS, windows=("D", "M"), interactions=(t == "measured ET"))
        test_r2[(name, t)] = res["r2"]
        if res["interactions"]:
            obs_inter[name] = res["interactions"]
        share = res["importance"].clip(lower=0)
        share = share / share.sum()
        rows.append(share.reset_index(names="driver").melt(id_vars="driver", var_name="time scale", value_name="share")
                    .assign(site=name, target=t))
obs_imp = pd.concat(rows)
fig = px.bar(obs_imp, x="share", y="driver", color="target", barmode="group", orientation="h",
             facet_col="time scale", facet_row="site", height=700,
             category_orders={"time scale": ["diurnal", "day-to-day", "anomalies"]},
             title="Information about ET per time scale (share of R² loss)")
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()
pd.DataFrame(test_r2).T.round(2).rename_axis(["site", "target"])

# %% [markdown]
# **What to look for**
# - Test R² tells how much of a scale is predictable at all. Diurnal and day-to-day ET are; the
#   anomalies (a few unusual months in 5–7 years) are not, R² < 0. More years would be needed.
# - **Diurnal and day-to-day:** radiation carries nearly all the information, at both sites.
#   Temperature and humidity add little *beyond* radiation, even though Penman-Monteith-type models
#   respond strongly to them (section 11): in the data their fluctuations are largely explained by
#   radiation already.
# - Soil water and precipitation appear at the slow scales, if at all.
#
# Interactions in the data (diurnal and day-to-day), same definition as in section 11:

# %%
for name, d in obs_inter.items():
    arr = np.stack([d[c].values for c in ["diurnal", "day-to-day"] if c in d])
    fig = px.imshow(arr, facet_col=0, x=TOWER_DRIVERS, y=TOWER_DRIVERS, color_continuous_scale="RdBu", zmin=-0.3, zmax=0.3,
                    text_auto=".2f", height=380, title=f"{name}: pairwise interaction in the data (blue: synergy)")
    fig.for_each_annotation(lambda a: a.update(text=["diurnal", "day-to-day"][int(a.text.split("=")[1])]))
    fig.show()

# %% [markdown]
# **4. The seasonal cycle: timing instead of attribution.** The seasonal cycles of radiation,
# temperature, humidity and soil water are nearly collinear, so no statistics can separate them. Their
# *timing* can: radiation peaks at the solstice, temperature and humidity about a month later. Does
# measured ET follow the sun or the warmth?

# %%
clim = []
for name, hh in towers.items():
    d = hh.resample("D").mean()
    lags = et.inspection.seasonal_lags(d.et, d, ["rs", "tmean", "ea", "swc"])
    print(name, "\n", lags.round(2), "\n")
    c = d[["et", "rs", "tmean", "ea", "swc"]].groupby(d.index.dayofyear).mean().rolling(31, center=True, min_periods=1).mean()
    c = (c - c.min()) / (c.max() - c.min())
    clim.append(c.reset_index(names="day of year").melt(id_vars="day of year").assign(site=name))
fig = px.line(pd.concat(clim), x="day of year", y="value", color="variable", facet_col="site",
              labels={"value": "normalised mean seasonal cycle"}, title="Timing of the seasonal cycles")
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()

# %% [markdown]
# **What to look for:** a positive lag means ET follows the driver. ET peaks a few days to two
# weeks after radiation and weeks *before* temperature and humidity: the seasonal cycle of ET is set by
# the sun (and, at the crop site, by the growing season), not by warmth. Soil water runs against ET:
# it is lowest when ET is highest, a consequence of ET more than a cause.
#
# ### 13.3 Synthesis: what matters for what?
#
# | time scale | share of ET variance | carries the information | what a model needs |
# |:--|:--|:--|:--|
# | diurnal (half-hours) | ~3/4 | radiation (interactions with T at the crop site) | radiation; stomatal limits at noon |
# | day-to-day (days–weeks) | ~6 % | radiation | radiation; humidity/T only through VPD, partly redundant |
# | seasonal cycle | ~1/5 | timing follows radiation (and phenology) | radiation and the vegetation's seasonality |
# | anomalies (months, years) | 2–3 % | not predictable from 5–7 years here | soil water memory (buckets), longer records |
#
# For *PET* every method gets the seasonal cycle and most of the day-to-day signal right if it uses
# radiation; temperature-only methods borrow radiation's signal through temperature, which works on
# average and fails in anomalous seasons. For *actual ET* the information beyond radiation sits in the
# slow scales: soil water and vegetation state, which only longer records or a water balance resolve.

# %% [markdown]
# ## Summary and exercises
#
# - At one station the PET methods span several hundred mm/a. Calibration removes biases but not
#   missing drivers.
# - Daily and annual skill are different questions. The integration plot shows which methods are
#   right for the right reason.
# - The CR methods respond to humidity in the opposite direction to PET: an independent physical check.
#
# **Try it yourself**
# 1. Change `STATION` (e.g. `"Görlitz"`, `"Potsdam"`, `"Hohenpeißenberg"`). Does the method ranking change?
# 2. Set `REFERENCE_AET = "aet_wheat_loam"`. Which bucket model adapts best to a crop?
# 3. Swap `CALIBRATION_YEARS` and `TEST_YEARS`. Is the calibration stable?
# 4. Weight the annual scale twice as much in the combined score. Which method wins now?
