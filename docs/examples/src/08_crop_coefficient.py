# %% [markdown]
# # 08 From reference ET to crop ET: crop coefficients (FAO-56)
#
# **Data:** Graz Universität (ZAMG station 16412), daily.
#
# **You will learn to**
# - build the FAO-56 crop coefficient curve Kc(t) from four growth stages,
# - compute crop ET as ETc = Kc · ET₀ (single crop coefficient, FAO-56 ch. 6),
# - split ETc into soil evaporation and transpiration with the dual crop coefficient
#   (FAO-56 ch. 7) and see the effect of irrigation and water stress.
#
# Reference: Allen et al. (1998), FAO Irrigation and Drainage Paper 56, ch. 6–8
# (https://www.fao.org/3/x0490e/x0490e00.htm). The curve below is their Figure 34.

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Your choices: the crop
#
# Typical values for **maize (grain)** from FAO-56 Tables 11 (stage lengths), 12 (Kc) and 17
# (basal Kcb). Replace them by another crop from the tables.

# %%
YEAR = 2019
PLANTING = f"{YEAR}-04-20"
STAGES = {"initial": 30, "development": 40, "mid-season": 50, "late season": 30}   # days
KC = {"ini": 0.30, "mid": 1.20, "end": 0.60}          # single crop coefficient (Table 12)
KCB = {"ini": 0.15, "mid": 1.15, "end": 0.50}         # basal crop coefficient (Table 17)
CROP_HEIGHT = 2.0                                     # [m] at mid-season

# Water supply for the dual-Kc water balance: the file has no rain, so you set irrigation [mm].
IRRIGATION = {f"{YEAR}-05-01": 40, f"{YEAR}-06-01": 40, f"{YEAR}-07-01": 40, f"{YEAR}-07-20": 40}
SOIL = dict(theta_fc=0.30, theta_wp=0.15, zr=1.0, rew=9.0, p=0.55)  # field capacity, wilting point, root depth [m], ...

LAT_DEG, ELEVATION = 47.0778, 367

# %% [markdown]
# ## 2 Reference ET (FAO-56) for the season

# %%
raw = pd.read_csv(DATA / "example_1" / "klima_daily.csv", index_col="time", parse_dates=True)
X = pd.DataFrame({"tmean": raw.t, "tmax": raw.tmax, "tmin": raw.tmin, "rh": raw.rel,
                  "wind": raw.vv, "rs": raw.strahl / 100}).loc[str(YEAR)]
X.attrs = {"lat": np.deg2rad(LAT_DEG), "elevation": ELEVATION}
eto = et.forcing.call(et.pm_fao56, X)

# %% [markdown]
# ## 3 The crop coefficient curve
#
# Kc is constant in the initial and mid-season stages and changes linearly in between
# (FAO-56 Figure 34).

# %%
def kc_curve(values):
    """Daily Kc from the stage lengths in STAGES and the three Kc values."""
    t0 = pd.Timestamp(PLANTING)
    ends = t0 + pd.to_timedelta(np.cumsum(list(STAGES.values())), unit="D")
    nodes = pd.Series([values["ini"], values["ini"], values["mid"], values["mid"], values["end"]],
                      index=[t0, *ends])
    return nodes.resample("D").mean().interpolate()

kc, kcb = kc_curve(KC), kc_curve(KCB)
season = kc.index
fig = px.line(pd.DataFrame({"Kc (single)": kc, "Kcb (basal)": kcb}),
              labels={"value": "coefficient [-]", "index": "", "variable": ""}, title="Crop coefficient curve")
for (name, length), end in zip(STAGES.items(), pd.Timestamp(PLANTING) + pd.to_timedelta(np.cumsum(list(STAGES.values())), unit="D")):
    fig.add_vline(x=end, line_dash="dot", line_color="grey")
fig.show()

# %% [markdown]
# ## 4 Single crop coefficient: ETc = Kc · ET₀

# %%
etc = kc * eto.loc[season]
fig = px.line(pd.DataFrame({"ET0 (grass reference)": eto.loc[season], "ETc (maize)": etc}),
              labels={"value": "ET [mm/d]", "index": "", "variable": ""}, title="Reference and crop ET")
fig.show()
print(f"season totals: ET0 {eto.loc[season].sum():.0f} mm, ETc {etc.sum():.0f} mm")

# %% [markdown]
# ## 5 Dual crop coefficient: soil evaporation and transpiration
#
# FAO-56 ch. 7 splits Kc into the basal coefficient Kcb (transpiration) and Ke (soil evaporation).
# Ke is large right after wetting and shrinks as the surface dries. Ks reduces transpiration once
# the root zone is depleted beyond p · TAW (water stress, ch. 8). `et.partition.fao56_dual_kc`
# runs both daily water balances.

# %%
water = pd.Series(0.0, index=season)
for day, mm in IRRIGATION.items():
    water.loc[day] = mm

cover = ((kcb - KCB["ini"]) / (KCB["mid"] - KCB["ini"])).clip(0, 0.95)     # canopy cover from Kcb (simple)
dual = et.partition.fao56_dual_kc(eto.loc[season], water, kcb=kcb, wind=X.wind.loc[season],
                                  rhmin=45.0, h=CROP_HEIGHT, fc=float(cover.mean()), **SOIL)

fig = go.Figure()
fig.add_bar(x=dual.index, y=dual["T"], name="transpiration T", marker_color=COLORS[5])
fig.add_bar(x=dual.index, y=dual["E"], name="soil evaporation E", marker_color=COLORS[3])
fig.add_scatter(x=etc.index, y=etc, name="ETc single Kc", line=dict(color="black", dash="dot"))
fig.update_layout(barmode="stack", yaxis_title="ET [mm/d]", title="Dual crop coefficient with irrigation")
fig.show()

# %%
fig = px.line(dual[["Ks", "Kr"]], labels={"value": "[-]", "index": "", "variable": ""},
              title="Water stress Ks (root zone) and evaporation reduction Kr (surface)")
for day in IRRIGATION:
    fig.add_vline(x=day, line_dash="dot", line_color=COLORS[0])
fig.show()
dual[["E", "T", "ETc"]].sum().round(0).rename("season total [mm]").to_frame().T

# %% [markdown]
# **What to look for**
# - After each irrigation, soil evaporation jumps (wet surface) and decays within a week.
# - Between irrigations the root zone dries; when Ks drops below 1 the crop transpires less than
#   Kcb · ET₀: the single-Kc ETc overestimates actual crop ET.
#
# ## Try it yourself
# 1. Change `IRRIGATION` to keep Ks = 1 all season with as little water as possible.
#    How much water does the crop need?
# 2. Replace the maize values by winter wheat (FAO-56 Tables 11, 12, 17) and adjust `PLANTING`.
# 3. FAO-56 eq. 62 adjusts Kc_mid for wind and humidity. Compute it for Graz:
#    $K_{c,mid} + [0.04(u_2 - 2) - 0.004(RH_{min} - 45)](h/3)^{0.3}$.
