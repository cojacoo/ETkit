# %% [markdown]
# # 10 Reproducing the pyet paper: benchmark, grid, calibration, projections
#
# This notebook follows Vremec et al. (2024): *Technical note: Improved handling of potential
# evapotranspiration in hydrological studies with PyEt*, HESS 28, 1–19 (ETkit is a fork of PyEt).
# It is organised in four independent parts, each with its own choices:
#
# | part | question | data |
# |:--|:--|:--|
# | A | Does the code reproduce an independent implementation? | R package *Evapotranspiration* (Guo et al. 2016), Kent Town, Australia |
# | B | How do methods differ in space? | E-OBS grid, Europe, 6–8 June 2018 |
# | C | Can a calibrated temperature method extend PET back to 1961? | Graz station + SPARTACUS Tx/Tn 1961–2021 |
# | D | How will PET change, with and without the CO₂ effect? | Austrian warming (RCPs) and CO₂ concentrations |

# %% INCLUDE _setup

# %%
import xarray as xr

# %% [markdown]
# ## A Benchmark against the R package *Evapotranspiration*
#
# Guo et al. (2016, Environ. Model. Softw. 78, 216–224) published daily results of their R package
# for Kent Town (lat −34.92°, 48 m). We feed the same inputs to ETkit.
#
# Two conventions differ between the packages and are handled explicitly:
# - **latent heat:** R uses λ = 2.45 MJ kg⁻¹, ETkit λ(T). For radiation-based methods we rescale.
# - **wind at 2 m:** Penman (1948) uses a logarithmic profile with z₀ = 1 mm, FAO-56 its eq. 47.

# %%
N_DAYS = 50            # days of the benchmark file to use

guo = pd.read_excel(DATA / "example_10" / "df_Guo_2016.xlsx", index_col="daily", parse_dates=True).iloc[:N_DAYS]
lat, elevation = -0.6095, 48
tmax, tmin = guo.Tmax, guo.Tmin
tmean = (tmax + tmin) / 2
rhmax, rhmin = guo.RHmax, guo.RHmin
rh = (rhmax + rhmin) / 2
rs = et.calc_rad_sol_in(guo.n, lat, as1=0.23, bs1=0.5)
wind_penman = guo.uz * np.log(2 / 0.001) / np.log(10 / 0.001)
wind_fao = et.forcing.wind_2m(guo.uz, 10)
lam = et.calc_lambda(tmean) / 2.45        # rescaling to the R convention

# %% [markdown]
# Each line: ETkit call (with the documented convention) and the matching R column.

# %%
all_ = et.calculate_all(tmean, wind_fao, rs, elevation, lat, tmax, tmin, rh, rhmax=rhmax, rhmin=rhmin)
pairs = {
    "Penman": (et.penman(tmean, wind_penman, rs=rs, elevation=elevation, lat=lat, tmax=tmax, tmin=tmin,
                         rhmax=rhmax, rhmin=rhmin, aw=2.626, bw=1.381, albedo=0.08) * lam, "Penman"),
    "FAO-56": (all_["FAO-56"], "PM"),
    "Makkink": (et.makkink(tmean, rs, elevation=elevation, k=0.61) * lam - 0.12, "Makkink"),
    "Priestley-Taylor": (all_["Priestley-Taylor"] * lam, "PT"),
    "Hargreaves": (et.hargreaves(tmean, tmax, tmin, lat, method=1), "Har"),
    "Hamon": (et.hamon(tmean, lat=lat, n=guo.n, tmax=tmax, tmin=tmin, method=3), "Hamon"),
    "Blaney-Criddle": (et.blaney_criddle(tmean, lat, rhmin=rhmin, wind=wind_fao, method=2, n=guo.n, clip_zero=False), "BC"),
    "Romanenko": (all_["Romanenko"], "Romanenko"),
    "McGuinness-Bordne": (all_["Mcguinness-Bordne"] * lam, "McG"),
    "Jensen-Haise": (all_["Jensen-Haise"] * lam, "JH"),
    "Linacre": (et.linacre(tmean, elevation, lat, tdew=guo.Tdew), "Linacre"),
    "Abtew": (et.abtew(tmean, rs, k=0.52) * lam, "Abtew"),
    "Turc": (all_["Turc"], "Turc"),
}
bench = pd.DataFrame({name: {"max |ETkit − R| [mm/d]": (ours - guo[col]).abs().max(),
                             "KGE": et.inspection.kge(ours, guo[col])} for name, (ours, col) in pairs.items()}).T
bench.round(3)

# %%
scatter = pd.concat({name: pd.DataFrame({"R package": guo[col], "ETkit": ours}) for name, (ours, col) in pairs.items()},
                    names=["method", "day"]).reset_index()
fig = px.scatter(scatter, x="R package", y="ETkit", facet_col="method", facet_col_wrap=5, height=600,
                 labels={"R package": "R [mm/d]", "ETkit": "ETkit [mm/d]"}, title="ETkit vs R Evapotranspiration")
fig.update_traces(marker_size=4)
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[1]))
fig.show()

# %% [markdown]
# **What to look for:** points on the 1:1 line (differences ≤ 0.05 mm/d are rounding in the R
# output). For Turc, Vremec et al. found and corrected a bug in the R package for RH < 50 %.
#
# ## B PET across Europe (E-OBS)

# %%
DAYS = ["2018-06-06", "2018-06-07", "2018-06-08"]
GRID_METHODS = ["pm_fao56", "makkink", "hargreaves"]

# %% [markdown]
# E-OBS files use two coordinate conventions (`latitude/longitude` and `lat/lon`) and slightly
# different extents, so we bring them to one grid first.

# %%
def eobs(var, name):
    ds = xr.open_dataset(DATA / "example_10" / f"{var}_ens_mean_0.25deg_reg_2018_v25.0e.nc")
    ds = ds.rename({k: v for k, v in {"lat": "latitude", "lon": "longitude"}.items() if k in ds.dims})
    da = ds[name]
    return da.sel(ensemble=10) if "ensemble" in da.dims else da

grid = xr.Dataset({"wind": eobs("fg", "fg"), "tmax": eobs("tx", "tx"), "tmin": eobs("tn", "tn"),
                   "tmean": eobs("tg", "tg"), "rs": eobs("qq", "qq") * 0.0864, "rh": eobs("hu", "hu")}).dropna("time", how="all")
grid = grid.sel(latitude=slice(*grid.wind.latitude[[0, -1]].values), longitude=slice(*grid.wind.longitude[[0, -1]].values))
elev = xr.open_dataset(DATA / "example_10" / "elev_ens_0.25deg_reg_v25.0e.nc")["elevation"].interp_like(grid.tmean).fillna(0)
glat = np.deg2rad(grid.latitude).broadcast_like(grid.tmean.isel(time=0))
inputs = dict(**{v: grid[v] for v in grid.data_vars}, elevation=elev, lat=glat)

def run(name):
    f = getattr(et, name)
    return f(**{k: v for k, v in inputs.items() if k in f.__code__.co_varnames[:f.__code__.co_argcount]})

import warnings
with warnings.catch_warnings():                 # Hargreaves takes sqrt(Tmax - Tmin): NaN over the sea is expected
    warnings.simplefilter("ignore", RuntimeWarning)
    pet_grid = xr.Dataset({m: run(m) for m in GRID_METHODS})

# %%
maps = pet_grid.sel(time=DAYS).coarsen(latitude=4, longitude=4, boundary="trim").mean().round(2).to_array("method")
maps["time"] = maps["time"].dt.strftime("%Y-%m-%d")
fig = px.imshow(maps, facet_col="method", animation_frame="time", origin="lower", aspect="auto", zmin=0, zmax=7,
                color_continuous_scale="YlOrRd", labels={"color": "PET [mm/d]"}, height=450,
                title="PET over Europe, June 2018 (use the slider to change the day; shown at 1°)")
fig.show()

# %% [markdown]
# **What to look for:** Hargreaves (temperature only) misses the cloud pattern that FAO-56 and
# Makkink see through the radiation input.
#
# ## C Calibrate temperature methods at a station, then hindcast to 1961
#
# The Graz station has all variables only since 2000. SPARTACUS (GeoSphere Austria) provides
# Tx and Tn on a 1 km grid back to 1961. Idea: calibrate temperature methods to FAO-56 where all
# data exist, then use them where only temperature exists.

# %%
TEMP_METHODS = ["oudin", "hargreaves", "mcguinness_bordne", "hamon", "blaney_criddle"]

raw = pd.read_csv(DATA / "example_1" / "klima_daily.csv", index_col="time", parse_dates=True)
X = pd.DataFrame({"tmean": raw.t, "tmax": raw.tmax, "tmin": raw.tmin, "rh": raw.rel,
                  "wind": raw.vv, "rs": raw.strahl / 100})
X.attrs = {"lat": np.deg2rad(47.0778), "elevation": 367}
fao_station = et.forcing.call(et.pm_fao56, X)

default = {m: et.PET(m) for m in TEMP_METHODS}
calibrated = {m: et.PET(m).fit(X, fao_station) for m in TEMP_METHODS}
pd.DataFrame({"default R²": {m: e.score(X, fao_station) for m, e in default.items()},
              "calibrated R²": {m: e.score(X, fao_station) for m, e in calibrated.items()}}).round(2)

# %% [markdown]
# `score` is the R² against FAO-56: the share of day-to-day variance each method explains.
# Now the 60-year hindcast with SPARTACUS:

# %%
sp = xr.open_dataset(DATA / "example_10" / "spartacus-daily_19610101T0000_20211231T0000.nc").squeeze()
S = pd.DataFrame({"tmax": sp.Tx.to_series(), "tmin": sp.Tn.to_series()})
S["tmean"] = (S.tmax + S.tmin) / 2
S.attrs = {"lat": np.deg2rad(float(sp.lat))}

hind = pd.concat({"default": pd.DataFrame({m: e.predict(S) for m, e in default.items()}, index=S.index),
                  "calibrated": pd.DataFrame({m: e.predict(S) for m, e in calibrated.items()}, index=S.index)},
                 names=["version", "date"], axis=0)
yearly = hind.groupby([hind.index.get_level_values("version"), hind.index.get_level_values("date").year]).sum()
yearly.index.names = ["version", "year"]
station_years = fao_station.resample("YS").sum(min_count=360).dropna()
long = yearly.reset_index().melt(id_vars=["version", "year"], var_name="method", value_name="PET")
fig = px.line(long, x="year", y="PET", color="method", facet_row="version", height=650,
              labels={"PET": "annual PET [mm/a]"}, title="PET 1961–2021 at Graz from temperature only")
for row in (1, 2):
    fig.add_scatter(x=station_years.index.year, y=station_years.values, mode="markers", name="FAO-56 (station)",
                    marker=dict(color="black", size=6), row=row, col=1, showlegend=row == 1)
fig.show()

# %%
trend = yearly.groupby("version").apply(lambda d: d.droplevel(0).apply(lambda s: np.polyfit(s.index, s.values, 1)[0] * 10))
trend.round(1).rename_axis(index="trend [mm/decade]")

# %% [markdown]
# **What to look for:** calibration removes the offsets between methods, but the *trends* still
# differ: each method translates warming into PET differently.
#
# ## D Projections: warming with and without the CO₂ effect
#
# Following the paper: estimate how strongly Penman-Monteith PET responds to CO₂ (stomatal closure),
# $PET_{CO_2} = PET \cdot (1 + S_{CO_2}(CO_2 - 300))$, then apply this factor to the calibrated
# temperature methods under the RCP warming of Austria.

# %%
RCPS = {"rcp_26": ("RCP2.6 median", "RCP3PD"), "rcp_45": ("RCP4.5 median", "RCP45"),
        "rcp_85": ("RCP8.5 median", "RCP85")}
PROJECTION_METHODS = ["oudin", "hargreaves"]

pm_300 = et.forcing.call(et.pm, X, co2=300)
pm_600 = et.forcing.call(et.pm, X, co2=600)
s_co2 = (pm_600.mean() / pm_300.mean() - 1) / 300
print(f"S_CO2 = {s_co2:.2e} ppm⁻¹: PET changes by {100 * s_co2 * 100:.1f} % per +100 ppm")

# %%
temp = pd.read_csv(DATA / "example_10" / "tasAdjust_AUT_AT.ST_area_annual.csv", skiprows=4, index_col="year")
rows = []
for rcp, (tcol, cfile) in RCPS.items():
    co2 = pd.read_csv(DATA / "example_10" / "co2_conc" / f"{cfile}_MIDYR_CONC.DAT", skiprows=38, sep=r"\s+",
                      index_col="YEARS")["CO2"]
    for year in range(2020, 2101, 10):
        dT = temp.loc[year, tcol] - temp.loc[2020, tcol]          # warming relative to 2020
        for m in PROJECTION_METHODS:
            base = calibrated[m].predict(X).mean()
            warm = calibrated[m].predict(X.assign(tmean=X.tmean + dT, tmax=X.tmax + dT, tmin=X.tmin + dT)).mean()
            rows.append(dict(rcp=rcp, year=year, method=m, warming_only=100 * (warm / base - 1),
                             with_co2=100 * (warm * (1 + s_co2 * (co2.loc[year] - co2.loc[2020])) / base - 1)))
proj = pd.DataFrame(rows)
long = proj.melt(id_vars=["rcp", "year", "method"], var_name="CO₂ effect", value_name="change")
fig = px.line(long, x="year", y="change", color="rcp", line_dash="CO₂ effect", facet_col="method",
              labels={"change": "change in PET vs 2020 [%]"}, title="Projected PET change at Graz")
fig.show()

# %% [markdown]
# **What to look for:** under RCP8.5 the CO₂ effect removes a large part of the increase. Which
# assumption you make matters as much as which scenario you pick.
#
# ## Try it yourself
# 1. Part A: set `N_DAYS = 1280` (the whole file). Do all methods still agree?
# 2. Part C: calibrate on 2000–2010 only and test on 2011–2021 (see notebook 05 for the split-sample idea).
# 3. Part D: add `"mcguinness_bordne"` to `PROJECTION_METHODS`. Are the projections method-dependent?
#
# The computation-time benchmark of the paper (section 8 of the original notebook) is not repeated
# here; it needs `rioxarray` and large regridded test grids.
