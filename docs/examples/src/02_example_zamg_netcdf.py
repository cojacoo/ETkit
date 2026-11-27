# %% [markdown]
# # 02 PET on a grid: hourly INCA analysis around Graz (NetCDF)
#
# **Data:** INCA analysis of GeoSphere Austria (formerly ZAMG), hourly, 1 km grid
# (20 × 17 cells around Graz), May 2012.
#
# **You will learn to**
# - open gridded NetCDF data with `xarray` and read its units,
# - aggregate hourly to daily values (and why mean, max, min or sum),
# - run ETkit methods directly on gridded data (`xarray.DataArray` in, `DataArray` out),
# - show maps and pixel time series, and check that grid and point calculations agree.

# %% INCLUDE _setup

# %%
import xarray as xr

# %% [markdown]
# ## 1 Your choices

# %%
METHODS = ["pm_fao56", "priestley_taylor", "makkink", "hargreaves", "oudin"]
ELEVATION = 350              # [m]; one value for the whole (small, flat) domain
WIND_HEIGHT = 10             # INCA wind is a 10 m analysis -> converted to 2 m
MAP_DAY = "2012-05-20"       # day shown on the maps
PIXEL = dict(x=10, y=8)      # grid cell (index) for time series and the point check

# %% [markdown]
# ## 2 Open the data and check units
#
# Always read the units from the file's attributes before you compute anything.

# %%
ds = xr.open_dataset(DATA / "example_2" / "incal_hourly_20120501T0000_20120930T2300.nc")
pd.DataFrame({v: [ds[v].attrs.get("long_name"), ds[v].attrs.get("units")] for v in ds.data_vars},
             index=["long name", "unit"]).T

# %% [markdown]
# ## 3 From hourly to daily inputs
#
# | ETkit input | from | daily aggregation | why |
# |:--|:--|:--|:--|
# | `tmean`, `tmax`, `tmin` | `T2M` | mean, max, min | FAO-56 uses the mean of e°(Tmax) and e°(Tmin) |
# | `rh` | `RH2M` | mean | |
# | `wind` | `UU`, `VV` | mean of the speed √(UU² + VV²) | speed, not the mean of the components (which cancel) |
# | `rs` | `GL` | mean × 0.0864 | W m⁻² daily mean → MJ m⁻² d⁻¹ |
#
# `P0` is the pressure reduced to sea level, so it is **not** used; ETkit estimates the station
# pressure from the elevation instead.

# %%
daily = ds.resample(time="1D")
speed = np.sqrt(ds["UU"] ** 2 + ds["VV"] ** 2)

tmean = daily.mean()["T2M"]
tmax = daily.max()["T2M"]
tmin = daily.min()["T2M"]
rh = daily.mean()["RH2M"]
wind = et.forcing.wind_2m(speed.resample(time="1D").mean(), WIND_HEIGHT)
rs = daily.mean()["GL"] * 0.0864
lat = np.deg2rad(ds["lat"])          # latitude per grid cell [rad]
print(tmean.dims, tmean.shape)

# %% [markdown]
# ## 4 PET for every grid cell
#
# The same functions as for a station; the inputs are now 3-D arrays (time, y, x).

# %%
inputs = dict(tmean=tmean, tmax=tmax, tmin=tmin, rh=rh, wind=wind, rs=rs, lat=lat, elevation=ELEVATION)

def run(name):
    """Call an ETkit method with the inputs it accepts."""
    func = getattr(et, name)
    accepted = func.__code__.co_varnames[:func.__code__.co_argcount]
    return func(**{k: v for k, v in inputs.items() if k in accepted})

pet = xr.Dataset({name: run(name) for name in METHODS})
pet

# %% [markdown]
# ## 5 Maps of one day
#
# The domain is small and flat, so the pattern mostly reflects radiation and temperature.
# Compare the colour ranges between methods.

# %%
day = pet.sel(time=MAP_DAY).to_array("method")
fig = px.imshow(day, facet_col="method", facet_col_wrap=3, origin="lower", color_continuous_scale="YlOrRd",
                labels={"color": "PET [mm/d]"}, title=f"PET on {MAP_DAY}")
fig.show()

# %% [markdown]
# ## 6 Time series of one grid cell, and the domain mean

# %%
cell = pet.isel(**PIXEL).to_dataframe()[METHODS]
mean = pet.mean(["x", "y"]).to_dataframe()[METHODS]
both = pd.concat({"selected cell": cell, "domain mean": mean}, names=["where", "time"]).reset_index()
both = both.melt(id_vars=["where", "time"], var_name="method", value_name="PET")
fig = px.line(both, x="time", y="PET", color="method", line_dash="where",
              labels={"PET": "PET [mm/d]"}, title="PET in May 2012")
fig.show()

# %% [markdown]
# ## 7 Check: grid cell = the same calculation with a single time series
#
# Running a method on one extracted cell (a `pandas.Series`) must give the same numbers as
# taking that cell from the gridded result. This confirms that nothing is mixed up between cells.

# %%
point = {k: (v.isel(**PIXEL).to_series() if isinstance(v, xr.DataArray) and v.ndim == 3 else v)
         for k, v in inputs.items()}
point["lat"] = float(lat.isel(**PIXEL))
fao_point = et.pm_fao56(point["tmean"], point["wind"], rs=point["rs"], rh=point["rh"], tmax=point["tmax"],
                        tmin=point["tmin"], lat=point["lat"], elevation=ELEVATION)
diff = (fao_point - cell["pm_fao56"]).abs().max()
print(f"largest difference grid vs point (FAO-56): {diff:.2e} mm/d")

# %% [markdown]
# ## Try it yourself
# 1. Choose another `PIXEL`. Where in the domain is PET highest, and why?
# 2. Replace the wind with the (wrong) mean of the components, `(ds.UU + ds.VV) / 2`. How much does
#    FAO-56 change? Which methods do not change at all?
# 3. Add a temperature-only method from `et.registry.query(needs={"tmean", "lat"})`. How well does
#    it reproduce the spatial pattern of FAO-56?
