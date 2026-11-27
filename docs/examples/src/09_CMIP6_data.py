# %% [markdown]
# # 09 PET from a climate projection: which methods can you use?
#
# **Data:** daily near-surface air temperature `tas` of EC-Earth3, scenario SSP1-1.9, run r4i1p1f1,
# global grid (about 0.7°), 1–2 June 2100 (Copernicus Climate Data Store, CMIP6).
#
# **You will learn to**
# - check which PET methods a dataset allows, using the method registry,
# - compute temperature-based PET on a global grid,
# - see how much the choice of method matters even when the input is identical.
#
# Climate model output often provides only a few variables, or ones with large biases. With
# temperature alone you are restricted to temperature-based methods, a strong assumption:
# they turn every warming into higher PET (Sheffield et al. 2012, Nature 491, 435–438).

# %% INCLUDE _setup

# %%
import xarray as xr

# %% [markdown]
# ## 1 Your choices

# %%
FILE = DATA / "example_9" / "tas_day_EC-Earth3_ssp119_r4i1p1f1_gr_21000601-21000630_v20200425.nc"
DAY = "2100-06-01"
AVAILABLE = {"tmean", "lat"}      # what this file (plus its grid) provides

# %% [markdown]
# ## 2 Which methods are possible with these inputs?

# %%
possible = et.registry.query(kind="PET", needs=AVAILABLE)
possible[["family", "year", "required", "calibrated"]]

# %% [markdown]
# Thornthwaite is listed too, but it needs at least a full year of monthly temperatures (its heat
# index), so with two days of data we use the daily methods.

# %%
METHODS = ["oudin", "hamon", "mcguinness_bordne", "hargreaves"]  # hargreaves also needs tmax/tmin: see below

# %% [markdown]
# ## 3 Load the temperature and the grid

# %%
ds = xr.open_dataset(FILE)
tmean = ds["tas"] - 273.15           # K -> °C
lat = np.deg2rad(ds["lat"]).broadcast_like(tmean.isel(time=0))   # latitude for every grid cell [rad]
print(ds["tas"].attrs.get("units"), tmean.dims, tmean.shape)

# %% [markdown]
# ## 4 PET with the methods that only need T and latitude
#
# Hargreaves also needs the daily range Tmax − Tmin, which this file does not contain, so we skip it
# (exercise 2).

# %%
usable = [m for m in METHODS if set(et.registry.get(m).drivers["required"]) <= AVAILABLE]
pet = xr.Dataset({m: getattr(et, m)(tmean, lat=lat) for m in usable})
print("computed:", usable)

# %% [markdown]
# ## 5 Global maps

# %%
# shown at half resolution (2 x 2 cells averaged) and rounded, to keep the notebook file small
maps = pet.sel(time=DAY, method="nearest").coarsen(lat=2, lon=2).mean().round(2).to_array("method")
fig = px.imshow(maps, facet_col="method", facet_col_wrap=2, origin="lower", aspect="auto",
                color_continuous_scale="YlOrRd", zmin=0, zmax=8,
                labels={"color": "PET [mm/d]", "x": "longitude", "y": "latitude"},
                title=f"Temperature-based PET, {DAY} (EC-Earth3, SSP1-1.9)")
fig.show()

# %% [markdown]
# ## 6 How different are the methods? Zonal means
#
# The zonal mean (average over all longitudes) compresses the map into one curve per method.

# %%
zonal = pet.sel(time=DAY, method="nearest").mean("lon").to_dataframe()[usable]
fig = px.line(zonal, labels={"value": "zonal mean PET [mm/d]", "lat": "latitude", "variable": "method"},
              title="Zonal mean PET")
fig.show()

# %% [markdown]
# **What to look for:** the methods share the input but not the shape. Where do they disagree
# most: in the tropics, the subtropical deserts or the high northern latitudes in summer?
#
# ## Try it yourself
# 1. Set `DAY = "2100-06-02"`. How much does one day change?
# 2. Download `tasmax` and `tasmin` for the same model and period from the Climate Data Store and
#    add Hargreaves. Its temperature range is a proxy for cloudiness and radiation.
# 3. Which method would you choose for a global drought study, and why? (Read the `calibrated`
#    column of the registry table.)
#
# ## Acknowledgement
# We acknowledge the World Climate Research Programme, which, through its Working Group on Coupled
# Modelling, coordinated and promoted CMIP6. We thank the climate modelling groups for producing and
# making available their model output, the Earth System Grid Federation (ESGF) for archiving the
# data and providing access, and the multiple funding agencies who support CMIP6 and ESGF.
# Terms of use: https://pcmdi.llnl.gov/CMIP6/TermsOfUse/TermsOfUse6-2.html
