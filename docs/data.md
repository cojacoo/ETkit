# Data: forcing, stations, citations

## Forcing data

`etkit.forcing` returns weather data in one schema: pyet argument names as columns, and
site metadata (latitude, elevation, …) in `DataFrame.attrs`. Any method can then be called
with `et.forcing.call`:

```python
import etkit as et
from etkit.indices import compute_spei

df = et.forcing.dwd.daily("Chemnitz", start="1991-01-01")  # DWD open data, wind converted to 2 m
eto = et.forcing.call(et.pm_fao56, df)
monthly = df.resample("MS").mean()
monthly.attrs = df.attrs
eta = et.forcing.call(et.szilagyi, monthly)  # CR methods: monthly means of the forcing, ET in mm/d
spei3 = compute_spei(df.precip, eto, scale=3)
```

Sources: DWD Climate Data Center (daily `kl` and `solar`, CC BY 4.0) and Meteostat
(`et.forcing.from_meteostat` converts the table that the `meteostat` package fetches).

## Measured ET

ICOS ETC L2 interim files (fluxes + meteo) are read by `et.forcing.icos.etc_l2`, with gap-filled
and energy-balance-corrected daily ET. Data citation: ICOS RI et al. (2026), Ecosystem final quality
(L2) product in ETC-Archive and associated formats, INTERIM release 2026-2,
[doi:10.18160/JX1S-VXZQ](https://doi.org/10.18160/JX1S-VXZQ) (CC BY 4.0).

Reference data: `et.forcing.dwd.ambav(station)` loads DWD's AMBAV output (FAO-56 ETo and
actual ET for grass, wheat and maize). `et.forcing.icos.fluxnet(path)` reads ICOS /
FLUXNET daily files (download them yourself after accepting the licence).

## Licences and citations

- **DWD** open data (Climate Data Center): CC BY 4.0, cite DWD as the source.
- **ICOS** data (CC BY 4.0, download after accepting the licence at https://data.icos-cp.eu; files go to
  `docs/examples/data/`, which git ignores). Then run `python analysis/icos_zip_to_parquet.py` (needs
  `pip install -e .[data]`): it turns each zip into a half-hourly Parquet file of about a third of the size, with
  the citation in `df.attrs["citation"]`, and the zip can be deleted. The notebooks read the Parquet files. Cite:
  - Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026).
    ETC L2 Fluxes from Tharandt, 2019-12-31–2026-08-31, ICOS RI, https://hdl.handle.net/11676/F22igefE9VGd6NvMWEEUpbUS;
    ETC L2 Meteosens from Tharandt, https://hdl.handle.net/11676/T6BDB6vk1ebUqqW-LmokEqgD
    (ICOS ETC L2 INTERIM release 2026-2, https://doi.org/10.18160/JX1S-VXZQ).
  - Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., Kummer, S.,
    Mattes, J. (2026). ETC L2 Fluxnet (half-hourly) from Selhausen Juelich, 2018-12-31–2026-08-31, ICOS RI,
    https://hdl.handle.net/11676/Lq3pJflCf5HZs-gm-b-W03q9.
- **Half-hourly data in this repository** (`docs/examples/data/halfhourly/*.parquet`, for the app): subset of the two ICOS products cited above
  (CC BY 4.0), written by `analysis/halfhourly_to_parquet.py`.
- **Daily flux data in this repository** (`docs/examples/data/flux/*.parquet`, read with `pd.read_parquet`, needs
  `pip install -e .[data]`): derived from ICOS FLUXNET products (CC BY 4.0; aggregated to daily values, subset of
  variables). The citation is in `df.attrs["citation"]`. Cite:
  - Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026). Fluxnet
    Product from Tharandt, 1995-12-31–2026-12-31, FLUXNET, https://hdl.handle.net/11676/agkg4IjFOYwLc3QUQilHQETb
  - Ardo, J., Fensholt, R., Tagesson, T. (2026). Fluxnet Product from Dahra, 2010–2022, FLUXNET,
    https://hdl.handle.net/11676/D_q9W5eZjB6M9xzA7wvFGqfm
  - Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., Kummer, S.,
    Mattes, J. (2026). Fluxnet Product from Selhausen Juelich, 2010-12-31–2025-12-31, FLUXNET,
    https://hdl.handle.net/11676/DF9wgec1dJdE4eC5Mogcrwvs
  - Galvagno, M., Cremonese, E., Morra di Cella, U. (2026). Fluxnet Product from Torgnon, 2007-12-31–2025-12-31,
    FLUXNET, https://hdl.handle.net/11676/UGDDZGl6KrAT9o8L3QoeVVWc
  - Simioni, G., Marloie, O., Martin - Saint Paul, N. (2026). Fluxnet Product from Font-Blanche,
    2007-12-31–2025-12-31, FLUXNET, https://hdl.handle.net/11676/bXhPfX781_zmtXAPwWbt74iR
- **Example data of notebooks 01–10** came with pyet (GeoSphere Austria INCA and SPARTACUS, KNMI, CoAgMET, E-OBS, CMIP6 and others); the sources
  are named in the notebooks.
