# Analysis scripts

Behind the results in the [scientific log](../docs/science.md). Run them from the repository root, e.g. `python analysis/et_controls.py`.

| script | |
|:--|:--|
| `et_controls.py` | how ET and the methods respond to soil water, energy, dry air and wind, on dry and wet soil |
| `et_controls_thermal.py` | the same for the surface-temperature and fAPAR models (needs half-hourly files) |
| `et_wet_canopy.py` | ET of wet and dry canopies (needs half-hourly files) |
| `et_phase_lag.py` | time of day of ET against the sun (needs half-hourly files) |
| `explore.py` | figures of the app and of notebook 00 |
| `icos_zip_to_parquet.py` | turns downloaded ICOS and FLUXNET zips into Parquet files |
| `halfhourly_to_parquet.py` | made the half-hourly files in `docs/examples/data/halfhourly` |
| `flux_to_parquet.py` | made the daily files in `docs/examples/data/flux` |
