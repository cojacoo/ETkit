# ETkit demo app

```
streamlit run app/etkit_app.py        # from the repository root, with ETkit's environment active
```

**Tab 1: ICOS demo.** Two eddy-covariance stations, measured ET against ETkit's ET0 methods and ETa models
(bucket, complementary relationship, PT-JPL, MOD16 and STIC), at daily, weekly or monthly scale, with
r, KGE and bias. The tab also shows the daily → half-hourly downscaler against the measured diurnal course.
The data are not shipped: download them from the ICOS Carbon Portal (https://data.icos-cp.eu) after
accepting the licence, and put them into `docs/examples/data/`:

- `ICOSETC_DE-Tha_FLUXES_INTERIM_L2.zip`, `ICOSETC_DE-Tha_METEOSENS_INTERIM_L2.zip`
- `ICOSETC_DE-RuS_FLUXNET_FLUXMET_HH_2019-2026_v1.3_r1.zip`

Cite them (ICOS CC BY 4.0):
- Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026).
  ETC L2 Fluxes / Meteosens from Tharandt, 2019-12-31–2026-08-31, ICOS RI,
  https://hdl.handle.net/11676/F22igefE9VGd6NvMWEEUpbUS, https://hdl.handle.net/11676/T6BDB6vk1ebUqqW-LmokEqgD
  (ETC L2 INTERIM release 2026-2, https://doi.org/10.18160/JX1S-VXZQ).
- Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., Kummer, S.,
  Mattes, J. (2026). ETC L2 Fluxnet (half-hourly) from Selhausen Juelich, 2018-12-31–2026-08-31, ICOS RI,
  https://hdl.handle.net/11676/Lq3pJflCf5HZs-gm-b-W03q9.

**Tab 2: your data.**
1. Upload a CSV with one row per time step (daily, hourly or half-hourly).
2. Map the columns and choose their units, then give latitude, longitude, elevation, wind height and time zone.
3. The app computes ET0 with every method your columns allow, and ETa with a soil-water bucket
   (MARRMoT evap_19, uncalibrated) and two complementary-relationship methods (monthly).
4. Optionally, daily ET0 is downscaled to hours.
5. Download the results as CSV. An example CSV is offered in the app.

Sub-daily input is averaged to days, precipitation summed. The app is a demonstration. For calibration,
evaluation and driver importance use the Python API (`et.AET(...).fit`, `et.inspection`) and the
notebooks in `docs/examples`.
