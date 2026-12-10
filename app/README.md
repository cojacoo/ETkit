# ETkit app

```
pip install -e .[examples]             # once
streamlit run app/etkit_app.py         # from the repository root
```

**Explore stations.** Five eddy-covariance stations, data included. Choose methods and dry or wet soil: ET over the years, what methods and data tell about
measured ET, and whether the methods respond like it. The background is [notebook 14](../docs/examples/14_comparing_methods.ipynb).

**Your data.**
1. Upload a CSV with one row per time step (daily, hourly or half-hourly).
2. Map the columns and choose their units, then give latitude, longitude, elevation, wind height and time zone.
3. The app computes ET0 with every method your columns allow, and ETa with a soil-water bucket (MARRMoT evap_19, uncalibrated) and two
   complementary-relationship methods (monthly).
4. With measured ET, it scores the methods; with soil water too, it tells what that adds. From ten years on it shows drought indices.
5. Optionally, daily ET0 is downscaled to hours. Download the results as CSV.

**Find a method.** Say which data you have; the app lists the methods that run on them and explains each.

**Half-hourly (ICOS).** DE-Tha and DE-RuS, with the vegetation and surface-temperature models and the daily-to-half-hourly downscaler. The data are not
included: download them as described in [Data](../docs/data.md#licences-and-citations).

Sub-daily input is averaged to days, precipitation summed. For calibration and evaluation use Python (`et.AET(...).fit`,
`et.inspection`). Data citations are shown in the app and listed in [Data](../docs/data.md#licences-and-citations).
