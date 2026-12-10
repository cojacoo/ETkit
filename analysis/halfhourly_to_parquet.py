"""Compact half-hourly and daily tables of two ICOS stations for the app (run once per new file).

    python analysis/halfhourly_to_parquet.py

Reads the Parquet files from icos_zip_to_parquet.py (not in git) and writes
docs/examples/data/halfhourly/<site>_{hh,day}.parquet (in git). The citation is in ``df.attrs["citation"]``.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import etkit as et

DATA = REPO / "docs" / "examples" / "data"
HH = ["tsurf", "tmean", "rh", "rn", "g", "pressure", "et_obs"]
MEAN = ["tmean", "rh", "rs", "rn", "g", "wind", "pressure", "precip", "co2", "ppfd", "et_obs", "et_obs_ebc"]
THA = dict(lat_deg=50.962597, lon=13.565333, elevation=388.0)
RUS = dict(lat_deg=50.865906, lon=6.4471445, elevation=106.0)
CITE = {
    "DE-Tha": "Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026). "
              "ETC L2 Fluxes from Tharandt, 2019-12-31–2026-08-31, ICOS RI, https://hdl.handle.net/11676/F22igefE9VGd6NvMWEEUpbUS; "
              "ETC L2 Meteosens from Tharandt, https://hdl.handle.net/11676/T6BDB6vk1ebUqqW-LmokEqgD "
              "(ICOS ETC L2 INTERIM release 2026-2, https://doi.org/10.18160/JX1S-VXZQ). ICOS CC BY 4.0 licence.",
    "DE-RuS": "Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., "
              "Kummer, S., Mattes, J. (2026). ETC L2 Fluxnet (half-hourly) from Selhausen Juelich, 2018-12-31–2026-08-31, "
              "ICOS RI, https://hdl.handle.net/11676/Lq3pJflCf5HZs-gm-b-W03q9. ICOS CC BY 4.0 licence.",
}


def tharandt():
    files = [DATA / f"ICOSETC_DE-Tha_{kind}_INTERIM_L2.parquet" for kind in ("FLUXES", "METEOSENS")]
    hh = et.forcing.icos.etc_l2_hh(*files, *THA.values(), wind_height=42.0)
    day = et.forcing.icos.etc_l2(*files, *THA.values(), wind_height=42.0)
    day["fapar"] = day.fapar.rolling(15, center=True, min_periods=5).median()
    return hh, day


def selhausen():
    hh = et.forcing.icos.fluxnet_hh(DATA / "ICOSETC_DE-RuS_FLUXNET_FLUXMET_HH_2019-2026_v1.3_r1.parquet", *RUS.values())
    by_day = hh.resample("D")
    day = by_day[MEAN].mean()
    day["tmax"], day["tmin"] = by_day.tmean.max(), by_day.tmean.min()
    return hh, day.where(by_day.tmean.count() >= 44)


if __name__ == "__main__":
    (DATA / "halfhourly").mkdir(exist_ok=True)
    for site, read, where in (("DE-Tha", tharandt, THA), ("DE-RuS", selhausen, RUS)):
        hh, day = read()
        day = day.drop(columns=day.filter(like="swc")).dropna(how="all")
        for kind, df in (("hh", hh[HH]), ("day", day)):
            df = df.astype("float32")
            df.attrs = {**{k: float(v) for k, v in et.forcing.site_attrs(**where).items()}, "name": site, "citation": CITE[site],
                        "licence": "CC BY 4.0", "changes": "subset of variables, units converted, daily values aggregated"}
            path = DATA / "halfhourly" / f"{site}_{kind}.parquet"
            df.to_parquet(path, compression="zstd", compression_level=15)
            print(path.name, df.shape, f"{path.stat().st_size / 1e6:.1f} MB")
