"""Compact daily Parquet files from the ICOS FLUXNET data (run once per new file).

    python docs/examples/src/flux_to_parquet.py

Reads the half-hourly Parquet files from icos_zip_to_parquet.py (not in git) and writes
docs/examples/data/flux/<site>_daily.parquet (in git). Site data and citation travel in
``df.attrs``: ``pd.read_parquet(...).attrs["citation"]``.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
import etkit as et

DATA = REPO / "docs" / "examples" / "data"
HANDLE = "https://hdl.handle.net/11676/"
SITES = {  # site: (file, latitude, longitude, elevation, citation)
    "DE-Tha": ("ICOS_DE-Tha_FLUXNET_FLUXMET_HH_1996-2026_v1.3_r1.parquet", 50.962597, 13.565333, 388.0,
               "Bernhofer, C., Eichelmann, U., Gruenwald, T., Hehn, M., Mauder, M., Moderow, U., Prasse, H. (2026). "
               f"Fluxnet Product from Tharandt, 1995-12-31–2026-12-31, FLUXNET, {HANDLE}agkg4IjFOYwLc3QUQilHQETb"),
    "SN-Dhr": ("EUF_SN-Dhr_FLUXNET_FLUXMET_HH_2010-2022_v1.3_r1.parquet", 15.40256, -15.43214, 50.0,
               "Ardo, J., Fensholt, R., Tagesson, T. (2026). Fluxnet Product from Dahra, 2010–2022, FLUXNET, "
               f"{HANDLE}D_q9W5eZjB6M9xzA7wvFGqfm"),
    "DE-RuS": ("ICOS_DE-RuS_FLUXNET_FLUXMET_HH_2011-2025_v1.3_r1.parquet", 50.865906, 6.4471445, 106.0,
               "Schmidt, M., Bagheri, S., Becker, N., Dolfus, D., Esser, O., Graf, A., Haustein, A., Kettler, M., "
               "Kummer, S., Mattes, J. (2026). Fluxnet Product from Selhausen Juelich, 2010-12-31–2025-12-31, "
               f"FLUXNET, {HANDLE}DF9wgec1dJdE4eC5Mogcrwvs"),
    "IT-Tor": ("ICOS_IT-Tor_FLUXNET_FLUXMET_HH_2008-2025_v1.3_r1.parquet", 45.84444, 7.578055, 2168.0,
               "Galvagno, M., Cremonese, E., Morra di Cella, U. (2026). Fluxnet Product from Torgnon, "
               f"2007-12-31–2025-12-31, FLUXNET, {HANDLE}UGDDZGl6KrAT9o8L3QoeVVWc"),
    "FR-FBn": ("ICOS_FR-FBn_FLUXNET_FLUXMET_HH_2008-2025_v1.3_r1.parquet", 43.24079, 5.67865, 436.0,
               "Simioni, G., Marloie, O., Martin - Saint Paul, N. (2026). Fluxnet Product from Font-Blanche, "
               f"2007-12-31–2025-12-31, FLUXNET, {HANDLE}bXhPfX781_zmtXAPwWbt74iR"),
}


def daily(hh):
    """Daily means (rates stay per day), T extremes and the share of measured half-hours."""
    out = hh.drop(columns="le_qc").resample("D").mean()
    out["tmax"], out["tmin"] = hh.tmean.resample("D").max(), hh.tmean.resample("D").min()
    out["le_measured"] = hh.le_qc.eq(0).resample("D").mean()
    out["rn_measured"] = hh.rn.notna().resample("D").mean()
    return out.loc[out.tmean.first_valid_index():out.tmean.last_valid_index()].dropna(axis=1, how="all").astype("float32")


if __name__ == "__main__":
    (DATA / "flux").mkdir(exist_ok=True)
    for site, (name, lat, lon, elevation, citation) in SITES.items():
        if not (DATA / name).exists():
            print(site, "skipped: no", name)
            continue
        df = daily(et.forcing.icos.fluxnet_hh(DATA / name, lat, lon, elevation))
        df.attrs = {k: float(v) if isinstance(v, (int, float)) else v for k, v in
                    et.forcing.site_attrs(lat, lon, elevation, name=site, source="ICOS Carbon Portal, FLUXNET product",
                                          citation=citation, licence="CC BY 4.0",
                                          changes="aggregated to daily values, subset of variables").items()}
        path = DATA / "flux" / f"{site}_daily.parquet"
        df.to_parquet(path, compression="zstd")
        print(site, df.shape, f"{path.stat().st_size / 1e6:.2f} MB")
