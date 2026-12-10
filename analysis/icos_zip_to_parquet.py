"""Half-hourly Parquet files from the ICOS downloads, so that the zips can be deleted.

    python analysis/icos_zip_to_parquet.py

Turns each docs/examples/data/{ICOS,EUF}*.zip into <same name>.parquet (not in git). All rows and
original column names are kept, as float32 with -9999 as NaN. Left out: the USTAR-threshold and
uncertainty variants of NEE, RECO and GPP (the *_REF series and their QC stay). The citation comes from the
ICOS portal, found by the file's hash: ``pd.read_parquet(...).attrs["citation"]``.
"""
import base64
import hashlib
import io
import json
import re
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "docs" / "examples" / "data"
CARBON_VARIANT = re.compile(r"(NEE|RECO|GPP)_(?!.*REF(_QC)?$)")


def convert(path):
    z = zipfile.ZipFile(path)
    inner = [n for n in z.namelist() if n.endswith(".zip")]   # some downloads wrap the data zip
    content = z.read(inner[0]) if inner else path.read_bytes()
    digest = hashlib.sha256(content).digest()
    pid = base64.urlsafe_b64encode(digest).decode()[:24]      # = the ICOS object id, so also an integrity check
    request = urllib.request.Request(f"https://meta.icos-cp.eu/objects/{pid}", headers={"Accept": "application/json"})
    meta = json.load(urllib.request.urlopen(request, timeout=60))
    z = zipfile.ZipFile(io.BytesIO(content))
    name = [n for n in z.namelist() if n.endswith(".csv")][0]
    df = pd.read_csv(z.open(name), usecols=lambda c: not CARBON_VARIANT.match(c), na_values=[-9999], low_memory=False)
    floats = df.select_dtypes("float64").columns
    df[floats] = df[floats].astype("float32")
    authors, rest = re.match(r"(.*?)( \(\d{4}\).*)", meta["references"]["citationString"]).groups()
    unique = dict.fromkeys(re.findall(r"([^,]+, [^,]+)(?:, |$)", authors))   # the portal lists some people twice
    df.attrs = {"citation": ", ".join(a.strip(" ,") for a in unique) + rest, "licence": "CC BY 4.0", "source": f"https://meta.icos-cp.eu/objects/{pid}",
                "file": meta["fileName"], "changes": "Parquet, float32; NEE/RECO/GPP uncertainty variants left out"}
    return df


if __name__ == "__main__":
    for path in sorted([*DATA.glob("ICOS*.zip"), *DATA.glob("EUF*.zip")]):
        out = path.with_suffix(".parquet")
        if out.exists():
            continue
        df = convert(path)
        floats = list(df.select_dtypes("float32").columns)
        df.to_parquet(out, compression="zstd", compression_level=9, index=False, use_dictionary=False,
                      use_byte_stream_split=floats)
        print(f"{out.name}: {df.shape}, {path.stat().st_size / 1e6:.0f} -> {out.stat().st_size / 1e6:.0f} MB")
