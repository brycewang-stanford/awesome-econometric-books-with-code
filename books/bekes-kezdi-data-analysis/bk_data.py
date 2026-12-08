"""Download the data of Békés & Kézdi, *Data Analysis for Business, Economics,
and Policy* (Cambridge University Press, 2021) once, from the book's OSF
repository (https://osf.io/7epdj/), into ``~/.cache/bekes-kezdi-data`` (or
``$BEKES_CACHE``).

Each file is pinned by its OSF id and SHA-256, so the scripts and the Stata
do-files read exactly the same bytes. Files are fetched on first use; run
``python bk_data.py`` to fetch them all (about 1.2 GB, most of it the airline
panel of Chapter 22).
"""

from __future__ import annotations

import hashlib
import http.client
import os
import sys
import urllib.request
from pathlib import Path

CACHE = Path(os.environ.get("BEKES_CACHE") or Path.home() / ".cache" / "bekes-kezdi-data")

# file name: (OSF id, SHA-256, size in bytes)
FILES = {
    "hotels-vienna.dta": ("dn8je", "613518663c25a87df184660ab79da90b02331d8d8b043e49d697926a2a54d175", 69842),
    "hotelbookingdata-vienna.csv": ("g5dmw", "06fae0a9021c1d6c1bf50ac4c14f3c6f34cbe3924c1baf1f49f63b8df03a550b", 83962),
    "epl_games.dta": ("tyjp8", "1f41319fd60a6a77ff099ea0e820cdfc61802b3829f71ee4928a4af4eaef762e", 174795),
    "epl_teams_games.dta": ("qzvx7", "280e6e45f7a3ff81c102a5d607de9d460874c959c78f07d52be56f28e406ed37", 359995),
    "football_managers.dta": ("w6uph", "a7e597680197614e59c34e55d5f398c67795cb0a24dfbf468026dbd9d43c8d08", 41842),
    "football_managers_workfile.dta": ("hycmg", "b6404645ac3f9f00e2ed131601b525e1ce69ca7f40f8d441b73ac3f5396281c5", 646095),
    "worldbank-immunization-panel.dta": ("ku4fd", "28ee4d03cf45a2069f8c1dacaf6fa3187cc88d72ca4a056dd537dfeb7e2beb31", 232742),
    "worldbank-immunization-continents.dta": ("d9k6v", "b1d9d91a441459a7e3ffeb52f656ceaa43a382e6d558766a21a71f7decf48c3f", 6187),
    "city-size-japan.csv": ("9mgep", "792f81f9b975d07d5ff376af0463379565202dbde768307ebac3b93863041c93", 7199),
    "hrs_height_income.dta": ("2bqsg", "ce3639604b2eb109ad12eac4ecef83491d26002b523e513f3b25600fd4ac4adc", 432731),
    "hotels-europe_price.dta": ("hz4gw", "6d286563185db87ec5b0f3dc09d9361fc962972d0542e9277896814e2cf9f4ac", 4443354),
    "hotels-europe_features.dta": ("j9mkf", "eec35d91e66f3d8d1ef7abcbd7ec9801ac860d86756d8b66c10577413fedd81f", 5752864),
    "wms_da_textbook.dta": ("gwfbk", "6517d5a40f71c105b25ebe227a48c62c84bbf0e80558d150d4a2f61e502e4575", 6799398),
    "wms_da_textbook-xsec.dta": ("qx4fn", "39dda280a563a0a5ae490d593205281aec071503833c244413a63c30869a4928", 4961698),
    "SP500_2006_16_data.dta": ("gds5t", "c814f25f9f184066ae3224591f10610ceeb1b9709de161183ce330ea4c6b91d4", 56774),
    "online_offline_ALL_clean.dta": ("wm6ge", "aa6650006f46d3dedd0df5dae42919c5f2e81961d1da0faa6898e2f192a829d8", 19158879),
    "worldbank-lifeexpectancy.dta": ("vxc67", "87512f4a9e7d55720ba43874ff64308bd8fdbd68532098167f7da512d77e5802", 238287),
    "morg-2014-emp.dta": ("rtmga", "563d409d391fa57c8b52d16f0486038fdd05be845fe042973d616f3283c5263f", 37035318),
    "share-health.csv": ("kbjzp", "25cc0c542afc71975604cb82030d57ca879d6d71fafb8b3f7faa4874f8b3ea5e", 23353607),
    "rainfall_australia.csv": ("kdva8", "4f3161c7580d90c87ffb6cb28325d5fc64697f77b551b2d6c3fd30f782624ef6", 381263),
    "electricity_resid_AZ.csv": ("wbef4", "e0f9ded00b90a0852c0d6fc29f30f2b3c01d02cec2bfd47c5d4abf488540de85", 2697),
    "climate_Phoenix_AZ.csv": ("g3tj7", "4fb136aa1b83201956f6caa742b83dba6542e0756ab3859a4f44de67c5771bce", 24181),
    "stock-prices-daily.dta": ("de8uc", "2f8c36280697509432834f75ae41d3651cb65072bc150add903ad51038951993", 120643),
    "used-cars_2cities_prep.dta": ("3zf8e", "7c3d902985cf72cba66000dde5cf2edb52cb1aaba499922e80d30b7fc7ec80b2", 113937),
    "airbnb_london_cleaned.csv": ("ey5p7", "f6c5b3783c5d291bd1e9a84054b90c618a027748920f0012fc83c5384f67af25", 35209075),
    "airbnb_hackney_workfile.csv": ("ywf4r", "75f0cfa893053fe1b0480709a6e25700c0999063f0f25b08c76361cda84e932e", 1025051),
    "homeprices-data-2000-2018.csv": ("n3jty", "efaf7c8b68899927fae190f423f1a9d4796066483ef09ad70d5866d4485d07d3", 13609),
    "swim_work.csv": ("jcxmk", "2d661ac359b7741e95ba071912095371cde08a04888a5c1c03b3ef00fd9eafc0", 38340),
    "food-health.dta": ("wtybg", "78c19eb6c92eab69856732e010b6721b81f7c2721ee50f30c403f6291bcb6592", 46197387),
    "wfh_tidy_person.dta": ("jrydb", "473a6ad4270fff8356068dfcdd241a500d706e2ec7fd3e68c2d293a2a0d991cb", 43100),
    "ab-test-summary.xlsx": ("mhybr", "f130fe54eab9b67c3f7c5da4afe0f3cc1cc908f56b29fb9ab5af9c81d7368682", 8206),
    "asia-industry_tidy.dta": ("3kd4c", "241454d6fb796fcd0c10eb431e7842882587c1941da4d56d3063f995b835c834", 483236),
    "haiti-earthquake-mod.dta": ("h5yjm", "f43f74d8119c9dd9bf992f8b2df25e9b828be31d84b5de9493b37b30758bdd6b", 1707521),
    "originfinal-panel.dta": ("zw2h9", "135308923a31fa2f0e40f8cb0a7e6d1db20eb4d370fd56f27930eaeb6d00ee5c", 862502964),
    "bisnode_firms_clean.csv": ("5be6x", "8ad1fafd6d047e272b73d5b9b70f2c50e50aa92855c66ee91a20c29980a5139e", 16864449),
}


def path(name: str) -> Path:
    """Local path of one data file, downloaded and checked on first use."""
    osf, sha, size = FILES[name]
    p = CACHE / name
    if p.exists() and p.stat().st_size == size:
        return p
    CACHE.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".part")
    url = f"https://osf.io/download/{osf}/"
    # A dropped connection can end the read early, with or without an error (the panel
    # file is 860 MB): a short download is tried again, and only a file of the
    # right size with another checksum means that the file on OSF changed.
    for attempt in range(3):
        print(f"downloading {name} from {url}", file=sys.stderr)
        h, got = hashlib.sha256(), 0
        try:
            with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as f:
                while chunk := r.read(1 << 20):
                    h.update(chunk)
                    f.write(chunk)
                    got += len(chunk)
        except (OSError, http.client.HTTPException) as exc:
            if attempt == 2:
                raise RuntimeError(f"{name}: download failed at {got} of {size} bytes: {exc}") from exc
        if got == size:
            break
        print(f"{name}: got {got} of {size} bytes, trying again", file=sys.stderr)
    if h.hexdigest() != sha:
        tmp.unlink()
        what = "OSF file changed" if got == size else f"download stopped at {got} of {size} bytes"
        raise RuntimeError(f"{name}: SHA-256 mismatch, {what}")
    tmp.replace(p)
    return p


def read(name: str, **kw):
    """Read one data file with pandas."""
    import pandas as pd

    p = path(name)
    if p.suffix == ".dta":
        df = pd.read_stata(p, convert_categoricals=False, **kw)
        # float storage is widened exactly; small integer types are widened
        # so that sums and products do not overflow
        for c in df.columns:
            if df[c].dtype == "float32":
                df[c] = df[c].astype("float64")
            elif str(df[c].dtype) in ("int8", "int16", "int32"):
                df[c] = df[c].astype("int64")
        return df
    if p.suffix == ".xlsx":
        return pd.read_excel(p, **kw)
    return pd.read_csv(p, **kw)


if __name__ == "__main__":
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(6) as pool:
        for n, p in zip(FILES, pool.map(path, FILES)):
            print(n, p)
