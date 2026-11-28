"""Load the datasets of *Mastering 'Metrics* from the book's official files.

Princeton University Press hosts one zip per table or figure on
https://www.masteringmetrics.com/resources/. ``read_data("ak91.dta")``
downloads the zip that holds the file (some files sit in a zip inside the
zip), keeps a copy under ``~/.cache/mastering-metrics-data`` (override with
``MM_CACHE``) and returns it as a DataFrame. Value labels and dates are not
converted, so variables keep the numbers Stata uses.

The Twinsburg twins data of Table 6.2 (``pubtwins.dta``) are hosted by
Princeton DataSpace behind a browser check. The loader takes the identical
data that the ``masteringmetrics`` R package ships
(github.com/jrnold/masteringmetrics) and writes them to ``pubtwins.dta`` in
the cache, so the do-files read the same file.

Run ``python mm_data.py`` once before the Stata do-files: it puts every
dataset in the cache, where ``stata/*.do`` look for them.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

PUP = "https://pup-assets.s3.amazonaws.com/public/resources/9780691152844/"
CACHE = Path(os.environ.get("MM_CACHE", Path.home() / ".cache" / "mastering-metrics-data"))

# dataset -> the book's zip that contains it
SOURCES = {
    "NHIS2009_clean.dta": "Chapter-1-Table-1-1.zip",
    "rand_initial_sample_2.dta": "Chapter-1-Tables-1-3-1-4.zip",
    "person_years.dta": "Chapter-1-Tables-1-3-1-4.zip",
    "annual_spend.dta": "Chapter-1-Tables-1-3-1-4.zip",
    "mdve.dta": "Chapter-3-Table-3-3.zip",
    "AEJfigs.dta": "Chapter-4-Table-4-1-Fig-4-2-4-4-4-5.zip",
    "banks.csv": "Chapter-5-Fig-5-1-5-2-5-3.zip",
    "deaths.dta": "Chapter-5-Tables-5-2-5-3.zip",
    "AA_small.dta": "Chapter-6-Table-6-3.zip",
    "ak91.dta": "Chapter-6-Tables-6-4-6-5-Fig-6-1-6-2.zip",
    "clark_martorell_cellmeans.dta": "Chapter-6-Fig-6-3-6-4.zip",
}
TWINS_RDA = "https://github.com/jrnold/masteringmetrics/raw/master/masteringmetrics/data/pubtwins.rda"


def _download(url: str, path: Path, tries: int = 4) -> None:
    """Download to a temporary name first, so an interrupted transfer leaves no file."""
    tmp = path.with_name(path.name + ".part")
    for attempt in range(tries):
        try:
            urllib.request.urlretrieve(url, tmp)
            tmp.replace(path)
            return
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def _find(archive: zipfile.ZipFile, name: str) -> bytes | None:
    """The bytes of ``name`` in ``archive``, looking inside nested zips too."""
    for member in archive.namelist():
        if member.startswith("__MACOSX") or member.endswith("/"):
            continue
        if Path(member).name == name:
            return archive.read(member)
    for member in archive.namelist():
        if member.lower().endswith(".zip") and not member.startswith("__MACOSX"):
            found = _find(zipfile.ZipFile(io.BytesIO(archive.read(member))), name)
            if found is not None:
                return found
    return None


def _fetch_twins(path: Path) -> None:
    import pyreadr  # only needed for Table 6.2

    rda = CACHE / "pubtwins.rda"
    if not rda.exists():
        _download(TWINS_RDA, rda)
    twins = pyreadr.read_r(str(rda))["pubtwins"]
    twins.to_stata(path, write_index=False, version=118)


def fetch(name: str) -> Path:
    """Download ``name`` into the cache once and return its path."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / name
    if path.exists():
        return path
    if name == "pubtwins.dta":
        _fetch_twins(path)
        return path
    zname = SOURCES[name]
    zpath = CACHE / "zips" / zname
    if not zpath.exists():
        zpath.parent.mkdir(parents=True, exist_ok=True)
        _download(PUP + zname, zpath)
    data = _find(zipfile.ZipFile(zpath), name)
    if data is None:
        raise FileNotFoundError(f"{name} not found in {zname}")
    path.write_bytes(data)
    return path


def read_data(name: str) -> pd.DataFrame:
    """Return the dataset ``name`` (e.g. ``"ak91.dta"``)."""
    path = fetch(name)
    if name.endswith(".csv"):
        return pd.read_csv(path)
    return pd.read_stata(path, convert_categoricals=False, convert_dates=False)


if __name__ == "__main__":
    for dataset in [*SOURCES, "pubtwins.dta"]:
        print(fetch(dataset))
