"""Load the data of Hayashi, *Econometrics* (Princeton University Press, 2000).

Two sources, both downloaded once into ``~/.cache/hayashi-data`` (override
with ``HAYASHI_CACHE``):

- Lachlan Deer's R package hayashir (https://github.com/lachlandeer/hayashir,
  MIT licence, pinned at a commit) has the data of the empirical exercises
  as CSV files with variable names (``data-raw/<name>.csv``). ``read(name)``
  reads these.
- Hayashi's own zip of the same data, linked from his page
  https://sites.google.com/view/fumio-hayashis-hp/hayashi-econometrics
  (a Google Drive file): text files without variable names (``NERLOVE.ASC``
  ...) and Excel copies, one folder per chapter. ``author_dir()`` unpacks it
  and returns the folder, for checking hayashir against the original.

    from hy_data import read, names
    df = read("nerlove")       # Chapter 1, Nerlove (1963) electricity cost data

``python hy_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

HAYASHIR = ("https://raw.githubusercontent.com/lachlandeer/hayashir/"
            "753b146eaea0686b628df77e0fe98b2f98fb7987/data-raw/")
AUTHOR_ZIP = "https://drive.google.com/uc?export=download&id=1gDPwbpcnGYFoWBwmBDvN3M2KWunSL8Sf"
CACHE = Path(os.environ.get("HAYASHI_CACHE") or Path.home() / ".cache" / "hayashi-data")

# data set -> (chapter of the empirical exercise, file in Hayashi's zip)
DATASETS = {
    "nerlove": (1, "ch1/NERLOVE.ASC"),
    "mishkin": (2, "ch2/MISHKIN.ASC"),
    "griliches": (3, "ch3/GRILIC.ASC"),
    "greene": (4, "ch4/GREENE.ASC"),
    "pwt": (5, "ch5/SUM_HES.ASC"),
    "dm": (6, "ch6/DM.ASC"),
    "pound": (6, "ch6/POUND.ASC"),
    "yen": (6, "ch6/YEN.ASC"),
    "lothiantaylor": (9, "ch9/LT.ASC"),
    "moneydemand": (10, "ch10/MPYR.ASC"),
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=300) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    """hayashir's CSV of data set ``name``, downloaded on first use."""
    if name not in DATASETS:
        raise KeyError(f"{name!r}: not one of {names()}")
    p = CACHE / "hayashir" / f"{name}.csv"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(HAYASHIR + f"{name}.csv"))
    return p


def author_dir() -> Path:
    """Hayashi's own data zip, unpacked: ``<cache>/author/ch1/NERLOVE.ASC`` ..."""
    out = CACHE / "author"
    marker = out / ".done"
    if not marker.exists():
        out.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(AUTHOR_ZIP))) as z:
            for info in z.infolist():
                rel = info.filename.removeprefix("data/")
                if info.is_dir() or "__MACOSX" in rel or Path(rel).name.startswith("."):
                    continue
                target = out / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(z.read(info))
        marker.touch()
    return out


def fetch_all() -> None:
    for name in names():
        path(name)
    author_dir()


def read(name: str) -> pd.DataFrame:
    """Data set ``name`` with hayashir's variable names."""
    d = pd.read_csv(path(name))
    if name in ("dm", "pound", "yen"):
        d["date"] = pd.to_datetime(d["date"])
    return d


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        print(f"ch{DATASETS[name][0]:<3d} {name:14s} {d.shape[0]:6d} x {d.shape[1]:3d}")
    print(f"data in {CACHE}")
