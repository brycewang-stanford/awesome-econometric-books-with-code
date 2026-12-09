"""Load the data of Guo and Fraser, *Propensity Score Analysis* (2nd ed., SAGE, 2015).

The book's support site at the UNC School of Social Work
(https://ssw.unc.edu/psa/) publishes the Stata data of chapters 3-11 as one
zip file per chapter. This module downloads them once into
``~/.cache/psa-data`` (override with ``PSA_CACHE``) and unpacks each into its
own folder, ``<cache>/ch<N>/``, because some file names recur in several
chapters with different contents.

A data set is named ``ch<N>/<file stem>``, e.g. ``ch4/chpt4_1``:

    from psa_data import read, names
    df = read("ch4/chpt4_1")         # Section 4.4.1, the treatment-effect model
    [n for n in names() if n.startswith("ch5/")]

``.dta`` files are read as Stata reads them. ``.dat`` and ``.raw`` files are
plain text without names (comma- or blank-separated); their columns are named
``v1``, ``v2``, ... as Stata's ``infile`` would name them. Most of the files
of chapters 4 and 8 are the 50 multiple imputations of one data set each
(``g3ragg1`` ... ``g3ragg50``, ``g4aca1`` ... ``g5scom50``).

The zip archives also hold two Windows plug-ins for Stata's ``boost`` command
(``boost32.dll``, ``boost64.dll``); they are not data and are not unpacked.

``python psa_data.py`` downloads everything, writes the shared bootstrap
resamples (``boot_counts``) and random sort orders (``sort_keys``) for the
Stata reference run and lists the data sets.
"""

from __future__ import annotations

import io
import os
import re
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://ssw.unc.edu/wp-content/uploads/sites/509/2020/12/"
CHAPTERS = range(3, 12)
CACHE = Path(os.environ.get("PSA_CACHE", Path.home() / ".cache" / "psa-data"))
DATA = (".dta", ".dat", ".raw")


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=900) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(3 ** attempt)
    raise RuntimeError("unreachable")


def _fetch_chapter(n: int) -> None:
    folder = CACHE / f"ch{n}"
    if (folder / ".done").exists():
        return
    folder.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(_download(f"{BASE}PSA-Chapter{n}-data.zip"))) as z:
        for info in z.infolist():
            name = Path(info.filename).name
            if info.is_dir() or "__MACOSX" in info.filename or not name.lower().endswith(DATA):
                continue
            (folder / name).write_bytes(z.read(info))
    (folder / ".done").touch()


def fetch_all() -> None:
    """Download and unpack every chapter's zip file (once)."""
    for n in CHAPTERS:
        _fetch_chapter(n)


def names() -> list[str]:
    fetch_all()
    out = []
    for n in CHAPTERS:
        files = sorted((CACHE / f"ch{n}").iterdir(),
                       key=lambda p: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", p.stem)])
        out += [f"ch{n}/{p.stem}" for p in files if p.suffix.lower() in DATA]
    return out


def path(name: str) -> Path:
    chapter, _, stem = name.partition("/")
    if not chapter.startswith("ch") or not chapter[2:].isdigit() or int(chapter[2:]) not in CHAPTERS:
        raise KeyError(f"unknown data set {name!r}; names look like 'ch4/chpt4_1'")
    _fetch_chapter(int(chapter[2:]))
    for ext in DATA:
        p = CACHE / chapter / f"{stem}{ext}"
        if p.exists():
            return p
    raise KeyError(f"unknown data set {name!r}; see names()")


def read(name: str) -> pd.DataFrame:
    """A data set as a DataFrame (``.dta``: value labels not applied)."""
    p = path(name)
    if p.suffix == ".dta":
        return pd.read_stata(p, convert_categoricals=False)
    first = p.read_text(errors="replace").splitlines()[0]
    sep = "," if "," in first else r"\s+"
    d = pd.read_csv(p, sep=sep, header=None, engine="python")
    d.columns = [f"v{j + 1}" for j in range(d.shape[1])]
    return d


# Bootstrap resamples shared by the chapter scripts and the Stata reference
# run: Stata and NumPy draw different random numbers, so the resamples are
# drawn once here (fixed seed) and Stata reads them from <cache>/boot/.
BOOT = {"ch9_1": ("ch9/ch9data1", 50, 9041), "ch9_2": ("ch9/cds_pcss97", 50, 9042)}


def boot_counts(key: str) -> pd.DataFrame:
    """How often each row is drawn in each bootstrap resample (rows x reps, columns f1, f2, ...)."""
    name, reps, seed = BOOT[key]
    n = len(read(name))
    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n, np.full(n, 1 / n), size=reps).T
    return pd.DataFrame(counts, columns=[f"f{r + 1}" for r in range(reps)])


def write_boot() -> None:
    """Write the bootstrap counts as CSV for the Stata reference run."""
    (CACHE / "boot").mkdir(parents=True, exist_ok=True)
    for key in BOOT:
        boot_counts(key).to_csv(CACHE / "boot" / f"{key}.csv", index=False)


# Random sort orders for greedy matching (``generate x=uniform()``, ``sort x``
# before ``psmatch2 ..., noreplacement descending``). The book draws them
# without a seed; here they are drawn once (fixed seed) as integer ranks, one
# column per matching run, and Stata reads them from <cache>/sort/.
SORT = {
    "ch5_1": ("ch5/chpt5_1", ["k1", "k2", "k5", "k6", "k9", "k10"], 5081),
    "ch5_pros": ("ch5/cccpros57", ["k"], 5085),
    "ch5_ragg": ("ch5/cccragg24", ["k"], 5086),
}


def sort_keys(key: str) -> pd.DataFrame:
    """A random permutation of the rows (ranks 1..n) for each run, in the file's row order."""
    name, cols, seed = SORT[key]
    n = len(read(name))
    rng = np.random.default_rng(seed)
    return pd.DataFrame({c: rng.permutation(n) + 1 for c in cols})


def write_sort() -> None:
    """Write the sort orders as CSV for the Stata reference run."""
    (CACHE / "sort").mkdir(parents=True, exist_ok=True)
    for key in SORT:
        sort_keys(key).to_csv(CACHE / "sort" / f"{key}.csv", index=False)


if __name__ == "__main__":
    fetch_all()
    write_boot()
    write_sort()
    all_names = names()
    for n in all_names:
        d = read(n)
        print(f"{n:24s} {d.shape[0]:>7d} x {d.shape[1]}")
    print(f"{len(all_names)} data sets in {CACHE}")
