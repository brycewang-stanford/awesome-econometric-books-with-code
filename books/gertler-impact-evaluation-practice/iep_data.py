"""Load the data of Gertler, Martinez, Premand, Rawlings and Vermeersch, *Impact Evaluation in Practice* (2nd ed., World Bank, 2016).

The book's applied case is the Health Insurance Subsidy Program (HISP), a
fictional program evaluated with simulated household data, ``evaluation.dta``
(one row per household and survey round). The World Bank published it with
its Stata do-file on the book's page (``HISP.zip``, ``Technical-Companion.zip``);
those links are now dead. Lukas F. Beiser-McGrath's R version of the case,
https://lfbeisermcgrath.github.io/rimpactevaluation/, keeps a copy of
``evaluation.dta`` and a table of its variables (``variable_desc.csv``) in
its GitHub repository, lfbeisermcgrath/rimpactevaluation; this module takes
them from there, at a fixed commit, into ``~/.cache/iep-data`` (override with
``IEP_CACHE``). His ``evaluation.dta`` is byte-identical to the one in the
Wayback Machine's copy of the World Bank's ``Technical-Companion.zip``
(SHA-256 473ab8f4...fe24dc4).

    from iep_data import read
    df = read("evaluation")

``python iep_data.py`` downloads everything, lists the data sets and writes
the random draws the Stata reference runs read (``write_csv``).
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "e6491a1950faa7c128f5da2f3d379f82245321d1"
BASE = f"https://raw.githubusercontent.com/lfbeisermcgrath/rimpactevaluation/{COMMIT}/data/"
CACHE = Path(os.environ.get("IEP_CACHE", Path.home() / ".cache" / "iep-data"))

DATASETS = {
    "evaluation": ("evaluation.dta", "HISP case: households by survey round (baseline, follow-up)"),
    "variable_desc": ("variable_desc.csv", "Names and descriptions of the variables of evaluation.dta"),
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(3 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    if name not in DATASETS:
        raise KeyError(f"unknown data set {name!r}; see names()")
    file = DATASETS[name][0]
    p = CACHE / file
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + file))
    return p


def fetch_all() -> None:
    """Download every data set (once)."""
    for name in DATASETS:
        path(name)


def read(name: str) -> pd.DataFrame:
    p = path(name)
    if p.suffix == ".dta":
        return pd.read_stata(p, convert_categoricals=False)
    return pd.read_csv(p)


def write_csv() -> None:
    """Write the random draws of the matching chapter for the Stata runs.

    ``<cache>/csv/match_u.csv``: the random sort order before ``psmatch2``
    (household, u); ``<cache>/csv/boot.csv``: the bootstrap resamples (rep,
    position, household drawn), both drawn in NumPy with fixed seeds by
    ``iepfit``. The chapter scripts draw the same numbers themselves and never
    read these files.
    """
    from iepfit import BOOT_REPS, boot_draws, match_order, wide

    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    w = match_order(wide())
    w[["household_identifier", "u"]].astype({"household_identifier": int}).to_csv(out / "match_u.csv", index=False, float_format="%.17g")
    idx = boot_draws(len(w))
    hh = w["household_identifier"].to_numpy()[idx]
    pd.DataFrame({
        "rep": np.repeat(np.arange(1, BOOT_REPS + 1), len(w)),
        "pos": np.tile(np.arange(1, len(w) + 1), BOOT_REPS),
        "household_identifier": hh.ravel().astype(int),
    }).to_csv(out / "boot.csv", index=False)


if __name__ == "__main__":
    fetch_all()
    write_csv()
    for n in names():
        d = read(n)
        print(f"{n:14s} {d.shape[0]:>7d} x {d.shape[1]:<3d} {DATASETS[n][1]}")
    print(f"data in {CACHE}")
