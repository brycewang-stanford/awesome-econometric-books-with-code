"""Load the data of Bogetoft and Otto, *Benchmarking with DEA, SFA, and R* (Springer, 2011).

The book's data sets ship in the authors' CRAN package Benchmarking, in its
``data/`` folder as ';'-separated ``.csv.gz`` files:

- ``charnes1981``: Program Follow Through, 70 school sites (Charnes, Cooper and Rhodes 1981);
- ``milkProd``: inputs and output of 108 Danish milk producers;
- ``norWood2004``: 113 Norwegian forestry farmers, 2004;
- ``pigdata``: inputs, outputs and prices of 248 pig producers that also grow crops;
- ``projekt``: accounting and production data of 101 milk producers.

They are downloaded from the GitHub mirror of CRAN at release 0.33
(``github.com/cran/Benchmarking``) once into ``~/.cache/dea-data`` (override
with ``DEA_CACHE``).

``read("milkProd")`` returns one data set as a pandas DataFrame, as R's
``data(milkProd)`` loads it (``read.table(..., header = TRUE, sep = ";")``);
text columns, which R turns into factors, are pandas categoricals here.

    python dea_data.py        # download everything once, write the CSV copies
                              # for the Stata reference runs and list the data sets

``sfa_sim()`` draws the simulated data of the ``sfa`` help page once with NumPy
(R's ``rnorm`` draws cannot be reproduced); ``write_csv()`` writes it and the
five data sets to ``<cache>/csv/`` for the do-files in ``stata/``.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

TAG = "0.33"
BASE = f"https://raw.githubusercontent.com/cran/Benchmarking/{TAG}/data/"
NAMES = ["charnes1981", "milkProd", "norWood2004", "pigdata", "projekt"]
CACHE = Path(os.environ.get("DEA_CACHE") or Path.home() / ".cache" / "dea-data")
SFA_SEED = 20110101  # OLS residuals of this draw are negatively skewed, as SFA needs


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    """The package's data sets."""
    return list(NAMES)


def path(name: str) -> Path:
    """The cached ``.csv.gz`` file of one data set, downloaded first if needed."""
    if name not in NAMES:
        raise KeyError(name)
    p = CACHE / f"{name}.csv.gz"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".part")
        tmp.write_bytes(_download(f"{BASE}{name}.csv.gz"))
        tmp.replace(p)
    return p


def fetch_all() -> None:
    """Download every data set (once)."""
    for name in NAMES:
        path(name)


def read(name: str) -> pd.DataFrame:
    """One data set as a pandas DataFrame; text columns are categoricals (R factors)."""
    d = pd.read_csv(path(name), sep=";", compression="gzip")
    for c in d.columns:
        if d[c].dtype == object or pd.api.types.is_string_dtype(d[c]):
            d[c] = d[c].astype("category")
    return d


def sfa_sim(seed: int = SFA_SEED) -> pd.DataFrame:
    """The simulated data of the ``sfa`` help page (``sfa.Rd``), drawn with NumPy.

    ``x1 = 1:50 + N(0, 10)``, ``x2 = 100 + N(0, 10)``,
    ``y = 0.5 + 1.5 x1 + 2 x2 + N(0, 1) - max(0, N(0, 1))``, n = 50, in the
    order R draws them.
    """
    rng = np.random.default_rng(seed)
    n = 50
    x1 = np.arange(1, n + 1) + rng.normal(0, 10, n)
    x2 = 100 + rng.normal(0, 10, n)
    v = rng.normal(0, 1, n)
    u = np.maximum(0, rng.normal(0, 1, n))
    y = 0.5 + 1.5 * x1 + 2 * x2 + v - u
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def write_csv() -> Path:
    """Write CSV copies (17 significant digits) for the Stata reference runs."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in NAMES:
        read(name).to_csv(out / f"{name}.csv", index=False, float_format="%.17g")
    sfa_sim().to_csv(out / "sfa_sim.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    print(f"CSV copies in {write_csv()}")
    for n in names():
        d = read(n)
        print(f"{n:12s} {d.shape[0]:5d} x {d.shape[1]}")
    print(f"{len(names())} data sets in {CACHE}")
