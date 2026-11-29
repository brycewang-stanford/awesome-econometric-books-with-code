"""Load the NHEFS data of Hernan and Robins, *Causal Inference: What If*.

The authors publish ``nhefs.dta`` and the Stata code (by Eleanor Murray) on
https://miguelhernan.org/whatifbook. ``read_data()`` downloads the file once
into ``~/.cache/whatif-data`` (override with ``WHATIF_CACHE``) and returns it
as a DataFrame; numeric columns are ``float64``.

The bootstrap programs of the book resample with Stata's random-number
generator. Here the resamples are drawn once with fixed seeds and written to
CSV (``rep, i, seqn``); both programs read the same draws, so every bootstrap
replication is the same data set. Run ``python whatif_data.py`` once before
the do-files.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

URL = "https://miguelhernan.org/s/nhefs.dta"
CACHE = Path(os.environ.get("WHATIF_CACHE", Path.home() / ".cache" / "whatif-data"))

# name: (replications, seed). The reps are the ones in the book's code.
BOOT = {"ch13": (10, 1304), "ch15": (500, 1504), "ch17_ipw": (10, 1703), "ch17_gf": (10, 1704)}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=120) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def fetch() -> Path:
    path = CACHE / "nhefs.dta"
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(_download(URL))
    return path


def read_data() -> pd.DataFrame:
    df = pd.read_stata(fetch(), convert_categoricals=False, convert_dates=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def boot_csv(name: str) -> Path:
    """Resampled ids of the bootstrap ``name``: N draws with replacement from
    the 1,629 subjects, ``reps`` times."""
    reps, seed = BOOT[name]
    out = CACHE / f"boot_{name}.csv"
    if not out.exists():
        seqn = read_data().seqn.to_numpy()
        n = len(seqn)
        rng = np.random.default_rng(seed)
        draws = np.concatenate([rng.choice(seqn, size=n, replace=True) for _ in range(reps)])
        pd.DataFrame({"rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps),
                      "seqn": draws.astype(int)}).to_csv(out, index=False)
    return out


def boot_samples(name: str, data: pd.DataFrame):
    """Yield the resampled data sets of ``name``; column ``newseqn`` numbers the
    draws (Stata's ``idcluster``)."""
    draws = pd.read_csv(boot_csv(name))
    indexed = data.set_index("seqn", drop=False)
    for _, d in draws.groupby("rep", sort=True):
        yield indexed.loc[d.seqn.to_numpy()].assign(newseqn=d.i.to_numpy()).reset_index(drop=True)


if __name__ == "__main__":
    print(fetch())
    for key in BOOT:
        print(boot_csv(key))
