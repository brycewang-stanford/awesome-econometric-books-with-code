"""Bootstrap resamples shared by the StatsPAI scripts and the Stata do-files.

Stata's and NumPy's random-number generators differ, so the resamples of
every bootstrap in the book are drawn once here, with a fixed seed, and
written to the data cache (``~/.cache/mma-data``, see ``mma_data.py``) as
frequency weights: ``boot_<name>.csv`` has one row per observation (in the
data's order) and one column ``w1 ... wR`` per replication, the number of
times the observation is drawn. Stata fits ``[fweight=w`r']``; the scripts
repeat the rows (``np.repeat``), which is the same sample. The book's
numbers of replications are kept.

Run ``python mma_sim.py`` once before the Stata do-files; the chapter
scripts call the same functions, which draw only when the file is missing.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from mma_data import CACHE


def boot_counts(name: str, n: int, reps: int, seed: int, clusters=None) -> pd.DataFrame:
    """Frequency weights of ``reps`` bootstrap resamples of ``n`` observations.

    With ``clusters`` (an array of cluster ids, one per observation), whole
    clusters are drawn (a pairs cluster bootstrap): every observation of a
    cluster drawn k times gets weight k.
    """
    out = CACHE / f"boot_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        w = np.empty((n, reps), dtype=np.int64)
        if clusters is None:
            for r in range(reps):
                w[:, r] = np.bincount(rng.integers(0, n, n), minlength=n)
        else:
            ids, inv = np.unique(np.asarray(clusters), return_inverse=True)
            g = len(ids)
            for r in range(reps):
                w[:, r] = np.bincount(rng.integers(0, g, g), minlength=g)[inv]
        pd.DataFrame(w, columns=[f"w{r + 1}" for r in range(reps)]).to_csv(out, index=False)
    return pd.read_csv(out)


def mc_draws(name: str, reps: int, n: int, columns, seed: int) -> pd.DataFrame:
    """A Monte Carlo experiment: ``reps`` samples of ``n`` draws per column,
    stacked in order; columns ``rep``, ``i`` and the draws (``mc_<name>.csv``,
    nine significant digits: the data both programs use). ``columns`` is a
    list of names (standard normal draws) or a dict name -> "normal" |
    "uniform"."""
    out = CACHE / f"mc_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        data = {"rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps)}
        dists = columns if isinstance(columns, dict) else {c: "normal" for c in columns}
        for col, dist in dists.items():
            data[col] = rng.standard_normal(reps * n) if dist == "normal" else rng.random(reps * n)
        pd.DataFrame(data).to_csv(out, index=False, float_format="%.9g")
    return pd.read_csv(out)


def resample(data: pd.DataFrame, weights: pd.Series) -> pd.DataFrame:
    """The bootstrap sample with these frequency weights (rows in data order)."""
    return data.loc[data.index.repeat(np.asarray(weights, dtype=int))].reset_index(drop=True)


def _mom_ids():
    from mma_data import read
    return read("MOM.dat", names="lnhr lnwg kids ageh agesq disab id year".split()).id


def _pat_ids():
    return np.repeat(np.arange(1, 347), 5)


def _vietnam_ids(which):
    from mma_data import read
    d = read(f"vietnam_ex{which}.dta")
    cols = (["lhhex12m", "lhhexp1", "age", "sex", "hhsize", "farm", "comped98"] if which == 1 else
            ["PHARVIS", "lnhhinc", "HLTHINS", "SEX", "AGE", "MARRIED", "ILLDAYS", "ACTDAYS", "INJDUM",
             "ILLDUM", "COMPED98"])
    return d.dropna(subset=cols).commune


# name: (number of observations, replications, seed[, cluster ids loader])
DRAWS = {
    "ch04_sqreg": (5006, 200, 10101),
    "ch07_probit": (40, 999, 10105),
    "ch11_ereg": (50, 999, 20001),
    "ch21_mom": (5320, 500, 10001, _mom_ids),
    "ch21_be": (532, 200, 10002),
    "ch23_pat": (1730, 500, 10003, _pat_ids),
    "ch24_ols": (5006, 500, 10004, lambda: _vietnam_ids(1)),
    "ch24_pois": (27765, 50, 10005, lambda: _vietnam_ids(2)),
}
# name: (replications, observations, columns, seed)
MC = {
    "ch07_probit": (10000, 40, ["x", "e"], 10101),
    "ch12_msl": (100, 100, {"uu": "uniform", "ee": "normal"}, 10101),
    "ch12_integration": (1, 1000000, ["x"], 10101),
    "ch26_logit": (1000, 1000, {"xstar": "uniform", "z": "normal", "u": "uniform"}, 10101),
}


if __name__ == "__main__":
    for name, spec in DRAWS.items():
        boot_counts(name, *spec[:3], clusters=spec[3]() if len(spec) > 3 else None)
    for name, spec in MC.items():
        mc_draws(name, *spec)
    print(CACHE, len(DRAWS), "bootstrap draws,", len(MC), "Monte Carlo experiments")
