"""Random draws for the simulations of 陈强《计量经济学及Stata应用》(2nd ed.).

Stata's and NumPy's random-number generators differ, so the draws of every
simulation in the book are made once here, with fixed seeds, and written to
CSV files in the data cache (``~/.cache/cq2e-data``, see ``cq_data.py``).
The chapter scripts read them with ``read_sim`` and the Stata do-files with
``import delimited "$cq/<file>.csv", asdouble clear``, so both programs fit
the same numbers.

* ``sim_<name>.csv``: one sample, columns ``i`` (1..n) and the draws;
* ``mc_<name>.csv``: a Monte Carlo experiment, ``reps`` samples of ``n``
  stacked in order, columns ``rep``, ``i`` and the draws.

The values are written with nine significant digits; they are the data both
programs use, so the rounding does not affect the comparison. The book's
sample sizes and numbers of replications are kept.

Run ``python cq_sim.py`` once before the Stata do-files of chapters 4, 6
and 14.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from cq_data import CACHE

FMT = "%.9g"


def _draw(rng, dist, size):
    """``dist``: "uniform" (runiform()), "normal" (rnormal()), ("normal", mean, sd)
    (rnormal(mean, sd)) or ("chi2", df) (rchi2(df))."""
    if dist == "uniform":
        return rng.random(size)
    if dist == "normal":
        return rng.standard_normal(size)
    if isinstance(dist, tuple) and dist[0] == "normal":
        return dist[1] + dist[2] * rng.standard_normal(size)
    if isinstance(dist, tuple) and dist[0] == "chi2":
        return rng.chisquare(dist[1], size)
    raise ValueError(dist)


def sim_csv(name: str, n: int, columns: dict, seed: int) -> Path:
    """One sample of ``n`` draws per column, written once."""
    out = CACHE / f"sim_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        data = {"i": np.arange(1, n + 1)}
        for col, dist in columns.items():
            data[col] = _draw(rng, dist, n)
        pd.DataFrame(data).to_csv(out, index=False, float_format=FMT)
    return out


def mc_csv(name: str, n: int, columns: dict, seed: int, reps: int) -> Path:
    """``reps`` samples of ``n`` draws per column, stacked by replication, written once."""
    out = CACHE / f"mc_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        data = {"rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps)}
        for col, dist in columns.items():
            data[col] = _draw(rng, dist, reps * n)
        tmp = out.with_suffix(".tmp")
        pd.DataFrame(data).to_csv(tmp, index=False, float_format=FMT)
        tmp.rename(out)
    return out


SIMULATIONS = {
    # 4.9: set obs 20; x = rnormal(3,4); e = rnormal(0,9)
    "sim_ch04_ols": lambda: sim_csv("ch04_ols", 20, {"x": ("normal", 3, 4), "e": ("normal", 0, 9)}, 10101),
    # 6.4: 10,000 samples of 30 draws of runiform()
    "mc_ch06_mean": lambda: mc_csv("ch06_mean", 30, {"x": "uniform"}, 101, 10000),
    # 6.11: 10,000 samples of x = rchi2(1), c = rchi2(10) (y = 1 + 2x + c - 10), n = 20, 100, 1000
    "mc_ch06_chi2_20": lambda: mc_csv("ch06_chi2_20", 20, {"x": ("chi2", 1), "c": ("chi2", 10)}, 10120, 10000),
    "mc_ch06_chi2_100": lambda: mc_csv("ch06_chi2_100", 100, {"x": ("chi2", 1), "c": ("chi2", 10)}, 10121, 10000),
    "mc_ch06_chi2_1000": lambda: mc_csv("ch06_chi2_1000", 1000, {"x": ("chi2", 1), "c": ("chi2", 10)}, 10122,
                                        10000),
    # 14.4: 1,000 random walks of 1,000 steps (eps = rnormal())
    "mc_ch14_randwalk": lambda: mc_csv("ch14_randwalk", 1000, {"eps": "normal"}, 10101, 1000),
    # 14.4: spurious regression, two independent walks of 10,000 steps (u, v = rnormal())
    "sim_ch14_spurious": lambda: sim_csv("ch14_spurious", 10000, {"u": "normal", "v": "normal"}, 1234),
}


def read_sim(name: str) -> pd.DataFrame:
    """The draws ``name`` ("sim_ch04_ols", "mc_ch06_mean", ...), made on first use."""
    path = SIMULATIONS[name]()
    return pd.read_csv(path, float_precision="round_trip")


def simulations() -> None:
    for make in SIMULATIONS.values():
        print(make())


if __name__ == "__main__":
    simulations()
