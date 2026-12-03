"""Random draws shared by the Python scripts and the Stata do-files.

Stata and NumPy draw different random numbers, so every simulation, random
sample split, bootstrap and cross-validation fold of the book is drawn once
here, with a fixed seed, and written as CSV into ``$BEKES_CACHE/sim``. The
chapter scripts call :func:`draws` (which makes the file if it is missing);
the do-files read the same files, so run ``python bk_sim.py`` before them.
The book's sample sizes and numbers of replications are kept.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from bk_data import CACHE, read

SIM = CACHE / "sim"


def _ch03_distributions() -> pd.DataFrame:
    # ch03-distributions.do: 100,000 draws of each distribution
    rng = np.random.default_rng(16460)
    n = 100_000
    rnormal = rng.normal(0, 1, n)
    return pd.DataFrame({
        "bernoulli": rng.binomial(1, 0.7, n),
        "rbinomial": rng.binomial(20, 0.4, n),
        "runif": rng.uniform(0, 1, n),
        "rnormal": rnormal,
        "lognormal": np.exp(rnormal),
    })


def _rows(n_rows: int, size: int, reps: int, replace: bool, seed: int) -> pd.DataFrame:
    """``reps`` samples of ``size`` row numbers (1-based) out of ``n_rows``:
    one sample per row, columns i1, i2, ..."""
    rng = np.random.default_rng(seed)
    if replace:
        idx = rng.integers(0, n_rows, size=(reps, size))
    else:
        idx = np.stack([rng.choice(n_rows, size, replace=False) for _ in range(reps)])
    return pd.DataFrame((idx + 1).astype("int16"), columns=[f"i{j}" for j in range(1, size + 1)])


def _ch05_samples500() -> pd.DataFrame:
    # ch05: 10,000 samples of 500 days out of the 2,519 (sample 500, count)
    return _rows(2519, 500, 10_000, False, 573164)


def _ch05_samples1000() -> pd.DataFrame:
    return _rows(2519, 1000, 10_000, False, 573165)


def _ch05_bootstrap() -> pd.DataFrame:
    # ch05: 10,000 bootstrap samples of the 2,519 days (bsample)
    return _rows(2519, 2519, 10_000, True, 573166)


def _ch07_ols() -> pd.DataFrame:
    # ch07-ols-simulation.do: 100 draws, y = 2 + 0.5 x + u, x ~ U(0, 4), u ~ N(0, 0.7^2)
    rng = np.random.default_rng(1458)
    x = rng.uniform(0, 4, 100)
    return pd.DataFrame({"x": x, "y": 2 + 0.5 * x + rng.normal(0, 0.7, 100)})


def _ch09_bootstrap() -> pd.DataFrame:
    # ch09-earnings-inference.do: bootstrap, reps(1000) of the 281 market research analysts
    return _rows(281, 281, 1000, True, 201711)


def _ch12_series() -> pd.DataFrame:
    # ch12-randomwalk-simul.do: five random walks of 100 periods, N(0, 1) steps;
    # ch12-serialcorr-simul.do: 100 periods of N(0, 0.5^2) shocks for the
    # serially uncorrelated series (u1) and the AR(1) with rho = 0.8 (u2)
    rng = np.random.default_rng(201806)
    df = pd.DataFrame({f"e{i}": rng.normal(0, 1, 100) for i in range(1, 6)})
    df["u1"] = rng.normal(0, 0.5, 100)
    df["u2"] = rng.normal(0, 0.5, 100)
    return df


def _folds(n_rows: int, k: int, seed: int) -> pd.DataFrame:
    """A cross-validation fold (1..k) for each row of a raw data file: a
    random permutation of the rows dealt out in turn, so the folds stay
    about equal in size after the rows are filtered."""
    rng = np.random.default_rng(seed)
    fold = np.empty(n_rows, dtype=int)
    fold[rng.permutation(n_rows)] = np.arange(n_rows) % k + 1
    return pd.DataFrame({"rowid": np.arange(1, n_rows + 1), "fold": fold})


def _ch13_folds() -> pd.DataFrame:
    # ch13-used-cars.do: crossfold ..., k(4) on the Chicago cars
    # (one fold per row of used-cars_2cities_prep.dta)
    return _folds(549, 4, 1505)


def _ch14_airbnb() -> pd.DataFrame:
    # ch14-airbnb-prediction.do: a uniform draw per Hackney listing for the
    # 20% holdout set (u_holdout) and one for the five folds of the work set
    # (u_fold); keyed by listing id
    ids = read("airbnb_london_cleaned.csv", usecols=["id", "neighbourhood_cleansed"])
    ids = np.sort(ids.loc[ids["neighbourhood_cleansed"] == "Hackney", "id"].to_numpy())
    rng = np.random.default_rng(6411554)
    return pd.DataFrame({"id": ids, "u_holdout": rng.uniform(size=len(ids)), "u_fold": rng.uniform(size=len(ids))})


def _ch15_split() -> pd.DataFrame:
    # ch15-used-cars-cart.R: a 70% training sample (set.seed(20180122); sample());
    # a uniform draw per row of used-cars_2cities_prep.dta, the training
    # sample is the 70% with the smallest draws
    rng = np.random.default_rng(20180122)
    return pd.DataFrame({"rowid": np.arange(1, 550), "u": rng.uniform(size=549)})


def _ch17_firms() -> pd.DataFrame:
    # ch17-predicting-firm-exit.R: the 80% training sample (createDataPartition)
    # and the five folds of caret's trainControl(method = "cv"); a uniform
    # draw per firm for each, keyed by comp_id
    ids = np.sort(read("bisnode_firms_clean.csv", usecols=["comp_id"])["comp_id"].to_numpy())
    rng = np.random.default_rng(13505)
    return pd.DataFrame({"comp_id": ids, "u_split": rng.uniform(size=len(ids)), "u_fold": rng.uniform(size=len(ids))})


def _ch24_pseudo() -> pd.DataFrame:
    # ch24-football-manager-replace.do: runiform() to pick one pseudo-intervention
    # per team-season; one draw per row of football_managers_workfile.dta
    rng = np.random.default_rng(27845)
    return pd.DataFrame({"rowid": np.arange(1, 8361), "u": rng.uniform(size=8360)})


# name: (maker, format); large integer tables are kept as .dta
MAKERS = {
    "ch03_distributions": (_ch03_distributions, "csv"),
    "ch05_samples500": (_ch05_samples500, "dta"),
    "ch05_samples1000": (_ch05_samples1000, "dta"),
    "ch05_bootstrap": (_ch05_bootstrap, "dta"),
    "ch07_ols": (_ch07_ols, "csv"),
    "ch09_bootstrap": (_ch09_bootstrap, "dta"),
    "ch12_series": (_ch12_series, "csv"),
    "ch13_folds": (_ch13_folds, "csv"),
    "ch14_airbnb": (_ch14_airbnb, "csv"),
    "ch15_split": (_ch15_split, "csv"),
    "ch17_firms": (_ch17_firms, "csv"),
    "ch24_pseudo": (_ch24_pseudo, "csv"),
}


def draws(name: str) -> pd.DataFrame:
    """The draws ``name``, made and saved on first use."""
    maker, fmt = MAKERS[name]
    path = SIM / f"{name}.{fmt}"
    if not path.exists():
        SIM.mkdir(parents=True, exist_ok=True)
        df = maker()
        tmp = SIM / f"{name}.part.{fmt}"
        if fmt == "dta":
            df.to_stata(tmp, write_index=False, version=118)
        else:
            df.to_csv(tmp, index=False, float_format="%.17g")
        tmp.replace(path)
    return pd.read_stata(path) if fmt == "dta" else pd.read_csv(path)


if __name__ == "__main__":
    for name in MAKERS:
        print(name, len(draws(name)))
