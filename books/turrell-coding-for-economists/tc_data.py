"""Load the data of Arthur Turrell, *Coding for Economists*.

The book reads its data from several places; each is pinned here:

* the book's own repository (``starwars.csv``), commit ``7133319``;
* LOST-STATS (``mtcars.csv``), plotly's package data (``iris``), Rdatasets
  (``CigarettesSW``, ``dietox``, ``lynx``, ``sunspot.year``), pingouin's example data
  sets, arch's ``default`` data and the New York Times COVID-19 counts, each
  at a fixed commit;
* statsmodels' bundled data sets (``spector``, ``engel``, ``statecrime``,
  ``macrodata``), which ship with statsmodels (a StatsPAI dependency) and
  are written to CSV for Stata.

Several chapters draw random numbers. Every draw is made here once, with
the book's seeds and NumPy's generators, and saved as CSV, so that Python
and Stata read the same numbers (the book's ``1_000_000``-row panel in the
regression chapter is drawn without a seed in the book; here it gets the
book's usual seed 78557).

Everything goes to ``~/.cache/turrell-coding`` (override with
``TURRELL_CACHE``). ``python tc_data.py`` prepares all files; run it once
before the Stata do-files, which read the same cache.
"""

from __future__ import annotations

import gzip
import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("TURRELL_CACHE") or Path.home() / ".cache" / "turrell-coding")
SEED = 78557

BOOK = "https://raw.githubusercontent.com/aeturrell/coding-for-economists/713331999edc4add248a634e39f2d1652f253cfb/"
RDS = "https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/"
PINGOUIN = "https://raw.githubusercontent.com/raphaelvallat/pingouin/3d4db6573fb76e6aa2580b6ff8d797a874c5e147/src/pingouin/datasets/"
REMOTE = {
    "starwars.csv": BOOK + "data/starwars.csv",
    "mtcars.csv": "https://raw.githubusercontent.com/LOST-STATS/lost-stats.github.io/"
                  "7f1fe1e1ccce9b7d1e36c0790343be6e8b3cfd41/Data/mtcars.csv",
    "iris.csv.gz": "https://raw.githubusercontent.com/plotly/plotly.py/"
                   "2b5fddb50775aa0140ccf641964fb2903b4b078b/plotly/package_data/datasets/iris.csv.gz",
    "CigarettesSW.csv": RDS + "AER/CigarettesSW.csv",
    "lynx.csv": RDS + "datasets/lynx.csv",
    "sunspot.year.csv": RDS + "datasets/sunspot.year.csv",
    "dietox.csv": RDS + "geepack/dietox.csv",
    "mixed_anova.csv": PINGOUIN + "mixed_anova.csv",
    "ancova.csv": PINGOUIN + "ancova.csv",
    "anova.csv": PINGOUIN + "anova.csv",
    "chi2_independence.csv": PINGOUIN + "chi2_independence.csv",
    "default.csv.gz": "https://raw.githubusercontent.com/bashtage/arch/"
                      "615506f718640d7bac2900b6705445bd148f1c1e/arch/data/default/default.csv.gz",
    "covid_us.csv": "https://raw.githubusercontent.com/nytimes/covid-19-data/"
                    "62ef34cfcb60214be873a38d73619da9ea57d50b/us.csv",
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=120) as r:
                return r.read()
        except Exception:
            if attempt == tries - 1:
                raise
            time.sleep(3 * (attempt + 1))


def _write(df: pd.DataFrame, name: str) -> Path:
    target = CACHE / name
    CACHE.mkdir(parents=True, exist_ok=True)
    df.to_csv(target, index=False, float_format="%.17g")
    return target


def path(name: str) -> Path:
    """Local path of one file, downloaded or made on first use."""
    target = CACHE / name
    if target.exists():
        return target
    CACHE.mkdir(parents=True, exist_ok=True)
    if name in REMOTE:
        target.write_bytes(_download(REMOTE[name]))
        return target
    if name.endswith(".csv") and name[:-4] in MAKERS:
        return _write(MAKERS[name[:-4]](), name)
    raise KeyError(name)


def load(name: str) -> pd.DataFrame:
    """A data set as a DataFrame (``"iris"``, ``"default"``, ``"spector"``, ...)."""
    if name == "iris":
        return _gz("iris.csv.gz")
    if name == "default":
        return _gz("default.csv.gz", index_col=0, parse_dates=True)
    file = name if name.endswith(".csv") else name + ".csv"
    return pd.read_csv(path(file))


# --- statsmodels' data sets ------------------------------------------------

def _statsmodels(name: str) -> pd.DataFrame:
    import statsmodels.api as sm

    data = getattr(sm.datasets, name).load_pandas().data
    if name == "statecrime":
        data = data.reset_index()
    return data


# --- the book's random draws -----------------------------------------------

def _stat_draws() -> pd.DataFrame:
    """Every draw of the statistics chapter, in the book's order, in long form.

    Columns: ``block`` (which cell), ``i`` (position), ``x`` and ``y``."""
    prng = np.random.default_rng(SEED)
    blocks = []

    def add(block, x, y=None):
        blocks.append(pd.DataFrame({"block": block, "i": np.arange(1, len(x) + 1),
                                    "x": x, "y": np.nan if y is None else y}))

    add("extra", prng.uniform(5.5, 8.5, size=30))                       # t test, more data
    x, y = prng.multivariate_normal([4, 6], [(1, 0.5), (0.5, 1)], 30).T  # Pearson
    add("pearson", x, y)
    x = prng.normal(loc=7, size=20)                                    # Welch t test
    y = prng.normal(loc=6.5, size=15)
    add("welch_x", x)
    add("welch_y", y)
    x = prng.uniform(low=0, high=1, size=20)                           # Mann-Whitney
    y = prng.uniform(low=0.2, high=1.2, size=20)
    add("mwu", x, y)
    x, y = prng.multivariate_normal([4, 6], [(1, 0.5), (0.5, 1)], 30).T  # Spearman
    add("spearman", x, y)
    add("normal", prng.normal(size=20))                                # normality
    return pd.concat(blocks, ignore_index=True)


def _prob_draws() -> pd.DataFrame:
    """The draws of the probability chapter that the book summarises."""
    prng = np.random.default_rng(SEED)
    prng.integers(0, 10, size=2)                       # the cells before re-seeding
    prng = np.random.default_rng(SEED)
    prng.integers(0, 10, size=2)
    prng.uniform(low=0, high=10, size=3)
    vals = prng.standard_normal(10000)
    vals_shift = prng.normal(loc=0.5, scale=2, size=10000)
    die = np.arange(1, 7)
    fair = prng.choice(die, size=1000)
    load = prng.choice(die, size=1000, p=[1 / 7] * 5 + [2 / 7])
    data = prng.normal(loc=2, scale=1.5, size=2000)
    data = data + prng.uniform(-0.5, 0.5, 2000)
    n = 10000
    out = pd.DataFrame({"vals": vals, "vals_shift": vals_shift})
    out["fair"] = np.r_[fair, np.full(n - 1000, np.nan)]
    out["load"] = np.r_[load, np.full(n - 1000, np.nan)]
    out["data"] = np.r_[data, np.full(n - 2000, np.nan)]
    return out


def _ts_draws() -> pd.DataFrame:
    """The time-series chapter's exponential draws (Box-Cox example)."""
    prng = np.random.default_rng(SEED)
    return pd.DataFrame({"v": prng.exponential(size=1000)})


def _hdfe_sim() -> pd.DataFrame:
    """The regression chapter's one-million-row panel with state and firm effects."""
    rng = np.random.default_rng(SEED)
    nobs = 1_000_000
    state_id = rng.integers(50, size=nobs)
    firm_id = rng.integers(nobs // 5, size=nobs)
    x = rng.standard_normal((nobs, 2))
    state_effects = rng.standard_normal(state_id.max() + 1)[state_id]
    firm_effects = rng.standard_normal(firm_id.max() + 1)[firm_id]
    eps = rng.standard_normal(nobs)
    y = x[:, 0] * 1 + x[:, 1] * 3 + firm_effects + state_effects + eps
    return pd.DataFrame({"state_id": state_id, "firm_id": firm_id,
                         "exog_0": x[:, 0], "exog_1": x[:, 1], "y": y})


def _marketplace() -> pd.DataFrame:
    """The diagnostics chapter's simulated marketplace (``dgp_marketplace``)."""
    prng = np.random.default_rng(SEED)
    N = 10_000
    online = prng.binomial(1, 0.5, N)
    products = 1 + prng.poisson(1, N)
    t = prng.exponential(0.5 * products, N)
    sales = 1e3 * prng.exponential(
        products + np.maximum((1 + 0.3 * products + 4 * online) * t
                              - 0.5 * (1 + 6 * online) * t**2, 0), N)
    return pd.DataFrame({"age": t, "sales": sales, "online": online, "products": products})


def _rolling_reg() -> pd.DataFrame:
    """The generalised-models chapter's ``make_regression`` data (rolling OLS)."""
    from sklearn.datasets import make_regression

    X, y = make_regression(n_samples=200, n_features=2, random_state=0, noise=4.0, bias=0)
    df = pd.DataFrame(X, columns=["feature0", "feature1"])
    df["target"] = y
    df.insert(0, "t", np.arange(1, 201))
    return df


def _ml_sup() -> pd.DataFrame:
    """The supervised-learning chapter's data and its train/test split."""
    from sklearn.datasets import make_regression
    from sklearn.model_selection import train_test_split

    X, y, _ = make_regression(n_samples=500, n_features=6, noise=0.5, random_state=42, coef=True)
    df = pd.DataFrame(X, columns=[f"x{j}" for j in range(6)])
    df["y"] = y
    train, _ = train_test_split(df, random_state=42, test_size=0.2)
    df["train"] = 0
    df.loc[train.index, "train"] = 1
    df["order"] = 0                       # position in the training set (the fit order)
    df.loc[train.index, "order"] = np.arange(1, len(train) + 1)
    df.insert(0, "row", np.arange(1, len(df) + 1))
    return df


def _gz(name: str, **kw) -> pd.DataFrame:
    with gzip.open(path(name)) as f:
        return pd.read_csv(f, **kw)


MAKERS = {
    "iris": lambda: _gz("iris.csv.gz"),
    "default": lambda: _gz("default.csv.gz"),
    "spector": lambda: _statsmodels("spector"),
    "engel": lambda: _statsmodels("engel"),
    "statecrime": lambda: _statsmodels("statecrime"),
    "macrodata": lambda: _statsmodels("macrodata"),
    "stat_draws": _stat_draws,
    "prob_draws": _prob_draws,
    "ts_draws": _ts_draws,
    "hdfe_sim": _hdfe_sim,
    "marketplace": _marketplace,
    "rolling_reg": _rolling_reg,
    "ml_sup": _ml_sup,
}


def fetch_all() -> None:
    for name in REMOTE:
        path(name)
    for name in MAKERS:
        path(name + ".csv")


if __name__ == "__main__":
    fetch_all()
    print(f"data in {CACHE}")
