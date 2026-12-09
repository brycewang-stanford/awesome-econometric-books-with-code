"""Load the data of the QuantEcon lectures ported here.

The lectures (Sargent and Stachurski, https://quantecon.org/lectures/) read
their data from the QuantEcon repository ``QuantEcon/data-lectures``. This
module downloads the files the ported lectures use from a fixed commit of
that repository, once, into ``~/.cache/qel-data`` (override with
``QEL_CACHE``).

Data sets (``read(name)``):

- ``life_expectancy``: Our World in Data, life expectancy and GDP per capita
  by country and year (*A First Course in Quantitative Economics with
  Python*, "Simple Linear Regression Model");
- ``epl_match_goals``: English Premier League matches, 2015-16 to 2023-24,
  with the goals of each side ("Maximum Likelihood Estimation", intro series);
- ``us_adult_heights``: heights of US adults by sex (same lecture);
- ``maketable1``, ``maketable2``, ``maketable4``: Acemoglu, Johnson and
  Robinson (2001), the Stata files of Tables 1, 2 and 4 ("Linear Regression
  in Python");
- ``fp``: Treisman (2016), "Russia's Billionaires" ("Maximum Likelihood
  Estimation", intermediate series);
- ``hansen_singleton_1982``: monthly gross real stock returns and gross
  consumption growth built from FRED and the Ken French library
  ("Hansen and Singleton (1982)").

The ``.dta`` files are read with ``pandas.read_stata`` (value labels off);
the Stata reference runs ``use`` the same cached files. ``write_csv()``
writes CSV copies of the text files, with plain column names, and the
simulated draws of the Kalman filter lecture (``kalman_draws``) to
``<cache>/csv`` for Stata.

    python qel_data.py        # download everything once and write the CSV copies
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "43f32e0e00c6f1a384ae3210e5836ee0c244ae99"
BASE = f"https://raw.githubusercontent.com/QuantEcon/data-lectures/{COMMIT}/lectures/"
FILES = {
    "life_expectancy": "life-expectancy-vs-gdp-per-capita.csv",
    "epl_match_goals": "epl_match_goals.csv",
    "us_adult_heights": "us_adult_heights.csv",
    "ames_house_prices": "ames_house_prices.csv",
    "maketable1": "maketable1.dta",
    "maketable2": "maketable2.dta",
    "maketable4": "maketable4.dta",
    "fp": "fp.dta",
    "hansen_singleton_1982": "hansen_singleton_1982_data.csv",
}
CACHE = Path(os.environ.get("QEL_CACHE") or Path.home() / ".cache" / "qel-data")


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


def path(name: str) -> Path:
    """The cached file of one data set, downloaded first if needed."""
    if name not in FILES:
        raise KeyError(name)
    p = CACHE / FILES[name]
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".part")
        tmp.write_bytes(_download(BASE + FILES[name]))
        tmp.replace(p)
    return p


def read(name: str) -> pd.DataFrame:
    """One data set as a pandas DataFrame, as the lecture reads it."""
    p = path(name)
    if p.suffix == ".dta":
        return pd.read_stata(p, convert_categoricals=False)
    return pd.read_csv(p)


# --- simulated draws ---------------------------------------------------------

def kalman_draws(seed: int = 1234) -> dict:
    """The simulated observations of the Kalman filter lecture's exercises.

    QuantEcon's ``LinearStateSpace.simulate`` draws with NumPy's global state;
    here the draws are made once with a fixed seed so that the Stata
    reference run filters the same numbers:

    - ``ex1``: 600 observations ``y_t = theta + w_t`` with ``theta = 10`` and
      ``w_t ~ N(0, 1)`` (exercises 1 and 2 use the first 5 and all 600);
    - ``ex3``: the bivariate model ``x_{t+1} = A x_t + C v_{t+1}``,
      ``y_t = x_t + H w_t``, ``A = [[.5, .4], [.6, .3]]``, ``C = sqrt(.3) I``,
      ``H = sqrt(.5) I``, ``x_0 = 0``, for t = 0, ..., 49 (exercise 3).
    """
    rng = np.random.default_rng(seed)
    y1 = 10.0 + rng.standard_normal(600)
    A = np.array([[0.5, 0.4], [0.6, 0.3]])
    C = np.sqrt(0.3) * np.eye(2)
    H = np.sqrt(0.5) * np.eye(2)
    T = 50
    x = np.zeros((2, T))
    for t in range(1, T):
        x[:, t] = A @ x[:, t - 1] + C @ rng.standard_normal(2)
    y = x + H @ rng.standard_normal((2, T))
    ex1 = pd.DataFrame({"t": np.arange(600), "y": y1})
    ex3 = pd.DataFrame({"t": np.arange(T), "x1": x[0], "x2": x[1], "y1": y[0], "y2": y[1]})
    return {"ex1": ex1, "ex3": ex3}


def write_csv() -> None:
    """CSV copies for Stata: the text data sets and the simulated draws."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    le = read("life_expectancy")[["Entity", "Code", "Year", "Life expectancy at birth (historical)",
                                  "GDP per capita"]]
    le.columns = ["entity", "cntry", "year", "life_expectancy", "gdppc"]
    frames = {
        "life_expectancy": le,
        "epl_match_goals": read("epl_match_goals"),
        "us_adult_heights": read("us_adult_heights"),
        "ames_house_prices": read("ames_house_prices")[["price"]],
        "hansen_singleton_1982": read("hansen_singleton_1982"),
    }
    frames.update({f"kalman_{k}": v for k, v in kalman_draws().items()})
    for name, df in frames.items():
        df.to_csv(out / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    for n in FILES:
        print(f"{n:24s} {path(n)}")
    write_csv()
    print(f"CSV copies in {CACHE / 'csv'}")
