"""Load the data of Chan, Koop, Poirier and Tobias, *Bayesian Econometric
Methods* (2nd ed., Cambridge University Press, 2019).

The authors publish the data and Matlab programs of the book's computational
exercises (Chapters 11-20) on https://web.ics.purdue.edu/~jltobias/bayesmethods.html,
one page per chapter. This module downloads the data files linked from those
pages once into ``~/.cache/bem-data`` (override with ``BEM_CACHE``).

``read(name)`` returns a pandas DataFrame, read the way the Matlab programs
read the file (``load file``: numbers in rows, ``%`` lines are comments), with
the columns named where the authors name them (a header line, the read-me of
the health data, or the comments of the program); otherwise ``v1``, ``v2``,
... . Two exceptions:

- ``growth``: ``GROWTH.DAT`` stores each of the 72 countries on 6 lines of 7
  numbers; ``read`` returns the 72 x 42 table that ``ch16q3.m`` builds, with
  the 42 variable names of the file's ``%`` lines.
- ``us_macrodata``, ``us_macrodata1``: CSV files with a header (``xlsread``
  in the programs), read with ``pandas.read_csv``.

Several chapter folders on the site carry identical copies of the same file
(``realgdp.out`` 4 times, ``nyse.txt`` twice, ``US_macrodata.csv`` 4 times,
``GROWTH.DAT`` twice); one copy is downloaded. The two ``.xls`` files of
Chapter 20 are not used by any program and are left out.

The authors' server uses a root certificate that older system trust stores
lack; the module then retries with the ``certifi`` bundle if it is installed,
and with ``curl`` (the system's trust store) as a last resort.

``python bem_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import re
import shutil
import ssl
import subprocess
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://web.ics.purdue.edu/~jltobias/"
SE = "second_edition/"
CACHE = Path(os.environ.get("BEM_CACHE", Path.home() / ".cache" / "bem-data"))

HEALTH = ["drink_freq", "hispanic", "black", "cognitive", "education", "age", "children_before",
          "family_income", "parent_alcoholic", "months_treated", "youngest_female",
          "health_problem"]

# name -> (path under BASE, chapter, column names or None)
DATA: dict[str, tuple[str, int, list[str] | None]] = {
    "coaldata": ("coaldata.txt", 12, ["disasters"]),
    "hprice": ("HPRICE.TXT", 12, None),               # names from the file's header
    "yankees": ("YANKEES.TXT", 12, None),             # names from the file's header
    "raw_cigdata": ("raw_cigdata.txt", 12, None),
    "lightbulbdata": (SE + "Chapter12/lightbulbdata", 12, None),
    "rats": ("rats.raw.txt", 13, ["rat", "w1", "w2", "w3", "w4", "w5"]),
    "affdata2": ("AFFDATA2.txt", 14, None),
    "healthdata": ("healthdata.txt", 14, HEALTH),
    "tobit_data": ("tobit_data.txt", 14, None),
    "tradedata": ("tradedata.txt", 14, ["trade"]),
    "responses": ("responses.txt", 15, None),
    "wages": ("wages.raw", 15, ["wage"]),
    "acsdata": (SE + "Chapter15/acsdata.raw", 15, ["y", "ed"]),
    "growth": ("GROWTH.DAT", 16, None),
    "realgdp": (SE + "Chapter17/code_for_exercise_1/realgdp.out", 17, ["date", "realgdp"]),
    "uspce_2015q4": (SE + "Chapter18/code_for_exercise_1/USPCE_2015Q4.csv", 18, ["pce"]),
    "usgdp_2015q4": (SE + "Chapter18/code_for_exercise_2/USGDP_2015Q4.csv", 18, ["gdp"]),
    "freddata_q": (SE + "Chapter18/code_for_exercise_4/freddata_Q.csv", 18, None),
    "usgdp": (SE + "Chapter18/code_for_exercise_5/usgdp.txt", 18, ["gdp"]),
    "audusd": (SE + "Chapter19/code_for_exercise_1/AUDUSD.csv", 19, ["return"]),
    "uscpi_2015q4": (SE + "Chapter19/code_for_exercise_2/USCPI_2015Q4.csv", 19, ["cpi"]),
    "dff": (SE + "Chapter19/code_for_exercise_3/DFF.csv", 19, ["excel_date", "dff"]),
    "sp500": (SE + "Chapter19/code_for_exercise_3/SP500.csv", 19, ["excel_date", "sp500"]),
    "nyse": (SE + "Chapter19/code_for_exercise_4/nyse.txt", 19, ["date", "return"]),
    "us_macrodata": (SE + "Chapter20/code_for_exercise_1/US_macrodata.csv", 20, None),
    "us_macrodata1": (SE + "Chapter20/code_for_exercise_7/US_macrodata1.csv", 20, None),
}
HEADER_FILES = {"hprice", "yankees"}
CSV_FILES = {"us_macrodata", "us_macrodata1"}


def _context() -> ssl.SSLContext | None:
    """A context with Mozilla's CA bundle (certifi), if it is installed.

    The Purdue server's certificate chains to "SSL.com TLS RSA Root CA 2022",
    which older system bundles (macOS's /etc/ssl/cert.pem) do not have."""
    try:
        import certifi
    except ImportError:
        return None
    return ssl.create_default_context(cafile=certifi.where())


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    context = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600, context=context) as r:
                return r.read()
        except OSError as exc:
            if "CERTIFICATE_VERIFY_FAILED" in str(exc):
                if context is None and (context := _context()) is not None:
                    continue
                if shutil.which("curl"):        # the system's own trust store
                    run = subprocess.run(["curl", "-sfL", "-A", "Mozilla/5.0", url],
                                         capture_output=True)
                    if run.returncode == 0:
                        return run.stdout
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATA)


def path(name: str) -> Path:
    rel = DATA[name][0]
    p = CACHE / rel
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + rel))
    return p


def fetch_all() -> None:
    for name in DATA:
        path(name)


def _lines(name: str) -> list[str]:
    return path(name).read_bytes().decode("latin-1").splitlines()


def _matrix(name: str) -> np.ndarray:
    """What Matlab's ``load`` gives: a numeric matrix, ``%`` lines skipped."""
    rows = [[t for t in re.split(r"[,\s]+", s.strip()) if t] for s in _lines(name)
            if s.strip() and not s.lstrip().startswith("%")]   # "1934.5," has a trailing comma
    widths = {len(r) for r in rows}
    if len(widths) != 1:
        raise ValueError(f"{name}: rows of unequal length {sorted(widths)}")
    return np.array(rows, dtype=float)


def _comment_names(name: str) -> list[str]:
    return [s.strip().lstrip("%").strip() for s in _lines(name) if s.lstrip().startswith("%")]


def read(name: str) -> pd.DataFrame:
    if name not in DATA:
        raise KeyError(f"{name!r}: not a data set; see names()")
    if name in CSV_FILES:
        return pd.read_csv(path(name))
    x = _matrix(name)
    if name == "growth":
        # ch16q3.m: country i is lines 6(i-1)+1 ... 6i, put side by side
        x = x.reshape(-1, 6 * x.shape[1])
        cols = _comment_names(name)
        return pd.DataFrame(x, columns=cols if len(cols) == x.shape[1] else None)
    cols = DATA[name][2]
    if name in HEADER_FILES:
        cols = re.split(r"\s+", _comment_names(name)[0])
    if cols is None or len(cols) != x.shape[1]:
        cols = [f"v{j}" for j in range(1, x.shape[1] + 1)]
    return pd.DataFrame(x, columns=cols)


# ---------------------------------------------------------------------------
# Analysis tables of the StatsPAI port. ``table(name)`` builds the data one
# exercise uses (cleaned as the authors' programs clean it, or simulated from
# the authors' data generating process with a fixed NumPy seed, because the
# Matlab programs seed from the clock); ``write_csv()`` writes every table to
# ``<cache>/csv/<name>.csv`` for the Stata reference runs, so both sides read
# the same numbers.
# ---------------------------------------------------------------------------


def _ident(s: str) -> str:
    s = re.sub(r"[^0-9a-zA-Z]+", "_", s.strip().lower()).strip("_")
    return s if s[:1].isalpha() else "v" + s


def _sim_ch2q2() -> pd.DataFrame:
    # ch11q3a.m: n = 100, y = 0 + 1*x + e, x ~ U(0, 1), e ~ N(0, 1)
    rng = np.random.default_rng(1103)
    x = rng.uniform(size=100)
    return pd.DataFrame({"y": x + rng.standard_normal(100), "x": x})


def _sim_sur() -> pd.DataFrame:
    # gibbs_sur_000.m: 2,500 obs, beta = (1, .3), (2, -.7), corr(e1, e2) = -.45, var .5 and .3
    rng = np.random.default_rng(1218)
    n, c = 2500, -0.45
    S = np.array([[0.5, c * np.sqrt(0.5 * 0.3)], [c * np.sqrt(0.5 * 0.3), 0.3]])
    e = rng.standard_normal((n, 2)) @ np.linalg.cholesky(S).T
    x1, x2 = rng.standard_normal(n), rng.standard_normal(n)
    return pd.DataFrame({"y1": 1 + 0.3 * x1 + e[:, 0], "x1": x1, "y2": 2 - 0.7 * x2 + e[:, 1], "x2": x2})


def _sim_probit() -> pd.DataFrame:
    # gen_probitdat.m: 2,000 obs, z = .2 + .6 x + e, D = 1(z > 0)
    rng = np.random.default_rng(1402)
    x = rng.standard_normal(2000)
    z = 0.2 + 0.6 * x + rng.standard_normal(2000)
    return pd.DataFrame({"d": (z > 0).astype(float), "x": x})


def _sim_ordprob() -> pd.DataFrame:
    # ord_prob.m: 500 obs, z = .5 + .3 x + e, y = 1, 2, 3 with cut points 0 and 1
    rng = np.random.default_rng(1405)
    x = rng.standard_normal(500)
    z = 0.5 + 0.3 * x + rng.standard_normal(500)
    return pd.DataFrame({"y": np.where(z < 0, 1.0, np.where(z < 1, 2.0, 3.0)), "x": x})


def _sim_stochfront() -> pd.DataFrame:
    # ch14q13dgp.m: 100 firms x 5 periods, y = 1 + .75 x1 + .25 x2 + .2 v - z_i,
    # z_i ~ Gamma(shape 1, mean -log(.85)) = exponential, constant within a firm
    rng = np.random.default_rng(1413)
    n, t = 100, 5
    x1, x2 = rng.uniform(size=n * t), rng.uniform(size=n * t)
    z = np.repeat(rng.exponential(-np.log(0.85), size=n), t)
    y = 1 + 0.75 * x1 + 0.25 * x2 + 0.2 * rng.standard_normal(n * t) - z
    return pd.DataFrame({"firm": np.repeat(np.arange(1, n + 1), t).astype(float), "y": y, "x1": x1, "x2": x2})


def _sim_mlcalc() -> pd.DataFrame:
    # mlcalc.m: 100 obs, y = 1 + .5 x + sqrt(.2) e
    rng = np.random.default_rng(1603)
    x = rng.standard_normal(100)
    return pd.DataFrame({"y": 1 + 0.5 * x + np.sqrt(0.2) * rng.standard_normal(100), "x": x})


def _t_hprice() -> pd.DataFrame:
    d = read("hprice")
    return d.rename(columns={c: _ident(c) for c in d.columns})


def _t_prodfun() -> pd.DataFrame:
    # clean_prodfun.m: labor = v1, capital = v3, real output = v2 / v4
    r = read("raw_cigdata")
    return pd.DataFrame({"ly": np.log(r.v2 / r.v4), "ll": np.log(r.v1), "lk": np.log(r.v3)})


def _t_rats() -> pd.DataFrame:
    # rats_gibbs.m: weights at days 8, 15, 22, 29, 36, in long form
    r = read("rats")
    days = [8, 15, 22, 29, 36]
    rows = [(i + 1, day, r.iloc[i][f"w{j + 1}"]) for i in range(len(r)) for j, day in enumerate(days)]
    return pd.DataFrame(rows, columns=["rat", "day", "w"]).astype(float)


def _t_affairs() -> pd.DataFrame:
    # clean_affdata.m
    a = read("affdata2")
    return pd.DataFrame({"affair": (a.v13 > 0).astype(float), "male": a.v4, "ys_married": a.v6,
                         "kids": a.v7, "religious": (a.v8 > 3).astype(float), "ed": a.v9,
                         "happy": (a.v12 >= 4).astype(float)})


def _t_tobit() -> pd.DataFrame:
    # tobit_gibbs_000.m: weeks = v1 (censored at 0 and 52), regressors v4-v7
    d = read("tobit_data")
    d.columns = ["weeks", "d0", "d52", "x1", "x2", "x3", "x4"]
    return d


def _t_trade() -> pd.DataFrame:
    # twopart_trade.m: D = 1(trade > 0), log trade for the positive part
    y = read("tradedata")["trade"]
    return pd.DataFrame({"d": (y > 0).astype(float), "lny": np.log(y.where(y > 0))})


def _t_schiz() -> pd.DataFrame:
    # schiz.m: mean log response time of each of the 17 subjects (the last 6 schizophrenic)
    r = read("responses")
    return pd.DataFrame({"t": np.log(r.to_numpy()).mean(axis=1), "schiz": [0.0] * 11 + [1.0] * 6})


def _t_growth() -> pd.DataFrame:
    d = read("growth")
    return d.rename(columns={c: _ident(c) for c in d.columns})


def _t_realgdp() -> pd.DataFrame:
    # ar_geweke88.m (log levels) and the TAR programs (100 x growth rate)
    y = read("realgdp")["realgdp"].to_numpy()
    ly = np.log(y)
    dy = np.r_[np.nan, 100 * np.diff(ly)]
    return pd.DataFrame({"t": np.arange(1, len(y) + 1, dtype=float), "ly": ly, "dy": dy})


def _t_uspce() -> pd.DataFrame:
    # UC.m: annualised quarterly PCE inflation, 400 x dlog
    p = read("uspce_2015q4").iloc[:, 0].to_numpy()
    return pd.DataFrame({"t": np.arange(1, len(p), dtype=float), "y": 400 * np.diff(np.log(p))})


def _t_usgdp() -> pd.DataFrame:
    # Markov_switch.m: 100 x dlog GDP
    g = read("usgdp").iloc[:, 0].to_numpy()
    return pd.DataFrame({"t": np.arange(1, len(g), dtype=float), "y": 100 * np.diff(np.log(g))})


def _t_nyse() -> pd.DataFrame:
    # ARCH.m, GARCH.m: y = 100 x return
    d = read("nyse")
    return pd.DataFrame({"t": np.arange(1, len(d) + 1, dtype=float), "y": 100 * d["return"].to_numpy()})


def _t_macro() -> pd.DataFrame:
    d = read("us_macrodata")
    return pd.DataFrame({"t": np.arange(1, len(d) + 1, dtype=float), "inflation": d.INFLATION,
                         "unrate": d.UNRATE, "fedfunds": d.FEDFUNDS})


TABLES = {
    "ch2q2": _sim_ch2q2, "hprice": _t_hprice, "yankees": lambda: read("yankees"),
    "prodfun": _t_prodfun, "sur": _sim_sur, "rats": _t_rats, "affairs": _t_affairs,
    "probit_sim": _sim_probit, "ordprob": _sim_ordprob, "tobit": _t_tobit,
    "stochfront": _sim_stochfront, "trade": _t_trade, "schiz": _t_schiz,
    "acs": lambda: read("acsdata"), "mlcalc": _sim_mlcalc, "growth": _t_growth,
    "realgdp": _t_realgdp, "uspce": _t_uspce, "usgdp": _t_usgdp, "nyse": _t_nyse,
    "macro": _t_macro,
}


def table(name: str) -> pd.DataFrame:
    """An analysis table of the port (see TABLES)."""
    return TABLES[name]().reset_index(drop=True)


def write_csv() -> None:
    """Write every analysis table to <cache>/csv for the Stata do-files."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in TABLES:
        table(name).to_csv(out / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:14s} ch{DATA[n][1]}  {read(n).shape}")
    write_csv()
    print(f"data in {CACHE}; CSV copies for Stata in {CACHE / 'csv'}")
