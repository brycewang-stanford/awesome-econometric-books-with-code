"""Load the data of John Thompson, *Bayesian Analysis with Stata*
(Stata Press, 2014).

Stata Press publishes the book's do-files, data sets and the author's
packages (``wbs``, ``gbs``, ``mhs``, ``mcmc``, ...) on the book's support
page, https://www.stata-press.com/data/bas.html, as one zip file,
https://www.stata-press.com/data/bas/bas.zip. This module downloads that
zip once into ``~/.cache/bas-data`` (override with ``BAS_CACHE``) and keeps
its ``data/`` folder. The do-files and packages are in ``original/``.

``read("polyp")`` returns a data set as a pandas DataFrame. Stata value
labels are not applied (the columns keep Stata's numeric codes);
``read(name, labels=True)`` applies them. ``read("dudongs")`` reads
``dudongs.txt``, the WinBUGS-format data (``list(x = c(...), Y = c(...),
N = 27)``) of Chapter 8, as columns ``x`` and ``Y``.

``python bas_data.py`` downloads everything, lists the data sets and
writes ``write_csv()``'s copies for the Stata reference runs: the data the
book's do-files simulate with Stata's random numbers are drawn here once with
NumPy (``sim_chains``, ``sim_logit``), so that StatsPAI and Stata analyse the
same numbers.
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

ZIP_URL = "https://www.stata-press.com/data/bas/bas.zip"
CACHE = Path(os.environ.get("BAS_CACHE") or Path.home() / ".cache" / "bas-data")

# The files of datasets.pkg (dudongs is dudongs.txt).
DATASETS = ["asthma", "betablocker", "betablocker_mcmc", "broomrape", "diabetes", "dudongs",
            "gene", "hungarian_all", "jaw", "larynx", "oman", "polyp", "salm", "salmplus",
            "shoulder", "swiss"]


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


def _file(name: str) -> Path:
    return CACHE / (f"{name}.txt" if name == "dudongs" else f"{name}.dta")


def fetch_all() -> None:
    """Download the zip file and unpack its data folder (once)."""
    if all(_file(n).exists() for n in DATASETS):
        return
    CACHE.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(_download(ZIP_URL))) as z:
        for info in z.infolist():
            parts = Path(info.filename).parts
            if not info.is_dir() and "data" in parts[:-1]:
                (CACHE / parts[-1]).write_bytes(z.read(info))


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    name = name.removesuffix(".dta").removesuffix(".txt")
    if name not in DATASETS:
        raise KeyError(f"{name}: not one of {names()}")
    p = _file(name)
    if not p.exists():
        fetch_all()
    return p


def _read_bugs_list(text: str) -> pd.DataFrame:
    """The vectors ``name = c(...)`` of a WinBUGS ``list(...)`` as columns."""
    cols = {k: [float(v) for v in body.split(",")]
            for k, body in re.findall(r"(\w+)\s*=\s*c\(([^)]*)\)", text)}
    return pd.DataFrame(cols)


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``."""
    p = path(name)
    if p.suffix == ".txt":
        return _read_bugs_list(p.read_text())
    return pd.read_stata(p, convert_categoricals=labels)


# ---------------------------------------------------------------------------
# Data the book's do-files simulate (Chapters 5 and 7) or type in (Chapter 6)
# ---------------------------------------------------------------------------

def _ar1(rng, n, mu=5.0, sigma=1.0, rho=0.0, first_mu=None, sd=None):
    """The book's AR(1) chain: theta_1 ~ N(first_mu, sigma), then
    theta_t ~ N(mu (1 - rho) + rho theta_{t-1}, sd), sd = sqrt(1 - rho^2) sigma."""
    sd = np.sqrt(1 - rho * rho) * sigma if sd is None else sd
    x = np.empty(n)
    x[0] = rng.normal(mu if first_mu is None else first_mu, sigma)
    for t in range(1, n):
        x[t] = rng.normal(mu * (1 - rho) + rho * x[t - 1], sd)
    return x


def sim_chains() -> dict[str, pd.DataFrame]:
    """The artificial chains of Sections 5.2-5.4 (chapter5.do), seed 376015.

    ``short``: four chains of 1,000 (Figures 5.1-5.4: no drift or early
    drift, autocorrelation 0 or 0.8); ``long``: one chain of 5,000 with
    autocorrelation 0.8 started one unit low (Section 5.3); ``three``: three
    chains of 1,000 for the interval and Brooks-Gelman-Rubin plots (Section
    5.4; the third uses sd 1 for the innovations, as the do-file does)."""
    rng = np.random.default_rng(376015)
    t = np.arange(1, 1001)
    c1 = _ar1(rng, 1000)
    c2 = _ar1(rng, 1000, rho=0.8)
    c3 = _ar1(rng, 1000)
    c3[:200] += -1 + t[:200] / 200
    c4 = _ar1(rng, 1000, rho=0.8)
    c4[:200] += -1 + t[:200] / 200
    long = _ar1(rng, 5000, rho=0.8, first_mu=4.0)
    th1 = _ar1(rng, 1000, rho=0.8)
    th2 = _ar1(rng, 1000, rho=0.8)
    th2[:250] += -3 + 3 * t[:250] / 250
    th3 = _ar1(rng, 1000, rho=0.8, sd=1.0)
    th3[:500] += 3 - 3 * t[:500] / 500
    return {"short": pd.DataFrame({"c1": c1, "c2": c2, "c3": c3, "c4": c4}),
            "long": pd.DataFrame({"theta": long}),
            "three": pd.DataFrame({"theta1": th1, "theta2": th2, "theta3": th3})}


def sim_logit() -> pd.DataFrame:
    """Section 7.2's 50 binomial observations: n = 1 + floor(10 U),
    x ~ N(0, 1), y ~ Binomial(n, invlogit(-1 + 0.5 x)); seed 407188."""
    rng = np.random.default_rng(407188)
    n = 1 + np.floor(rng.uniform(size=50) * 10)
    x = rng.normal(size=50)
    y = rng.binomial(n.astype(int), 1 / (1 + np.exp(-(-1 + 0.5 * x))))
    return pd.DataFrame({"y": y.astype(float), "n": n, "x": x})


def ordinal_table() -> pd.DataFrame:
    """Section 6.2's 3 x 5 table (matrix C of chapter6.do) as one row per
    subject: group 1-3 and an ordered outcome 1-5."""
    C = [[50, 9, 4, 3, 0], [24, 13, 14, 2, 0], [31, 14, 8, 2, 0]]
    rows = [(k + 1, j + 1) for k in range(3) for j in range(5) for _ in range(C[k][j])]
    return pd.DataFrame(rows, columns=["group", "y"])


def expand_binomial(df: pd.DataFrame, y: str = "y", n: str = "n") -> pd.DataFrame:
    """Grouped binomial rows -> one 0/1 row per trial (column ``yb``)."""
    k = df[y].astype(int).to_numpy()
    m = df[n].astype(int).to_numpy()
    idx = np.repeat(np.arange(len(df)), m)
    yb = np.concatenate([np.r_[np.ones(a), np.zeros(b - a)] for a, b in zip(k, m)])
    out = df.iloc[idx].reset_index(drop=True)
    out["yb"] = yb
    return out


def write_csv() -> Path:
    """CSV copies for the do-files (``<cache>/csv``), full precision."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for k, d in sim_chains().items():
        d.to_csv(out / f"ch05_{k}.csv", index=False, float_format="%.17g")
    read("betablocker_mcmc").to_csv(out / "betablocker_mcmc.csv", index=False, float_format="%.17g")
    sim_logit().to_csv(out / "ch07_logit.csv", index=False, float_format="%.17g")
    ordinal_table().to_csv(out / "ch06_ordinal.csv", index=False)
    read("dudongs").to_csv(out / "dudongs.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:18s} {read(n).shape}")
    print(f"data in {CACHE}")
    print(f"CSV copies for Stata in {write_csv()}")
