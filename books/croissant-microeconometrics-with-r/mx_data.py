"""Load the datasets of Croissant, *Microeconometrics with R* (2025).

The book's data are in the author's R packages
[micsr](https://github.com/ycroissant/micsr),
[micsr.data](https://github.com/ycroissant/micsr.data),
[micsr.count](https://github.com/ycroissant/micsr.count) and
[necountries](https://github.com/ycroissant/necountries).
``read_data("wine")`` downloads ``data/wine.rda`` from the author's GitHub
repository of the package at a pinned commit, keeps it under
``~/.cache/micsr-data`` (override with ``MICSR_CACHE``), reads it with
``pyreadr`` and returns a DataFrame. R factors are kept as pandas
categoricals with R's level order (so that the first level is the
reference category, as in R).

Run ``python mx_data.py`` once before the Stata do-files: it writes every
dataset the book uses as a ``.dta`` file to the same cache, factors as
their R integer codes with value labels (so ``ib1.x`` in Stata is R's
reference level).
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

REPOS = {
    "micsr": "5748638f304d4ade566fcfef85cd069d70605c28",
    "micsr.data": "609d4815bf1087f3885b483ad619b305a1a7d65e",
    "micsr.count": "f71ae16bc2dd5d2aee8d6ee842d77e0ee3accb51",
    "necountries": "b58a029f3de928aabe83ecfe8839bb5a6a8c5b91",
}
URL = "https://raw.githubusercontent.com/ycroissant/{repo}/{commit}/data/{name}.rda"
CACHE = Path(os.environ.get("MICSR_CACHE", Path.home() / ".cache" / "micsr-data"))

# dataset -> package it is read from. The book attaches micsr and then
# micsr.data, which masks micsr's copies (apples, birthwt); Chapter 12
# attaches micsr.count on top: read its copies as "micsr.count::cartels".
DATASETS = {
    **{d: "micsr.data" for d in [
        "adoptees", "afghan_girls", "airbnb", "bdh", "car_thefts", "dutch_railways", "food",
        "growth", "kakadu", "kuznets", "loan_market", "napster", "oil", "paces", "portfolio",
        "price_time", "probation", "retirement", "sibling_educ", "telephone", "tobinq",
        "toronto_montreal", "tracks_side", "traffic_citations", "twins", "uk_elec",
        "unemp_teachers", "urban_gradient", "watermelon", "wine", "basque_country", "apples", "birthwt", "cartels",
        "vietnam", "agglo_growth", "mortgage_defaults"]},
    **{d: "micsr.count" for d in [
        "doctor_aus", "health_reform", "strikes", "cigmales", "health_ins", "elderly",
        "doctor_ger", "hospitalization", "doctor_cal", "doctor_us", "bids", "amc12",
        "asymptotic", "somerville", "parking", "innovation", "majordrg",
        "publications", "drinks", "trips"]},
    **{d: "micsr" for d in [
        "charitable", "mode_choice", "federiv", "fin_reform",
        "trade_protection", "twa"]},
    **{d: "necountries" for d in ["slave_trade", "sp_solow"]},
}


EXTRA = [f"micsr.count::{d}" for d in ("cartels", "strikes", "trips", "cigmales", "drinks")]


def _download(url: str, tries: int = 5) -> bytes:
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


def _split(name: str) -> tuple[str, str]:
    if "::" in name:
        repo, name = name.split("::")
        return repo, name
    return DATASETS[name], name


def fetch(name: str) -> Path:
    """Return the path of ``<name>.rda`` in the cache, downloading it once."""
    repo, name = _split(name)
    path = CACHE / repo / f"{name}.rda"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(_download(URL.format(repo=repo, commit=REPOS[repo], name=name)))
    return path


def _raw(name: str) -> pd.DataFrame:
    import pyreadr

    res = pyreadr.read_r(str(fetch(name)))
    name = _split(name)[1]
    return (res[name] if name in res else next(iter(res.values()))).reset_index(drop=True)


def read_data(name: str) -> pd.DataFrame:
    """Return dataset ``name``: numbers as float64, factors as categoricals."""
    df = _raw(name)
    for col in df.columns:
        s = df[col]
        if isinstance(s.dtype, pd.CategoricalDtype):
            continue
        if pd.api.types.is_bool_dtype(s) or str(s.dtype) == "boolean":
            df[col] = s.astype(float)
        elif pd.api.types.is_numeric_dtype(s):
            df[col] = s.astype(float)
        elif s.dtype == object:
            conv = pd.to_numeric(s, errors="coerce")
            if conv.notna().sum() == s.notna().sum() and s.notna().any():
                df[col] = conv.astype(float)
    return df


def codes(df: pd.DataFrame) -> pd.DataFrame:
    """Factors replaced by R's ``as.integer(factor)`` (missing stays missing)."""
    out = df.copy()
    for col in out.columns:
        if isinstance(out[col].dtype, pd.CategoricalDtype):
            c = out[col].cat.codes.astype(float) + 1
            out[col] = c.where(c > 0)
    return out


def write_dta(name: str) -> Path:
    """``<name>.dta`` for the do-files: numbers as doubles, factors as R codes
    with value labels, strings as strings, dates as Stata dates."""
    out = CACHE / f"{name.replace('::', '_').replace('.', '_')}.dta"
    if not out.exists():
        raw = read_data(name)
        df = codes(raw)
        labels = {}
        for c in raw.columns:
            if isinstance(raw[c].dtype, pd.CategoricalDtype):
                labels[c] = {i + 1: str(v)[:80] for i, v in enumerate(raw[c].cat.categories)}
        df.columns = [c.replace(".", "_")[:32] for c in df.columns]
        labels = {c.replace(".", "_")[:32]: v for c, v in labels.items()}
        for c in df.columns:
            if df[c].dtype == object:
                df[c] = df[c].astype(str).where(df[c].notna(), "")
        df.to_stata(out, write_index=False, version=118, value_labels=labels or None)
    return out


# --- simulations -------------------------------------------------------------
# R's set.seed() draws cannot be reproduced outside R, so each simulation is
# drawn once here with NumPy and both programs read the same numbers.

def sim_iv(n: int = 100) -> pd.DataFrame:
    """Section 7.2: one sample of ``iv_data(R = 1, N = 100)``: x, e and w
    standard normal with cor(x, e) = 0.5, cor(x, w) = 0.2, cor(w, e) = 0;
    y = 1 + x + e and Exw = E(x | w) = 0.2 w."""
    rng = np.random.default_rng(702)
    cors = np.array([[1, 0.5, 0.2], [0.5, 1, 0], [0.2, 0, 1]])
    xew = rng.standard_normal((n, 3)) @ np.linalg.cholesky(cors).T
    df = pd.DataFrame(xew, columns=["x", "e", "w"]).round(12)
    df["Exw"] = 0.2 * df.w
    df["y"] = 1 + df.x + df.e
    return df


SIMS = {"sim_iv": sim_iv}


def sim(name: str) -> pd.DataFrame:
    """The draws of simulation ``name``, written once to ``<cache>/<name>.csv``."""
    out = CACHE / f"{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        SIMS[name]().to_csv(out, index=False)
    return pd.read_csv(out)


if __name__ == "__main__":
    for d in [*DATASETS, *EXTRA]:
        write_dta(d)
    for s in SIMS:
        sim(s)
    print(CACHE, len(DATASETS), "datasets,", len(SIMS), "simulations")
