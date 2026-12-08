"""Helpers for the tlverse handbook port: data preparation as tlverse does
it, and the files the Stata reference run reads.

* ``process_missing``: what ``tmle3::process_missing`` (and an sl3 task)
  does to the covariates: drop rows with a missing treatment or outcome,
  impute a missing covariate with its median (numeric) or mode (factor),
  and add ``delta_<var>`` (1 = observed) for each covariate that had a
  missing value.
* ``dummies``: R's treatment coding of factors (the first level in sorted
  order is the base) as numeric columns ``<var>_<k>``, k = 2, 3, ... the
  position of the level. The same names go to Stata, so ``tools/compare.py``
  pairs the coefficients by name.
* ``Fit`` / ``scalars``: several numbers as one example.
* ``write_stata_inputs``: every data set the do-files read, written once to
  ``<TLV_CACHE>/stata/`` (``python tlfit.py``). The random parts (folds, the
  simulated data of Chapter 9, the 600-row sample of Chapter 10) are drawn
  here with NumPy and fixed seeds, so Python and Stata use the same rows. The chapter scripts call the same
  functions and never read these files.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp

from tlv_data import CACHE, read

STATA = CACHE / "stata"

# Seeds of the random parts (NumPy, not R's: R's draws cannot be reproduced)
SEED_FOLDS_CH05 = 34729
SEED_FOLDS_CH06 = 4197
SEED_SAMPLE_CH10 = 34729
SEED_SIM_CH09 = 34729

W_TMLE = [  # 07-tmle3.R lines 27-41
    "month", "aged", "sex", "momage", "momedu", "momheight", "hfiacat",
    "Nlt18", "Ncomp", "watmin", "elec", "floor", "walls", "roof",
    "asset_wardrobe", "asset_table", "asset_chair", "asset_khat",
    "asset_chouki", "asset_tv", "asset_refrig", "asset_bike", "asset_moto",
    "asset_sewmach", "asset_mobile",
]
W_MED = ["momage", "momedu", "momheight", "hfiacat", "Nlt18", "Ncomp",
         "watmin", "elec", "floor", "walls", "roof"]  # 10-tmle3mediate.R
COVARS_SL3 = ["tr", "fracode", "month", "aged", "sex", "momage", "momedu",
              "momheight", "hfiacat", "Nlt18", "Ncomp", "watmin", "elec",
              "floor", "walls", "roof", "asset_wardrobe", "asset_table",
              "asset_chair", "asset_khat", "asset_chouki", "asset_tv",
              "asset_refrig", "asset_bike", "asset_moto", "asset_sewmach",
              "asset_mobile"]  # 06-sl3.R lines 41-57
W_CPP = ["apgar1", "apgar5", "gagebrth", "mage", "meducyrs", "sexn"]


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"coef": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def is_factor(s: pd.Series) -> bool:
    return not pd.api.types.is_numeric_dtype(s)


def process_missing(df: pd.DataFrame, W: list[str], A: str, Y: str):
    """tmle3::process_missing: returns (data, W with delta_ columns)."""
    d = df.dropna(subset=[A, Y]).reset_index(drop=True).copy()
    deltas = []
    for v in W:
        miss = d[v].isna()
        if not miss.any():
            continue
        if is_factor(d[v]):
            fill = d[v].mode().sort_values().iloc[0]
        else:
            fill = float(np.median(d.loc[~miss, v].astype(float)))
            d[v] = d[v].astype(float)
        d[v] = d[v].fillna(fill)
        d["delta_" + v] = (~miss).astype(float)
        deltas.append("delta_" + v)
    return d, list(W) + deltas


def levels(s: pd.Series) -> list:
    return sorted(s.dropna().unique().tolist())


def dummies(df: pd.DataFrame, cols: list[str]):
    """Numeric design columns in the order of ``cols``; factors -> <var>_<k>."""
    out, names = {}, []
    for c in cols:
        if is_factor(df[c]):
            lv = levels(df[c])
            for k, level in enumerate(lv[1:], start=2):
                nm = f"{c}_{k}"
                out[nm] = (df[c] == level).astype(float).to_numpy()
                names.append(nm)
        else:
            out[c] = df[c].astype(float).to_numpy()
            names.append(c)
    return pd.DataFrame(out, index=df.index), names


# ---------------------------------------------------------------- data sets
def washb() -> pd.DataFrame:
    d = read("washb_data")
    for c in d.columns:
        if not is_factor(d[c]):
            d[c] = d[c].astype(float)
    return d


def ch05_sample():
    """drop_na() then the first 500 rows (05-origami.R lines 125-127), the
    design of ``lm(whz ~ .)`` and 10 folds."""
    d = washb().dropna().iloc[:500].reset_index(drop=True)
    covars = [c for c in d.columns if c != "whz"]
    X, names = dummies(d, covars)
    X.insert(0, "whz", d["whz"].to_numpy())
    fold = sp.kfold_split(len(d), 10, seed=SEED_FOLDS_CH05)
    return X, names, np.asarray(fold)


def sl3_task():
    """The sl3 task of 06-sl3.R: impute + delta_ indicators, factors coded."""
    d, W = process_missing(washb(), COVARS_SL3, "tr", "whz")
    X, names = dummies(d, W)
    X.insert(0, "whz", d["whz"].to_numpy())
    fold = sp.kfold_split(len(d), 10, seed=SEED_FOLDS_CH06)
    return X, names, np.asarray(fold)


def tmle_data():
    """07-tmle3.R: process_missing on the 25 covariates, all 7 arms;
    ``trk`` is the position of the arm in sorted order (Control = 1)."""
    d, W = process_missing(washb(), W_TMLE, "tr", "whz")
    X, names = dummies(d, W)
    arms = levels(d["tr"])
    X.insert(0, "trk", d["tr"].map({a: i + 1 for i, a in enumerate(arms)}).astype(float))
    X.insert(0, "whz", d["whz"].to_numpy())
    return X, names, arms


def cpp_data():
    """07-tmle3.R exercise: cpp with haz observed, parity01 and haz01."""
    c = read("cpp")
    c = c[c["haz"].notna()].copy()
    c["parity01"] = np.where(c["parity"].isna(), np.nan, (c["parity"] > 0).astype(float))
    c["haz01"] = (c["haz"] > 0).astype(float)
    for v in W_CPP:
        c[v] = c[v].astype(float)
    d, W = process_missing(c.reset_index(drop=True), W_CPP, "parity01", "haz01")
    return d[["haz01", "parity01"] + W], W


def med_data():
    """10-tmle3mediate.R: 600 random rows, tr = (tr != Control)."""
    d = washb()
    rng = np.random.default_rng(SEED_SAMPLE_CH10)
    idx = np.sort(rng.choice(len(d), 600, replace=False))
    d = d.iloc[idx].reset_index(drop=True)
    d["tr"] = (d["tr"] != "Control").astype(float)
    d, W = process_missing(d, W_MED, "tr", "whz")
    X, names = dummies(d, W)
    for c in ["whz", "tr", "aged", "month"]:
        X[c] = d[c].astype(float).to_numpy()
    return X[["whz", "tr", "aged", "month"] + names], names


def shift_sim(n: int = 400) -> pd.DataFrame:
    """09-tmle3shift.R lines 55-64, drawn with NumPy: W1, W2 ~ Bern(0.5),
    A ~ N(2 W1, 1), Y ~ Bern(logit^-1(A + W1)) (the handbook's code uses
    only the first column of W)."""
    rng = np.random.default_rng(SEED_SIM_CH09)
    W1 = rng.binomial(1, 0.5, n)
    W2 = rng.binomial(1, 0.5, n)
    A = rng.normal(2 * W1, 1.0)
    Y = rng.binomial(1, 1 / (1 + np.exp(-(A + W1))))
    return pd.DataFrame({"W1": W1, "W2": W2, "A": A, "Y": Y}).astype(float)


def veteran():
    """11-tmle3survival.R: trt - 1, time = ceiling(time / 20)."""
    v = read("veteran").drop(columns=["Unnamed: 0"])
    v["trt"] = v["trt"] - 1
    v["time"] = np.ceil(v["time"] / 20)
    return v


def write_stata_inputs() -> None:
    STATA.mkdir(parents=True, exist_ok=True)
    kw = dict(index=False, float_format="%.17g")
    washb().to_csv(STATA / "washb.csv", **kw)
    X, names, fold = ch05_sample()
    X.assign(fold=fold + 1).to_csv(STATA / "ch05_sample.csv", **kw)
    (STATA / "ch05_names.txt").write_text(" ".join(names))
    read("AirPassengers").to_csv(STATA / "airpassengers.csv", **kw)
    X, names, fold = sl3_task()
    X.assign(fold=fold + 1).to_csv(STATA / "sl3_task.csv", **kw)
    (STATA / "sl3_names.txt").write_text(" ".join(names))
    read("chspred").to_csv(STATA / "chspred.csv", **kw)
    X, names, _ = tmle_data()
    X.to_csv(STATA / "tmle.csv", **kw)
    (STATA / "tmle_names.txt").write_text(" ".join(names))
    d, W = cpp_data()
    d.to_csv(STATA / "cpp.csv", **kw)
    read("data_bin").astype(float).to_csv(STATA / "data_bin.csv", **kw)
    X, names = med_data()
    X.to_csv(STATA / "med.csv", **kw)
    (STATA / "med_names.txt").write_text(" ".join(names))
    veteran().to_csv(STATA / "veteran.csv", **kw)
    shift_sim().to_csv(STATA / "shift_sim.csv", **kw)
    print(f"Stata inputs written to {STATA}")


if __name__ == "__main__":
    write_stata_inputs()
