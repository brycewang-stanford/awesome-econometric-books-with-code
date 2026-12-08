"""Helpers for the StatsPAI port of Molak, *Causal Inference and Discovery in Python*.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers here put StatsPAI's numbers in the shape the
book-local Stata helpers write them (``stata/pnum.ado``, ``stata/pest.ado``):

* ``scalars``: several plain numbers as one example (no standard errors);
* ``est``: one estimate with its standard error, plus named extras;
* ``write_sim``: the simulated data of a chapter, written as CSV to the data
  cache so that the Stata reference run reads exactly the numbers Python drew;
* ``kfold_ids`` and ``crossfit``: fixed cross-fitting folds, shared with Stata;
* ``shd_f1``: the structural Hamming distance and F1 of a learned graph, the way
  gCastle's ``MetricsDAG`` counts them (used where there is nothing to check
  against Stata).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.model_selection import KFold

from cidp_data import CACHE

SIM = CACHE / "sim"


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def est(b: float, se: float, **extras) -> Fit:
    """An estimate ``b`` with its standard error, and named extras without one."""
    p = pd.Series({"b": float(b), **{k: float(v) for k, v in extras.items()}})
    s = pd.Series({"b": float(se), **{k: 0.0 for k in extras}})
    return Fit(p, s)


def write_sim(name: str, df: pd.DataFrame) -> pd.DataFrame:
    """Write simulated data to ``<cache>/sim/<name>.csv`` for the Stata run."""
    SIM.mkdir(parents=True, exist_ok=True)
    df.to_csv(SIM / f"{name}.csv", index=False, float_format="%.17g")
    return df


def kfold_ids(n: int, k: int, seed: int = 123) -> np.ndarray:
    """scikit-learn's ``KFold(k, shuffle=True, random_state=seed)`` as one label (1..k) per row."""
    ids = np.zeros(n, dtype=int)
    for j, (_, test) in enumerate(KFold(n_splits=k, shuffle=True, random_state=seed).split(np.zeros(n))):
        ids[test] = j + 1
    return ids


def crossfit(model, X, y, folds, proba: bool = False) -> np.ndarray:
    """Out-of-fold predictions of ``model`` (fitted on the other folds)."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    out = np.zeros(len(y))
    for k in np.unique(folds):
        tr, te = folds != k, folds == k
        m = clone(model).fit(X[tr], y[tr])
        out[te] = m.predict_proba(X[te])[:, 1] if proba else m.predict(X[te])
    return out


def shd_f1(est_adj, true_adj) -> dict:
    """SHD, TPR, FDR and F1 of a learned graph against the true DAG, as gCastle's MetricsDAG.

    ``est_adj[i, j] = 1`` is an edge i -> j; an undirected edge is a 1 in both
    cells. gCastle counts an undirected edge whose skeleton is right as a
    true positive for the TPR/F1, and SHD adds one per missing, extra or
    wrongly oriented edge (an undirected edge counts as wrongly oriented).
    """
    B = (np.asarray(est_adj) != 0).astype(int)
    T = (np.asarray(true_adj) != 0).astype(int)
    d = B.shape[0]
    und = np.triu(B * B.T)                      # undirected pairs (i < j)
    dirB = B - und - und.T                     # directed edges only
    cond = set(zip(*np.nonzero(dirB)))
    cond_und = set(zip(*np.nonzero(und)))
    true = set(zip(*np.nonzero(T)))
    true_skel = true | {(j, i) for i, j in true}
    # true positives: directed edges in the right direction, undirected edges on the true skeleton
    tp = len([e for e in cond if e in true]) + len([e for e in cond_und if e in true_skel])
    pred_size = len(cond) + len(cond_und)
    rev = len([e for e in cond if (e[1], e[0]) in true])
    fp = len([e for e in cond if e not in true_skel]) + len([e for e in cond_und if e not in true_skel])
    tpr = tp / max(len(true), 1)
    fdr = (rev + fp) / max(pred_size, 1)
    prec = tp / max(pred_size, 1)
    f1 = 2 * prec * tpr / max(prec + tpr, 1e-12)
    # SHD on the skeleton plus orientation mistakes
    skel_B = ((B + B.T) > 0).astype(int)
    skel_T = ((T + T.T) > 0).astype(int)
    diff = np.triu(np.abs(skel_B - skel_T)).sum()
    wrong_dir = sum(1 for (i, j) in true if B[i, j] == 0 and B[j, i] == 1) + len(
        [e for e in cond_und if e in true_skel])
    return {"shd": int(diff + wrong_dir), "tpr": round(tpr, 4), "fdr": round(fdr, 4),
            "F1": round(f1, 4), "nnz": int(pred_size)}
