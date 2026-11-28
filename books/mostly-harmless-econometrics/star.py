"""Tennessee STAR kindergarten sample as built by ``krueger.do`` (MHE Data Archive).

Used by Chapter 2 (Tables 2.2.1-2.2.2) and Chapter 8 (Table 8.2.1). The
public STAR file has no class identifiers; Krueger's program imputes them
from the school, the class type and the teacher's characteristics. Each
step below mirrors one block of ``krueger.do`` (and ``stata/star_prep.do``),
including Stata's single-precision storage of generated variables.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def _percentiles(regular: pd.DataFrame, score: str) -> pd.Series:
    """``sort score; gen p0 = 100*_n/_N; egen p = mean(p0), by(score)`` in regular classes."""
    s = regular[[score]].dropna().sort_values(score, kind="mergesort")
    s["p0"] = (100 * np.arange(1, len(s) + 1) / len(s)).astype("float32")
    return s.groupby(score)["p0"].mean().astype("float32").astype(float)


def _ipolate(x: pd.Series, known: pd.Series) -> pd.Series:
    """Stata ``ipolate y x, epolate`` when y is known at the points of ``known``."""
    kx, ky = known.index.to_numpy(float), known.to_numpy(float)
    xv = x.to_numpy(float)
    out = np.interp(xv, kx, ky)
    lo, hi = xv < kx[0], xv > kx[-1]
    out[lo] = ky[0] + (xv[lo] - kx[0]) * (ky[1] - ky[0]) / (kx[1] - kx[0])
    out[hi] = ky[-1] + (xv[hi] - kx[-1]) * (ky[-1] - ky[-2]) / (kx[-1] - kx[-2])
    out[np.isnan(xv)] = np.nan
    return pd.Series(out, index=x.index)


def _group(df: pd.DataFrame, cols: list[str], mask=None) -> pd.Series:
    """Stata ``egen g = group(cols) [if mask]``: 1, 2, ... in sorted order; missing otherwise."""
    use = df[cols].notna().all(axis=1)
    if mask is not None:
        use &= mask
    keys = df.loc[use, cols].apply(tuple, axis=1)
    codes = {k: i + 1 for i, k in enumerate(sorted(set(keys)))}
    return keys.map(codes).reindex(df.index).astype(float)


def krueger_kindergarten(webstar: pd.DataFrame) -> pd.DataFrame:
    """Kindergarten STAR pupils with ``pscore``, ``classid`` and class size ``cs``."""
    regular = webstar[webstar.cltypek > 1]
    pread = _percentiles(regular, "treadssk")
    pmath = _percentiles(regular, "tmathssk")

    k = webstar[webstar.stark == 1].copy()
    k["pr"] = _ipolate(k.treadssk, pread)
    k["pm"] = _ipolate(k.tmathssk, pmath).clip(lower=0)
    k["pscore"] = k[["pr", "pm"]].mean(axis=1).astype("float32").astype(float)

    k["classid1"] = _group(k, ["schidkn", "cltypek"])
    k["cs1"] = k.groupby("classid1")["classid1"].transform("count").reindex(k.index).fillna(0)
    teacher = ["classid1", "totexpk", "hdegk", "cladk"]
    k["classid2"] = _group(k, teacher, (k.cltypek == 1) & (k.cs1 >= 20))
    k["classid3"] = _group(k, teacher, (k.cltypek > 1) & (k.cs1 >= 30))
    k["classid"] = (k.classid1 * 100).fillna(0) + k.classid2.fillna(0) + k.classid3.fillna(0)
    k["cs"] = k.groupby("classid")["classid"].transform("size").astype(float)

    k["female"] = (k.ssex == 2).astype(float)
    k["nwhite"] = np.where(k.srace.isna(), np.nan, k.srace.between(2, 6).astype(float))
    return k
