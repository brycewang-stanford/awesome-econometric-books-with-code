"""Helpers for the Wodtke-Zhou chapter scripts: results in the shape tools/compare.py reads.

The authors' Stata module ``cmed`` reports point estimates only (its standard
errors come from a bootstrap, which the parity run leaves out), so most
examples are named numbers without standard errors (``scalars``). Stata 18's
own ``mediate`` and ``margins`` give standard errors too (``mediation`` and
``mfx`` keep them).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd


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


def mfx(*tables: pd.DataFrame) -> Fit:
    """``sp.margins`` tables (one row each, in order) as m1, m2, ... with standard errors."""
    t = pd.concat(tables, ignore_index=True)
    names = [f"m{j + 1}" for j in range(len(t))]
    return Fit(pd.Series(t["dy/dx"].to_numpy(), index=names),
               pd.Series(t["se"].to_numpy(), index=names))


def mediation(r, nobs: Optional[int] = None) -> Fit:
    """NIE, NDE and TE of ``sp.mediate(inference='robust')``, with standard errors (Stata ``mediate``)."""
    t = r.detail.set_index("effect")
    names = ["NIE", "NDE", "TE"]
    return Fit(t.loc[names, "estimate"].astype(float), t.loc[names, "se"].astype(float), nobs)


def effects(r) -> dict:
    """Point estimates of ``sp.mediate``: {'NIE', 'NDE', 'TE'} whatever the inference."""
    t = r.detail.set_index("effect")["estimate"]
    if "NIE" in t.index:
        return {"NIE": t["NIE"], "NDE": t["NDE"], "TE": t["TE"]}
    return {"NIE": t["ACME (indirect)"], "NDE": t["ADE (direct)"], "TE": t["Total Effect"]}


def std(x: pd.Series) -> pd.Series:
    """Stata ``egen std()``: mean 0 and standard deviation 1 (n - 1) on the rows given."""
    return (x - x.mean()) / x.std(ddof=1)


NLSY_C = ["female", "black", "hispan", "paredu", "parprof", "parinc_prank", "famsize", "afqt3"]


def nlsy(*mediators: str):
    """NLSY79 analytic sample: complete on CES-D, att22, the mediators and C; std. CES-D as ``y``."""
    from cma_data import read

    d = read("nlsy79BK_ed2")
    d = d.dropna(subset=["cesd_age40", "att22", *mediators, *NLSY_C]).copy()
    d["y"] = std(d["cesd_age40"])
    return d.reset_index(drop=True)


def momcol(momedu: pd.Series) -> pd.Series:
    """``recode momedu (0/12=0) (13/20=1), gen(momcol)``; other values missing."""
    out = pd.Series(np.nan, index=momedu.index)
    out[(momedu >= 0) & (momedu <= 12)] = 0.0
    out[(momedu >= 13) & (momedu <= 20)] = 1.0
    return out


def linmed(data: pd.DataFrame, y: str, d: str, mediators, covariates, interaction: bool = True) -> dict:
    """``cmed linear`` (``linmed``) with a block of mediators, from ``sp.regress`` fits.

    Each mediator is regressed on D and the centred covariates; the outcome on
    D, the mediators (and D x mediator if ``interaction``) and the centred
    covariates. The effects of D = 1 vs 0 are then the products of
    coefficients ``linmed`` uses (evaluated at the covariate means):
    NDE = g_D + sum_k g_DMk b0_k, NIE = sum_k b_Dk (g_Mk + g_DMk), ATE = NDE + NIE.
    """
    import statspai as sp

    X = data.copy()
    for c in covariates:
        X[c] = X[c] - X[c].mean()
    rhs = " + ".join(covariates)
    b0, bd = {}, {}
    for m in mediators:
        p = sp.regress(f"{m} ~ {d} + {rhs}", X).params
        b0[m], bd[m] = p[next(t for t in p.index if t in ("Intercept", "_cons", "const"))], p[d]
    terms = [d, *mediators]
    if interaction:
        for m in mediators:
            X[f"{d}_x_{m}"] = X[d] * X[m]
            terms.append(f"{d}_x_{m}")
    g = sp.regress(f"{y} ~ {' + '.join(terms)} + {rhs}", X).params
    gx = {m: (g[f"{d}_x_{m}"] if interaction else 0.0) for m in mediators}
    nde = g[d] + sum(gx[m] * b0[m] for m in mediators)
    nie = sum(bd[m] * (g[m] + gx[m]) for m in mediators)
    return {"ATE": nde + nie, "NDE": nde, "NIE": nie}


def linpath(data: pd.DataFrame, y: str, d: str, mediators, covariates, interaction: bool = True) -> dict:
    """``cmed linear ..., paths`` (``linpath``): path-specific effects from nested ``linmed`` fits.

    ``mediators`` in causal order, M1 first. With K mediators, PSE_DY is the
    NDE of {M1..MK}; PSE_DMkY = NDE{M1..Mk-1} - NDE{M1..Mk} for k > 1;
    PSE_DM1Y is the NIE of {M1}; ATE is the ATE of {M1}.
    """
    K = len(mediators)
    fits = {k: linmed(data, y, d, mediators[:k], covariates, interaction) for k in range(1, K + 1)}
    out = {"ATE": fits[1]["ATE"], "PSE_DY": fits[K]["NDE"]}
    for k in range(K, 1, -1):
        out[f"PSE_DM{k}Y"] = fits[k - 1]["NDE"] - fits[k]["NDE"]
    out["PSE_DM1Y"] = fits[1]["NIE"]
    return out
