"""Put StatsPAI's RD results in the shape of the Stata parity export.

``tools/compare.py`` compares an example term by term (by position) when it
has ``params`` and ``std_errors``. The rdrobust family does not return a
coefficient vector, so each helper below builds one, in the order the
book-local Stata helpers (``stata/pr*.ado``) write it:

=============  ======================================================
``rd``         rdrobust: tau_cl (conventional s.e.), tau_bc (robust
               s.e.), h_l, h_r, b_l, b_r, N_h_l, N_h_r; N
``bw``         rdbwselect: h_l, h_r, b_l, b_r of each selector; N
``plot``       rdplot: number of bins on each side, the coefficients of
               the global polynomial on each side; N
``dens``       rddensity: density left and right (jackknife s.e.), T,
               p-value, h_l, h_r, N_h_l, N_h_r
``ri``         rdrandinf: observed statistic, large-sample p-value,
               observations left and right in the window
``ws``         rdwinselect: per window the binomial p-value, the counts
               and the window's length right of the cutoff (plus the
               balance p-value when it is a large-sample one)
``bins``       rdplot, genvars: per bin the mean of y (its s.e.), the
               number of observations and the bin's edges
``summ``       summarize, detail: mean (sd), min, quartiles, max, N
``mc``         rdmc / rdms: per cutoff (then weighted and pooled) the
               coefficient (robust s.e.), h_l, h_r, N_h
=============  ======================================================

Entries without a standard error carry 0, as in the Stata export.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np
import pandas as pd


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def _fit(rows: Sequence[tuple], nobs: Optional[int] = None) -> Fit:
    names = [r[0] for r in rows]
    b = pd.Series([float(r[1]) for r in rows], index=names)
    se = pd.Series([float(r[2]) if len(r) > 2 else 0.0 for r in rows], index=names)
    return Fit(b, se, nobs)


def _pair(v) -> tuple:
    if isinstance(v, (tuple, list, np.ndarray)):
        return float(v[0]), float(v[1])
    return float(v), float(v)


def rd(res) -> Fit:
    """An ``sp.rdrobust`` result, as ``prd`` exports ``rdrobust``."""
    mi = res.model_info
    h_l, h_r = _pair(mi["bandwidth_h"])
    b_l, b_r = _pair(mi["bandwidth_b"])
    cl, rb = mi["conventional"], mi["robust"]
    return _fit(
        [
            ("tau_cl", cl["estimate"], cl["se"]),
            ("tau_bc", rb["estimate"], rb["se"]),
            ("h_l", h_l), ("h_r", h_r), ("b_l", b_l), ("b_r", b_r),
            ("N_h_l", mi["n_effective_left"]), ("N_h_r", mi["n_effective_right"]),
        ],
        nobs=int(mi["n_left"] + mi["n_right"]),
    )


def bw(table: pd.DataFrame, selectors: Sequence[str], nobs: int) -> Fit:
    """An ``sp.rdbwselect`` table, as ``prbw`` exports ``rdbwselect``."""
    t = table.set_index("method")
    rows = []
    for s in selectors:
        rows += [
            (f"h_l_{s}", t.loc[s, "h_left"]), (f"h_r_{s}", t.loc[s, "h_right"]),
            (f"b_l_{s}", t.loc[s, "b_left"]), (f"b_r_{s}", t.loc[s, "b_right"]),
        ]
    return _fit(rows, nobs=nobs)


def plot(fig) -> Fit:
    """The numbers of an ``sp.rdplot`` figure, as ``prplot`` exports ``rdplot``."""
    d = fig.rdplot_data
    coef = np.asarray(d["coef"])
    rows = [("J_l", d["J"][0]), ("J_r", d["J"][1])]
    rows += [(f"coef_l{j + 1}", v) for j, v in enumerate(coef[:, 0])]
    rows += [(f"coef_r{j + 1}", v) for j, v in enumerate(coef[:, 1])]
    return _fit(rows, nobs=int(sum(d["N"])))


def dens(res) -> Fit:
    """An ``sp.rddensity`` result, as ``prdens`` exports ``rddensity``."""
    mi = res.model_info
    return _fit(
        [
            ("f_l", mi["density_left"], mi["se_left"]),
            ("f_r", mi["density_right"], mi["se_right"]),
            ("T_q", res.estimate), ("pv_q", res.pvalue),
            ("h_l", mi["bandwidth_left"]), ("h_r", mi["bandwidth_right"]),
            ("N_h_l", mi["n_eff_left"]), ("N_h_r", mi["n_eff_right"]),
        ]
    )


def ri(res) -> Fit:
    """An ``sp.rdrandinf`` result, as ``prri`` exports ``rdrandinf``."""
    mi = res.model_info
    return _fit(
        [
            ("obs_stat", res.estimate), ("asy_pval", mi["pvalue_asymptotic"]),
            ("N_left", mi["n_left"]), ("N_right", mi["n_right"]),
        ]
    )


def ws(table: pd.DataFrame, approx: bool) -> Fit:
    """An ``sp.rdwinselect`` table, as ``prws`` exports ``rdwinselect``.

    With ``approx`` the balance p-values are large-sample ones and are
    compared too; otherwise they are permutation p-values (compared
    separately as Monte Carlo numbers). StatsPAI gives the window's right
    end on the scale of the score; Stata's ``r(results)`` gives its length
    from the cutoff, so the cutoff is subtracted (it matters only when the
    cutoff is not 0).
    """
    c = float(table.attrs.get("cutoff", 0) or 0)
    rows = []
    for j, r in enumerate(table.itertuples(index=False), start=1):
        if approx:
            rows.append((f"bal{j}", r.p_value))
        rows += [
            (f"bin{j}", r.binom_pvalue),
            (f"n{j}", r.n_left, r.n_right),
            (f"w{j}", r.window_right - c),
        ]
    return _fit(rows)


def summ(data: pd.DataFrame, variables: Sequence[str]) -> Fit:
    """``sp.sumstats`` with Stata's percentiles, as ``psum`` exports ``summarize, detail``."""
    s = sp_sumstats(data, variables)
    rows = []
    for v in variables:
        r = s.loc[v]
        rows += [
            (f"mean_{v}", r["Mean"], r["Std. Dev."]),
            (f"min_{v}", r["Min"]), (f"p25_{v}", r["P25"]), (f"p50_{v}", r["Median"]),
            (f"p75_{v}", r["P75"]), (f"max_{v}", r["Max"]), (f"N_{v}", r["N"]),
        ]
    return _fit(rows)


def sp_sumstats(data: pd.DataFrame, variables: Sequence[str]) -> pd.DataFrame:
    """The numbers of Stata's ``summarize, detail`` (N, mean, sd, quartiles, range)."""
    import statspai as sp

    return sp.sumstats(
        data, vars=list(variables), output="numeric", percentile_method="stata",
        stats=["n", "mean", "sd", "min", "p25", "p50", "p75", "max"],
    )


def mc(res, pooled: bool = False) -> Fit:
    """An ``sp.rdmc`` / ``sp.rdms`` result, as ``prmc`` exports ``rdmc`` / ``rdms``.

    With ``pooled`` (``rdmc``) the weighted average of the cutoff-specific
    estimates and the pooled estimate on the normalized score follow the
    cutoffs, as in Stata's ``e(coefs)``; the weighted average has no
    bandwidth (0) and its N is the sum over the cutoffs.
    """
    rows = []
    cols = list(res.cutoff_results)
    for j, c in enumerate(cols, start=1):
        h = _pair(c["bandwidth"])
        rows += [
            (f"coef{j}", c["estimate"], c["se_robust"]),
            (f"h_l{j}", h[0]), (f"h_r{j}", h[1]), (f"N_h{j}", c["n"]),
        ]
    if pooled:
        j = len(cols) + 1
        rows += [
            (f"coef{j}", res.pooled_estimate, res.pooled_se),
            (f"h_l{j}", 0.0), (f"h_r{j}", 0.0), (f"N_h{j}", sum(c["n"] for c in cols)),
        ]
        p = res.normalized
        h = _pair(p["bandwidth"])
        rows += [
            (f"coef{j + 1}", p["estimate"], p["se_robust"]),
            (f"h_l{j + 1}", h[0]), (f"h_r{j + 1}", h[1]), (f"N_h{j + 1}", p["n"]),
        ]
    return _fit(rows)


def bins(fig) -> Fit:
    """The bins of an ``sp.rdplot`` figure, as ``pbins`` exports ``rdplot, genvars``.

    Per bin j (left to right): ybar<j> = mean of y (its s.e.), n<j> = number
    of observations, edge<j> = lower (b) and upper (se) end of the bin.
    """
    vb = pd.DataFrame(fig.rdplot_data["vars_bins"]).sort_values("rdplot_mean_bin")
    rows = []
    for j, r in enumerate(vb.itertuples(index=False), start=1):
        se = 0.0 if np.isnan(r.rdplot_se_y) else r.rdplot_se_y
        rows += [
            (f"ybar{j}", r.rdplot_mean_y, se),
            (f"n{j}", r.rdplot_N),
            (f"edge{j}", r.rdplot_min_bin, r.rdplot_max_bin),
        ]
    return _fit(rows)
