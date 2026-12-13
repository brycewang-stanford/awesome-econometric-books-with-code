# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 11 — Flexible methods for counts: patents in 1979
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 11, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch11.do`](stata/ch11.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: patents of
# 346 US firms in 1979 (the last year of the Chapter 9 panel) with the log
# of five years' R&D spending summed, `LOGRandD`.
#
# | Stata | StatsPAI |
# |---|---|
# | `poisson y x, vce(robust)` | `sp.poisson(f, data=d, robust="robust")` |
# | `nbreg y [x], vce(robust)` | `sp.nbreg(f, data=d, robust="robust")` |
# | `predict p, pr(0, k)` | `scipy.stats.poisson.cdf` / `nbinom.cdf` at the fitted mean |
# | `correlate yhat y` | `np.corrcoef` |
#
# How the book's numbers compare: the authors build `LOGRandD` as a float
# variable; the reference run stores it in double precision, as Python
# does, so the two read the same numbers (the difference is below 1e-7).
#
# Not covered: the series-expansion models of Table 11.1, which the
# authors fit with `ml` and hand-written likelihoods (NB2 times a squared
# polynomial, NB2P1, and the Poisson polynomial models PP1–PP3; StatsPAI has
# no maximum-likelihood routine for a user-written likelihood), the
# two-component NB2 finite mixture (`sp.fmm` has Poisson, Gaussian and
# logit components but no negative binomial), the kernel regressions of
# Section 11.4 (the R `np` package in `racd11.R` and the tabulation in
# `racd11p2.do`), and the graphs.
#
# Original code for this chapter: [`racd11.do`](original/racd11.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import nbinom, poisson

from racd_data import read
from racdfit import nbfull, summ, vec

d = read("racd09data").astype(float)
d["LOGRandD"] = np.log(np.exp(d[["LOGR", "LOGR1", "LOGR2", "LOGR3", "LOGR4", "LOGR5"]]).sum(axis=1))
d = d[d.YEAR == 5].reset_index(drop=True)
X = ["LOGRandD", "LOGK", "SCISECT"]
f = "PAT ~ " + " + ".join(X)
y = d.PAT.to_numpy()

# %% [markdown]
# ## 11.3 Patents: the data
#
# ```stata
# generate LOGRandD = ln(exp(LOGR)+exp(LOGR1)+...+exp(LOGR5))
# keep if YEAR==5
# summarize PAT $XLIST
# ```

# %%
sec11_3_summ = summ(d, ["PAT"] + X)
print(pd.Series(sec11_3_summ.params).round(3))

# %% [markdown]
# ## 11.3 Poisson and NB2 (Table 11.1, first two columns)
#
# ```stata
# poisson PAT $XLIST, vce(robust)
# nbreg PAT, vce(robust)
# nbreg PAT $XLIST, vce(robust)
# ```

# %%
p = sp.poisson(f, data=d, robust="robust")
sec11_3_poisson = p
sec11_3_poisson_ll = p.model_info["ll"]
nbi = sp.nbreg("PAT ~ 1", data=d, robust="robust")
sec11_3_nb_int = nbfull(nbi, "PAT", ["_cons"])
nb = sp.nbreg(f, data=d, robust="robust")
sec11_3_nb2 = nbfull(nb, "PAT", X + ["_cons"])
sec11_3_nb2_ll = nb.model_info["ll"]
print(nb.summary())

# %% [markdown]
# ## 11.3 Fitted cumulative frequencies (Table 11.2)
#
# The share of firms with at most 0, 1, 2, 5, …, 500 patents and the average
# fitted probability `Pr(y ≤ c)` of each model; the authors' last cell uses
# `pr(0, 1000)`.
#
# ```stata
# predict ple5, pr(0,5)          // after poisson, nbreg PAT, nbreg PAT $XLIST
# sum yle* ple* nbintle* nble*
# ```

# %%
CUTS = [0, 1, 2, 5, 10, 20, 50, 100, 300, 500]


def xb(m):
    return m.params["Intercept"] + d[X].to_numpy() @ m.params[X].to_numpy()


mu_p = np.exp(xb(p))
mu_i = np.full(len(d), np.exp(nbi.params["Intercept"]))
mu_nb = np.exp(xb(nb))
a_i, a_nb = nbi.model_info["dispersion"], nb.model_info["dispersion"]


def nbcdf(c, mu, a):
    return nbinom.cdf(c, 1 / a, 1 / (1 + a * mu))


top = {c: (1000 if c == 500 else c) for c in CUTS}
sec11_3_cum_actual = vec({f"yle{c}": (y <= c).mean() for c in CUTS})
sec11_3_cum_poisson = vec({f"ple{c}": poisson.cdf(top[c], mu_p).mean() for c in CUTS})
sec11_3_cum_nb_int = vec({f"nbintle{c}": nbcdf(top[c], mu_i, a_i).mean() for c in CUTS})
sec11_3_cum_nb2 = vec({f"nble{c}": nbcdf(top[c], mu_nb, a_nb).mean() for c in CUTS})
print(pd.DataFrame({"actual": sec11_3_cum_actual.params.to_numpy(),
                    "Poisson": sec11_3_cum_poisson.params.to_numpy(),
                    "NB2 no x": sec11_3_cum_nb_int.params.to_numpy(),
                    "NB2": sec11_3_cum_nb2.params.to_numpy()}, index=CUTS).round(3))

# %% [markdown]
# ## 11.3 R-squared of the NB2 fit
#
# The squared correlation of `y` and `ŷ`, and the Li–Racine version, which
# centres both at the mean of `y`.
#
# ```stata
# predict yhat, n
# correlate yhat PAT
# display "Li and Racine R-squared = " Rnumerator^2 / (Rdenominator1*Rdenominator2)
# ```

# %%
sec11_3_r2_corr = float(np.corrcoef(mu_nb, y)[0, 1] ** 2)
yb = y.mean()
sec11_3_r2_liracine = float(((y - yb) * (mu_nb - yb)).sum() ** 2 / (((y - yb) ** 2).sum() * ((mu_nb - yb) ** 2).sum()))
print(round(sec11_3_r2_corr, 4), round(sec11_3_r2_liracine, 4))

# %% [markdown]
# ## 11.3 Modal predictions of the NB2
#
# The authors' loop keeps the last count whose probability exceeds that of
# the count below it, which is the mode of a unimodal distribution; the
# counts are then grouped (0, 1, 2–5, 6–20, 21–50, 51–100, 101–200,
# 201–300, 301–600).

# %%
k = np.arange(601)
pmf = nbinom.pmf(k[None, :], 1 / a_nb, 1 / (1 + a_nb * mu_nb[:, None]))
up = pmf[:, 1:] > pmf[:, :-1]
mode = np.where(up.any(axis=1), 600 - np.argmax(up[:, ::-1], axis=1), 0)
bins = [(0, 0, 0), (1, 1, 1), (2, 5, 2), (6, 20, 6), (21, 50, 31), (51, 100, 51), (101, 200, 101),
        (201, 300, 201), (301, 600, 301)]


def group(v):
    out = np.asarray(v, dtype=float).copy()
    for lo, hi, lab in bins:
        out[(v >= lo) & (v <= hi)] = lab
    return out


sec11_3_mode_hits = int((y == mode).sum())
sec11_3_mode_hits_grouped = int((group(y) == group(mode)).sum())
sec11_3_mode_mean = float(mode.mean())
print(pd.crosstab(group(y), group(mode), rownames=["PAT"], colnames=["mode"]))
