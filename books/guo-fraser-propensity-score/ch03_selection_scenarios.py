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
# # Chapter 3 — Counterfactual framework: five simulated selection scenarios
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Sections
# 3.3–3.4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# The authors generate five data sets in SAS (400 observations each: an
# outcome `y`, a covariate `x`, a treatment `ww` and the error `e`); the files
# `sim1_1.dat` … `sim1_5.dat` are on the book's site. For each scenario the
# book compares OLS, nearest-neighbour matching on `x` and stratification on
# `x`.
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `regress y ww x` | `sp.regress("y ~ ww + x", d)` | `regress y ww x` |
# | `nnmatch y ww x, tc(att) m(1)` | `sp.match(d, y="y", treat="ww", covariates=["x"], method="nnmatch", estimand="ATT", n_matches=1, metric="ivariance")` | `teffects nnmatch (y x) (ww), atet nneighbor(1) metric(ivariance)` |
# | `by x: ttest y, by(ww)` | `sp.ttest(d_k, "y", by="ww")` per stratum | `ttest y if x == k, by(ww)` |
#
# **The book's numbers.** The authors ran the user-written `nnmatch`
# (Abadie et al., 2004). Its point estimates equal `teffects nnmatch` with the
# inverse-variance metric; its default standard error assumes a constant
# conditional variance, while `teffects` (and StatsPAI) report the robust
# Abadie–Imbens standard error with two matches for the variance. The
# standard errors here therefore differ from the book's.
#
# **Not covered.** The SAS data generation (the generated files are used);
# the scatter plots; `sum` and `correlate`, which only describe the data.
#
# Original code for this chapter:
# [`PSA-Chapter3-text.doc`](original/stata/PSA-Chapter3-text.doc)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read
from gffit import Fit, merge, ttest_fit

def sim(k):
    d = read(f"ch3/sim1_{k}")
    d.columns = ["y", "x", "ww", "e"]          # infile y x ww e
    return d

# %% [markdown]
# ## 3.3 — OLS and nearest-neighbour matching, scenarios 1–5
#
# ```stata
# infile y x ww e using sim1_1.dat, clear
# nnmatch y ww x, tc(att) m(1)
# nnmatch y ww x, tc(att) m(4)
# regress y ww x
# ```

# %%
for k in range(1, 6):
    d = sim(k)
    globals()[f"ex3_3_ols_s{k}"] = sp.regress("y ~ ww + x", data=d)
    for m in (1, 4):
        globals()[f"ex3_3_nn{m}_s{k}"] = sp.match(d, y="y", treat="ww", covariates=["x"], method="nnmatch",
                                                  estimand="ATT", n_matches=m, metric="ivariance")
    print(f"scenario {k}: OLS {ex3_3_ols_s1.params['ww'] if k == 1 else globals()[f'ex3_3_ols_s{k}'].params['ww']:.4f}",
          f"ATT m=1 {globals()[f'ex3_3_nn1_s{k}'].estimate:.4f}", f"ATT m=4 {globals()[f'ex3_3_nn4_s{k}'].estimate:.4f}")

# %% [markdown]
# ## 3.4 — Stratification on `x`
#
# In scenarios 1 and 2 `x` takes the values 1–4 and the book runs
# `by x: ttest y, by(ww)`. In scenarios 3–5 `x` is continuous; the book forms
# four groups `xx` with the quartiles typed in as constants. The strict
# inequalities leave an observation equal to a cut point in group 0; that
# rule is kept.
#
# ```stata
# gen xx=0
# replace xx=1 if x < -.5668396
# replace xx=2 if x > -.5668396 & x < .1633002
# ...
# by xx: ttest y, by(ww)
# ```

# %%
CUTS = {3: (-.5668396, .1633002, .7592185), 4: (-.4711682, .152444, .7611892), 5: (-.502991, .1312795, .7570792)}

def strata(d, k):
    if k in (1, 2):
        return d["x"]
    c1, c2, c3 = np.float32(CUTS[k])            # Stata compares float x with float constants
    x = d["x"].astype(np.float32)
    xx = pd.Series(0, index=d.index)
    xx[x < c1] = 1
    xx[(x > c1) & (x < c2)] = 2
    xx[(x > c2) & (x < c3)] = 3
    xx[x > c3] = 4
    return xx

for k in range(1, 6):
    d = sim(k)
    d["xx"] = strata(d, k)
    fits = [ttest_fit(sp.ttest(d[d.xx == g], "y", by="ww"), f"_{int(g)}") for g in sorted(d.xx.unique())
            if d.loc[d.xx == g, "ww"].nunique() == 2]
    globals()[f"ex3_4_strat_s{k}"] = merge(*fits)
    print(f"scenario {k}\n", globals()[f"ex3_4_strat_s{k}"].params.round(4).to_string())
