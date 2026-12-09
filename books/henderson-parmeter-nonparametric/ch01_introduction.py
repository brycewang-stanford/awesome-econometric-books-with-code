# %% [markdown]
# # Chapter 1 — Introduction
#
# Henderson and Parmeter, *Applied Nonparametric Econometrics* (Cambridge,
# 2015), Chapter 1, re-run with StatsPAI. Stata reference:
# [`stata/ch01.do`](stata/ch01.do).
#
# | Book (R, authors' code) | StatsPAI | Stata |
# |---|---|---|
# | `kdensity(x, bw)` (Gaussian kernel) | `sp.kdensity(d, x, bandwidth=h, kernel="gaussian", grid=x)` | `kdensity x, kernel(gaussian) bwidth(h) at(x)` |
# | `lm(log.income ~ age + age.square)` | `sp.regress` | `regress` |
# | `lcls(y, x, h)` (local constant) | `sp.lpoly(..., degree=0, kernel="gaussian")` | `lpoly y x, degree(0) kernel(gaussian) bwidth(h) at(x)` |
# | `llls(y, x, h)` (local linear) | `sp.lpoly(..., degree=1, kernel="gaussian")` | `lpoly y x, degree(1) kernel(gaussian) bwidth(h) at(x)` |
# | `llls.lscv(y, x)` (LSCV bandwidth, `bobyqa`) | `sp.lpoly(..., bandwidth="cv", degree=1, kernel="gaussian").bandwidth` | `npregress kernel y x, estimator(linear) kernel(gaussian)`, `e(bwidth)` |
# | wild bootstrap of `llls`, B = 399 | loop over `sp.lpoly` | loop over `lpoly` on the same draws |
#
# **How these numbers compare with the book's.** Every kernel estimate is
# evaluated at the sample points, sorted, as the authors do.
#
# - The authors' `kdensity()` divides the kernel sum by (n − 1)·h, not
#   n·h, although it does not leave the own observation out. Their
#   densities are therefore n/(n − 1) times the usual estimate (152/151 for
#   the CO₂ data), which is what StatsPAI and Stata compute.
# - The bandwidth of the Anglin–Gençay fit is the least-squares
#   cross-validation (LSCV) bandwidth of the local-linear estimator, which
#   the authors find with `bobyqa`. StatsPAI's `sp.lpoly(bandwidth="cv")`
#   minimises the same leave-one-out criterion (the NumPy translation of the
#   authors' code, `hpfit.llls_lscv_bw`, is printed next to it); Stata's
#   `npregress kernel` minimises it too, with tight tolerances
#   (its default stops at 0.2378). StatsPAI's bandwidth is then handed to
#   both StatsPAI and Stata for the fit and the bootstrap.
# - The wild-bootstrap multipliers (Mammen's two-point distribution) are
#   drawn once with NumPy; Stata loops over the same draws. R's draws
#   (`set.seed(123456)`) cannot be reproduced, so the bands differ from the
#   book's figure by bootstrap noise.
#
# **Not covered:** the figures themselves (the plotted values are compared).
#
# Original code for this chapter: [`chapter1.replicate.R`](original/chapter1.replicate.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from anp_data import read
from hpfit import llls_lscv_bw, mammen, rot, save_derived, vec

# %% [markdown]
# ## 1.1 — Per capita CO₂ emissions, 1960 and 2005
#
# Gaussian kernel, bandwidth 1.06·sd·n^(−1/5).
# Stata: `kdensity pcemission_1960, kernel(gaussian) bwidth(h) at(pcemission_1960)`.

# %%
co2 = read("co2.emissions")
x60 = np.sort(co2["pcemission.1960"].to_numpy(float))
x05 = np.sort(co2["pcemission.2005"].to_numpy(float))
h60, h05 = rot(x60), rot(x05)
k60 = sp.kdensity(pd.DataFrame({"x": x60}), "x", bandwidth=h60, kernel="gaussian", grid=x60)
k05 = sp.kdensity(pd.DataFrame({"x": x05}), "x", bandwidth=h05, kernel="gaussian", grid=x05)
sec1_1_co2_1960 = vec(k60.density)
sec1_1_co2_2005 = vec(k05.density)
print(f"bandwidths: 1960 {h60:.6f}, 2005 {h05:.6f}")
print(pd.DataFrame({"x1960": x60, "f1960": k60.density, "x2005": x05, "f2005": k05.density}).describe())

# %% [markdown]
# ## 1.2 — Ullah (1985): log income on age
#
# Quadratic OLS and the local-constant estimator at the rule-of-thumb
# bandwidth, on SemiPar's `age.income` (205 Canadian workers).
# Stata: `regress log_income age agesq`; `lpoly log_income age, degree(0) kernel(gaussian) bwidth(h) at(age)`.

# %%
ai = read("age.income").rename(columns={"log.income": "log_income"})
ai["agesq"] = ai["age"] ** 2
sec1_2_ols = sp.regress("log_income ~ age + agesq", data=ai)
print(sec1_2_ols.summary())

h_ullah = rot(ai["age"])
lc = sp.lpoly(ai, "log_income", "age", bandwidth=h_ullah, degree=0, kernel="gaussian",
              grid=ai["age"].to_numpy(float), ci=False)
sec1_2_lcls = vec(lc.fitted)
print(f"bandwidth {h_ullah:.6f}; fitted values at ages 21, 40, 65:",
      np.round(np.interp([21, 40, 65], ai["age"], lc.fitted), 4))

# %% [markdown]
# ## 1.3 — Anglin and Gençay (1996): log price on log lot size
#
# Local-linear fit at the LSCV bandwidth, then wild-bootstrap standard
# errors of the fit (B = 399).
# Stata: `npregress kernel sell lot, estimator(linear) kernel(gaussian)
# noderivatives tolerance(1e-10) ltolerance(1e-12) iterate(200)` for the
# bandwidth; `lpoly sell lot, degree(1) kernel(gaussian) bwidth(h) at(lot)`,
# and the same in a loop over the shared bootstrap samples.

# %%
ag = read("anglin.gencay.1996")
ag = ag.iloc[np.argsort(ag["lot"].to_numpy(), kind="stable")].reset_index(drop=True)
ag = pd.DataFrame({"sell": np.log(ag["sell"].to_numpy(float)), "lot": np.log(ag["lot"].to_numpy(float))})
h_ag = float(sp.lpoly(ag, "sell", "lot", bandwidth="cv", degree=1, kernel="gaussian",
                      grid=ag["lot"].to_numpy(float), ci=False).bandwidth)
sec1_3_lscv_bw = h_ag
print(f"rule of thumb {rot(ag['lot']):.6f}; LSCV bandwidth: StatsPAI {h_ag:.8f}, "
      f"authors' criterion in NumPy {llls_lscv_bw(ag['sell'], ag['lot']):.8f}")

grid = ag["lot"].to_numpy(float)
ll = sp.lpoly(ag, "sell", "lot", bandwidth=h_ag, degree=1, kernel="gaussian", grid=grid, ci=False)
sec1_3_llls = vec(ll.fitted)

# %%
reps = 399
w = mammen(len(ag), reps)
resid = ag["sell"].to_numpy() - ll.fitted
boot = np.empty((len(ag), reps))
for b in range(reps):
    d = pd.DataFrame({"sell": ll.fitted + w[:, b] * resid, "lot": grid})
    boot[:, b] = sp.lpoly(d, "sell", "lot", bandwidth=h_ag, degree=1, kernel="gaussian",
                          grid=grid, ci=False).fitted
sec1_3_boot_se = vec(boot.std(axis=1, ddof=1))
print("bootstrap s.e. of the fit: min, median, max",
      np.round(np.percentile(boot.std(axis=1, ddof=1), [0, 50, 100]), 5))

# the numbers Stata needs: the bandwidths and the multipliers
save_derived("ch01_bw", pd.DataFrame({"h60": [h60], "h05": [h05], "h_ullah": [h_ullah], "h_ag": [h_ag]}))
save_derived("ch01_wild", pd.DataFrame(w, columns=[f"w{b + 1}" for b in range(reps)]))
