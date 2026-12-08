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
# # Chapter 4 — Using covariates in experimental design and analysis
#
# Gerber and Green, *Field Experiments* (2012), Chapter 4: the simulated
# sampling distributions of Figures 4.1 and 4.2 and the blocked experiment of
# Table 4.2 / Figure 4.3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `sd(diffinmean)` | `sp.sumstats` | `summarize` |
# | `estate(Y, Z, Xweak, prob)`, `lm(Y ~ Z + Xweak, weights = w)` | `sp.regress("Y ~ Z + Xweak", d, weights="w")` | `regress Y Z Xweak [aw=w]` |
# | `lm(Y ~ Z + Xweak + factor(blockvar))` | `sp.regress("Y ~ Z + Xweak + C(blockvar)", d)` | `regress Y Z Xweak i.blockvar` |
# | `genperms(Z, blockvar, maxiter=1000)`, `gendist`, `dispdist` | `sp.ri_test(..., strata="blockvar", stat=callable)` | `mata` over blocked draws |
#
# **Book's numbers.** The data of Figures 4.1–4.2 are the authors' 100,000
# simulated estimates, so their means and standard deviations are the
# book's. Figure 4.3's randomization distribution comes from 1,000 draws of
# R's generator; here StatsPAI and Stata each draw 10,000 blocked
# assignments (🎲), and the "true" standard error over the full schedule is
# computed on one shared set of 1,000 draws, so it can be checked exactly.
#
# **Not covered.** Histograms, densities and `resresplot` (a plot);
# `figure_4-3_resresplot.R` is the same program printing `$sd` instead of
# `$se`.
#
# Original code for this chapter:
# [`GerberGreenBook_Chapter4_Code_Figure_4_1_and_4_2.R`](original/GerberGreenBook_Chapter4_Code_Figure_4_1_and_4_2.R),
# [`GerberGreenBook_Chapter4_Code_Figure_4_3.R`](original/GerberGreenBook_Chapter4_Code_Figure_4_3.R),
# [`figure_4-3_resresplot.R`](original/figure_4-3_resresplot.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ffe_data import read
from ggfit import blocked_draws, scalars, write_draws, write_matrix

PARITY_MC = {}

# %% [markdown]
# ## Figures 4.1 and 4.2 — simulated sampling distributions
#
# The handle `wwpzgz8` is `GerberGreenBook_Chapter4_Simulated_TeacherOutput`
# (simple randomization), `t4b8h50` the blocked design with a strong
# predictor and `s4mw6xr` the one with a weak predictor.

# %%
teach = read("GerberGreenBook_Chapter4_Simulated_TeacherOutput")
s = sp.sumstats(teach, vars=["diffinmean", "diffinchangemeans"], stats=["mean", "sd"], output="dataframe")
print(s)
ex4_1_sd = scalars(mean_dim=teach.diffinmean.mean(), sd_dim=teach.diffinmean.std(),
                   mean_did=teach.diffinchangemeans.mean(), sd_did=teach.diffinchangemeans.std())
print(ex4_1_sd)

# %%
block = read("GerberGreenBook_Chapter4_Simulated_Teacheroutputblock")
weak = read("GerberGreenBook_Chapter4_Simulated_Teacheroutputblockweak")
ex4_2_sd = scalars(simple=teach.diffinmean.std(), block_strong=block.diffinmean.std(),
                   block_weak=weak.diffinmean.std())
print(ex4_2_sd)

# %% [markdown]
# Blocking on a strong predictor of the outcome narrows the sampling
# distribution most; on a weak predictor it barely helps.
#
# ## Figure 4.3 — a blocked experiment with a weak covariate (Table 4.2)
#
# ```r
# prob <- genprobexact(Z,blockvar); ate <- estate(Y,Z,Xweak,prob=prob)
# weights <- Z/prob + (1-Z)/(1-prob)
# summary(lm(Y~Z+Xweak,weights=weights))
# summary(lm(Y~Z+Xweak+factor(blockvar))); summary(lm(Y~Z+Xweak+factor(blockvar),weights=weights))
# ```

# %%
Y1 = [5, 15, 12, 19, 17, 18, 24, 11, 16, 25, 18, 21, 17, 24, 27, 26, 30, 37, 43, 39, 36, 27, 33, 37, 48, 39, 42, 37, 53, 50, 51, 43, 55, 49, 48, 52, 59, 52, 55, 63]
Y0 = [5, 5, 6, 9, 10, 11, 12, 13, 14, 19, 20, 20, 20, 21, 24, 25, 27, 27, 30, 32, 32, 32, 32, 35, 35, 37, 38, 38, 41, 42, 43, 44, 45, 47, 48, 51, 52, 52, 57, 62]
Xweak = [25, 12, 25, 27, 10, 24, 21, 25, 35, 28, 41, 38, 30, 20, 24, 26, 22, 34, 37, 21, 40, 34, 36, 37, 48, 46, 25, 21, 19, 44, 50, 48, 46, 47, 47, 39, 50, 46, 54, 42]
blockvar = [1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 3, 3, 1, 1, 1, 2, 2, 3, 1, 1, 1, 2, 2, 2, 1, 1, 1, 2, 2, 2, 2, 2]
Z = [0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0]
t42 = pd.DataFrame(dict(Y1=Y1, Y0=Y0, Xweak=Xweak, blockvar=blockvar, Z=Z)).astype(float)
t42["Y"] = t42.Y0 * (1 - t42.Z) + t42.Y1 * t42.Z
t42["prob"] = t42.groupby("blockvar").Z.transform("mean")       # genprobexact: n1/n in the block
t42["w"] = t42.Z / t42.prob + (1 - t42.Z) / (1 - t42.prob)
print("true ATE:", (t42.Y1 - t42.Y0).mean())
print(t42.groupby("blockvar").agg(n=("Z", "size"), treated=("Z", "sum"), prob=("prob", "first")))

# %%
ex4_3_lm_w = sp.regress("Y ~ Z + Xweak", t42, weights="w")
ex4_3_lm_block = sp.regress("Y ~ Z + Xweak + C(blockvar)", t42)
ex4_3_lm_block_w = sp.regress("Y ~ Z + Xweak + C(blockvar)", t42, weights="w")
for r in (ex4_3_lm_w, ex4_3_lm_block, ex4_3_lm_block_w):
    print(r.summary())
ate = float(ex4_3_lm_w.params["Z"])         # estate(Y, Z, Xweak, prob=prob)

# %% [markdown]
# ### The randomization distribution under the sharp null
#
# `estate` with `X` and `prob` is the weighted regression of Y on Z and
# Xweak with the inverse-probability weights. As a callable statistic of the
# permuted assignment `d` (the block probabilities do not change):

# %%
x_arr = t42.Xweak.to_numpy()
p_arr = t42.prob.to_numpy()


def ipw_coef(y, d):
    w = d / p_arr + (1 - d) / (1 - p_arr)
    X = np.column_stack([np.ones_like(y), d, x_arr])
    XtW = X.T * w
    return np.linalg.solve(XtW @ X, XtW @ y)[1]


ri43 = sp.ri_test(t42, "Y", "Z", stat=ipw_coef, strata="blockvar", n_perms=10_000, seed=1234567)
ex4_3_ri = ri43["p_value"]
PARITY_MC["ex4_3_ri"] = 10_000
print(ri43.summary())
print("estimate", ate, " two-sided RI p", ex4_3_ri)

# %% [markdown]
# ### The true standard error over the full schedule
#
# ```r
# Ys <- data.frame(Y0,Y1); estdist <- gendist(Ys,perms,X=Xweak,prob=prob)
# dispdist(estdist,ate)$se; mean(estdist)
# ```
#
# 1,000 blocked assignments are drawn once and shared with Stata; under each
# the observed outcomes follow from the schedule.

# %%
perms = blocked_draws(t42.blockvar, t42.Z, 1000, seed=1234567)
write_matrix("ch04_perms.csv", perms)
y0a, y1a = t42.Y0.to_numpy(), t42.Y1.to_numpy()
estdist = np.array([ipw_coef(y0a * (1 - z) + y1a * z, z) for z in perms.T.astype(float)])
ex4_3_true_se = scalars(mean=estdist.mean(), se=estdist.std(ddof=1))
print(ex4_3_true_se, "\ntrue ATE", (y1a - y0a).mean())

# %%
# Stata's draws for the p-value: another 10,000 blocked assignments
write_draws("ch04_ri_draws.csv", blocked_draws(t42.blockvar, t42.Z, 10_000, seed=20124))
