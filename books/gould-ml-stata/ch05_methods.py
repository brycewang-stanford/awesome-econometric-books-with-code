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
# # Chapters 4–6 — Methods lf, lf0–lf2 and d0–d2: logit, robust and cluster-robust variances
#
# Pitblado, Poi and Gould, *Maximum Likelihood Estimation with Stata*
# (5th ed., 2024), Chapters 4 (method lf), 5 (methods lf0, lf1, lf2) and 6
# (methods d0, d1, d2), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# These chapters write the same likelihoods again with analytic first and
# second derivatives. The derivatives change how `ml` climbs, not where it
# stops: the do-file checks that every method of the probit, normal and
# Weibull evaluators reaches the estimates of Chapter 2 (to 1e-6), and
# exports only what is new here — the logit model, and the robust and
# cluster-robust variances that the lf-family methods compute from the
# observation-level scores.
#
# | Book (Stata `ml`) | Built-in Stata | StatsPAI |
# |---|---|---|
# | `ml model lf mylogit_lf (foreign = mpg weight)` | `logit` | `sp.logit` |
# | `ml model lf2 myprobit_lf2 (...), vce(robust)` | `probit, vce(robust)` | `sp.probit(..., robust="robust")` |
# | `ml model lf2 mynormal_lf2 (...) /lnsigma, vce(robust)` | — | `sp.glm(..., family="gaussian", robust="robust")` |
# | `ml model lf2 mylogit_lf2 (...), vce(cluster rep78)` | `logit, vce(cluster rep78)` | `sp.logit(..., cluster="rep78")` |
# | `ml model lf2 myprobit_lf2 (...), vce(opg)` | `probit, vce(opg)` | `sp.probit(..., robust="opg")` |
# | `ml model lf2 mynormal_lf2 (mpg: ...) (lnsigma:), vce(robust)` | — | `sp.mle(..., vce="robust")` |
# | `ml model lf2 myweibull_lf2 (...) /lngamma, vce(robust)` | `streg, time vce(robust)` | `sp.survreg(..., robust="robust")` |
#
# `ml`'s robust variance is the sandwich of the observed information and the
# outer product of the scores, times N/(N − 1); `sp.glm`, `sp.probit`,
# `sp.logit` and `sp.survreg` use the same factor. The cluster-robust
# variance uses G/(G − 1) with G = 5 groups of `rep78` (the 5 cars with
# `rep78` missing are dropped on both sides).
#
# **Which clusters and which robust fits** are this port's choice: the book
# shows `vce(robust)` and `vce(cluster ...)` as options of `ml model`, and
# the examples here apply them to the chapter's own models.
#
# **Not covered.** The debugging and timing material
# (`ml check`, `d1debug`, `d2debug`, the "bad" evaluators `myprobit_bad_*`
# and `myweibull_bad_*`) computes nothing new. `myprobit_gf0` hard-codes its
# regressors and repeats the probit.
#
# Original code for these chapters:
# [`mylogit_lf.ado`](original/mylogit_lf.ado),
# [`mylogit_lf2.ado`](original/mylogit_lf2.ado),
# [`myprobit_lf2.ado`](original/myprobit_lf2.ado),
# [`mynormal_lf2.ado`](original/mynormal_lf2.ado),
# [`myweibull_lf2.ado`](original/myweibull_lf2.ado), and the other
# `my*_lf0/lf1/d0/d1/d2.ado` evaluators
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from ml5_data import read
from mlfit import fit

auto = read("auto")

# %% [markdown]
# ## Logit by method lf
#
# ```stata
# ml model lf mylogit_lf (foreign = mpg weight)
# ml maximize
# ```

# %%
ex4_1_logit = sp.logit("foreign ~ mpg + weight", data=auto)
print(ex4_1_logit.summary())

# %% [markdown]
# ## Robust variance of the probit (method lf2)
#
# ```stata
# ml model lf2 myprobit_lf2 (foreign = mpg weight), vce(robust)
# ml maximize
# ```

# %%
ex5_1_probit_robust = sp.probit("foreign ~ mpg + weight", data=auto, robust="robust")
print(ex5_1_probit_robust.summary())

# %% [markdown]
# ## Robust variance of the normal regression (method lf2)
#
# ```stata
# ml model lf2 mynormal_lf2 (mpg = weight displacement) /lnsigma, vce(robust)
# ml maximize
# ```
#
# The coefficients' block of `ml`'s sandwich is HC0 × N/(N − 1); the
# information matrix is block-diagonal between β and ln σ at the maximum.

# %%
ex5_2_normal_robust = sp.glm("mpg ~ weight + displacement", data=auto, family="gaussian",
                             robust="robust")
print(ex5_2_normal_robust.summary())

# %% [markdown]
# ## Cluster-robust variance of the logit (method lf2)
#
# ```stata
# ml model lf2 mylogit_lf2 (foreign = mpg weight), vce(cluster rep78)
# ml maximize
# ```

# %%
ex5_3_logit_cluster = sp.logit("foreign ~ mpg + weight", data=auto, cluster="rep78")
print(ex5_3_logit_cluster.summary())

# %% [markdown]
# ## Outer product of the gradients (method lf2)
#
# ```stata
# ml model lf2 myprobit_lf2 (foreign = mpg weight), vce(opg)
# ml maximize
# ```

# %%
ex5_4_probit_opg = sp.probit("foreign ~ mpg + weight", data=auto, robust="opg")
print(ex5_4_probit_opg.summary())

# %% [markdown]
# ## Robust standard error of ln σ
#
# `sp.glm` (above) reports no scale parameter. The normal likelihood
# written for `sp.mle` (as in Chapter 2) gives the robust standard error of
# ln σ as well; `vce="robust"` is `ml`'s sandwich with the factor N/(N − 1).
#
# ```stata
# ml model lf2 mynormal_lf2 (mpg: mpg = weight displacement) (lnsigma:), vce(robust)
# ml maximize
# ```

# %%
y = auto["mpg"].to_numpy(float)
X = np.column_stack([auto["weight"], auto["displacement"], np.ones(len(auto))])


def mynormal_lf(theta, data=None):
    """ln φ((y − xβ)/σ) − ln σ; theta = (β, ln σ)."""
    lnsigma = theta[3]
    z = (y - X @ theta[:3]) / np.exp(lnsigma)
    return -0.5 * np.log(2 * np.pi) - 0.5 * z**2 - lnsigma


start = {"mpg_weight": 0.0, "mpg_displacement": 0.0, "mpg__cons": y.mean(),
         "lnsigma__cons": np.log(y.std())}
ex5_5_mle_normal_robust = sp.mle(mynormal_lf, start, vce="robust")
print(ex5_5_mle_normal_robust.summary())

# %% [markdown]
# ## Robust variance of the Weibull model (method lf2)
#
# ```stata
# ml model lf2 myweibull_lf2 (lneta: studytime died = i.drug age) /lngamma, vce(robust)
# ml maximize
# ```

# %%
cancer = read("cancer")
cancer["drug2"] = (cancer["drug"] == 2).astype(float)
cancer["drug3"] = (cancer["drug"] == 3).astype(float)
wb = sp.survreg("studytime ~ drug2 + drug3 + age", data=cancer, event="died", dist="weibull",
                robust="robust")
ex6_1_weibull_robust = fit(wb, drop=["log(sigma)"])
ex6_1_lngamma_se = float(wb.std_errors["log(sigma)"])   # se(ln p) = se(ln sigma)
print(wb.summary())
