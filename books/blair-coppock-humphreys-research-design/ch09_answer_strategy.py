# %% [markdown]
# # Chapter 9 — Choosing an answer strategy
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 9. Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(age ~ 1)` (HC2) | `sp.regress("age ~ 1", vce="hc2")` | `regress age, vce(hc2)` |
# | `lh_robust(..., linear_hypothesis = "(Intercept) = 20")` | `.test("Intercept = 20")` | `test _cons = 20` |
# | `difference_in_means(views ~ success)` (Clingingsmith et al.) | `sp.difference_in_means` | `regress views success, vce(hc2)` |
# | `resample_data()` bootstrap | the same 500 resamples (counts written to CSV) | `regress ... [fw = c#]` |
# | `lm_robust(Y ~ Z, weights = ipw)` | `sp.regress(..., weights="ipw", vce="hc2")` | `regress Y Z [aw = ipw], vce(hc2)` |
# | `lm_robust(... ~ treat + ward, weights, clusters = street)` (CR2) | `sp.regress(..., cluster="street", vce="CR2", dfadjust=True)` | `regress ... [aw = weights], vce(hc2 street, dfadjust)` |
# | randomization inference (`block_and_cluster_ra`) | the same 500 assignments | the same 500 assignments |
#
# Simulated data are NumPy draws shared with Stata (see Chapter 2). The two
# real data sets come from the `rdss` package (`rdss_data.py`).
#
# **Not covered:** Declaration 9.3 (Bayesian mean with `rstanarm::stan_glm`,
# log link, normal prior on the intercept): StatsPAI's Bayesian regressions
# have no log-link Gaussian model. The posterior could be written out for
# `sp.bayes_custom` (random-walk Metropolis), but its draws, like those of
# Stata's `bayesmh`, come from a different sampler, so no number could be
# checked.
#
# Original code for this chapter: [`declaration_9.1.R`](original/book/scripts_declarations/declaration_9.1.R) to
# [`declaration_9.7.R`](original/book/scripts_declarations/declaration_9.7.R),
# [`choosing-answer-strategy.qmd`](original/book/declaration-diagnosis-redesign/choosing-answer-strategy.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_causal, from_regress, one, scalars
from rdss_data import read

warnings.simplefilter("ignore")
S = 500
rs.CACHE.joinpath("csv").mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Declaration 9.1 — the mean age from a sample of 3

# %%
sims9_1 = rs.simulate("d9_1", rs.draw_9_1, S)
ex9_1 = sp.regress("age ~ 1", data=sims9_1[sims9_1.sim == 1], vce="hc2")
print(ex9_1.summary())

# %%
ex9_1_diag = diagnose(sims9_1, lambda d: from_regress(sp.regress("age ~ 1", data=d, vce="hc2"), "Intercept"))
ex9_1_diag

# %% [markdown]
# ## Declaration 9.2 — test of the hypothesis that the mean is 20

# %%
ex9_2 = ex9_1.test("Intercept = 20")
ex9_2

# %% [markdown]
# ## Declaration 9.4 — the same estimator over ten true means
#
# `redesign(true_mean = seq(0, 100, length.out = 10))`; ages are
# `round(rnorm(N, true_mean, 23))`.

# %%
for k, m in enumerate(np.linspace(0, 100, 10), start=1):
    sk = rs.simulate(f"d9_4_{k}", rs.draw_9_1, S, true_mean=m)
    globals()[f"ex9_4_m{k}"] = diagnose(
        sk, lambda d: from_regress(sp.regress("age ~ 1", data=d, vce="hc2"), "Intercept"))
ex9_4_m10

# %% [markdown]
# ## Declaration 9.5 — Clingingsmith, Khwaja and Kremer (2009): difference in means and bootstrap
#
# The analytic standard error first (the book's table "Analytic standard error
# estimate"), then 500 bootstrap resamples of the 958 respondents. The
# resamples are drawn once with NumPy; their row counts go to CSV so that
# Stata re-estimates on exactly the same resamples (`[fw = c#]`).

# %%
cl = read("clingingsmith_etal")
cl.to_csv(rs.CACHE / "csv" / "clingingsmith_etal.csv", index=False, float_format="%.17g")
ex9_5 = sp.difference_in_means(cl, "views", "success")
print(ex9_5.summary())

# %%
rng = np.random.default_rng(95)
idx = rng.integers(0, len(cl), size=(500, len(cl)))
counts = pd.DataFrame({f"c{b + 1}": np.bincount(idx[b], minlength=len(cl)) for b in range(500)})
counts.to_csv(rs.SIMDIR / "d9_5_counts.csv", index=False)
boot = np.array([sp.difference_in_means(cl.iloc[idx[b]], "views", "success").estimate for b in range(500)])
ex9_5_boot = scalars(boot_se=boot.std(ddof=1), boot_mean=boot.mean())
ex9_5_boot

# %% [markdown]
# ## Declaration 9.6 — unweighted and inverse-probability-weighted estimators under two assignments
#
# D1 assigns half of 100 units; D2 blocks on X with probabilities 0.1 and
# 0.8. The weighted estimator uses `ipw = 1 / Pr(Z | X)` computed with the
# block probabilities of D2, under both assignments (as in the book).

# %%
for tag, blocked in [("d1", False), ("d2", True)]:
    sk = rs.simulate(f"d9_6_{tag}", rs.draw_9_6, S, blocked=blocked)
    globals()[f"ex9_6_{tag}_unweighted"] = diagnose(
        sk, lambda d: from_regress(sp.regress("Y ~ Z", data=d, vce="hc2"), "Z"))
    globals()[f"ex9_6_{tag}_weighted"] = diagnose(
        sk, lambda d: from_regress(sp.regress("Y ~ Z", data=d, weights="ipw", vce="hc2"), "Z"))
ex9_6 = sp.regress("Y ~ Z", data=sk[sk.sim == 1], weights="ipw", vce="hc2")
print(ex9_6.summary())
ex9_6_d2_weighted

# %% [markdown]
# ## Declaration 9.7 — Foos et al. (2021): observed estimate and randomization inference
#
# The observed estimate: OLS of turnout on treatment and ward dummies with the
# study's weights, CR2 standard errors clustered by street, and the p-value
# and interval on Bell–McCaffrey degrees of freedom (the book: 2.8
# percentage points, p = 0.125). Then 500 assignments under the sharp null, drawn with
# the study's protocol (streets within wards, `block_m` streets treated per
# ward), each re-estimated with its own inverse probability weights.

# %%
foos = read("foos_etal")
foos.to_csv(rs.CACHE / "csv" / "foos_etal.csv", index=False, float_format="%.17g")
fit9_7 = sp.regress("marked_register_2014 ~ treat + C(ward)", data=foos, weights="weights",
                    cluster="street", vce="CR2", dfadjust=True)
ex9_7_obs = one(fit9_7, "treat")
ci9_7 = fit9_7.conf_int().loc["treat"]
ex9_7_p = scalars(p=fit9_7.pvalues["treat"], lo=ci9_7.iloc[0], hi=ci9_7.iloc[1])
ex9_7_p

# %%
rng = np.random.default_rng(97)
Zs = []
null = []
f = foos[["marked_register_2014", "ward", "street"]].copy()
for r in range(500):
    z, ipw = rs.draw_9_7(rng, foos)
    Zs.append(z.astype(int))
    f["Z"], f["ipw"] = z, ipw
    null.append(sp.regress("marked_register_2014 ~ Z + C(ward)", data=f, weights="ipw").params["Z"])
pd.DataFrame({f"z{r + 1}": Zs[r] for r in range(500)}).to_csv(rs.SIMDIR / "d9_7_assign.csv", index=False)
null = np.array(null)
ex9_7_ri = float(np.mean(np.abs(null) >= abs(ex9_7_obs.params["treat"])))
ex9_7_ri_sd = float(null.std(ddof=1))
print(ex9_7_ri, ex9_7_ri_sd)
