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
# # Chapter 3 — Social Experiments and Linear Regression
#
# Martin Huber, *Causal Analysis: Impact Evaluation and Causal Machine
# Learning with Applications in R* (MIT Press, 2023), Chapter 3, R examples
# 1–6, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch03.do`](stata/ch03.do) runs the author's Stata
# version of the same examples; [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `mean(Y[D==1]) - mean(Y[D==0])` | pandas means | `summarize` |
# | `coeftest(lm(Y ~ D), vcov = vcovHC)` | `sp.regress("Y ~ D", robust="hc3")` | `regress Y D, vce(hc3)` |
# | `boot(data, bs, R = 1999)` | `sp.bootstrap(..., indices=)` | `regress ... [fw=w]` over the same resamples |
# | `npregbw(Y ~ D)` (np) | `sp.lpoly(..., degree=0, kernel="gaussian", bandwidth="cv")` | `npregress kernel Y D, estimator(constant) kernel(gaussian)` |
#
# **How the numbers compare with the book's.** `vcovHC` defaults to HC3, as
# does `vce(hc3)`. The bootstrap draws its 1999 resamples once with NumPy
# (R's `set.seed(1)` cannot be reproduced); the do-file re-estimates on the
# same resamples, so the bootstrap standard error is compared exactly but
# differs from the book's in the second digit.
#
# **Not covered.** The second picture of example 5, the gradient of the
# kernel regression (`plot(results, gradients = TRUE)`; Stata `margins,
# dydx(D)` after a local-linear `npregress`): `sp.lpoly` returns the fitted
# curve, not its derivative, and `sp.lprobust(deriv=1)` estimates the slope
# of a local polynomial of order 1 or more, not the gradient of the
# local-constant fit that `np` plots.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L3-L73),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L3-L62)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from scipy.stats import norm
from hca_data import read
from hcafit import boot_indices, est, nums

# %% [markdown]
# ## Example 1 — The average treatment effect as a difference in means
#
# Job Corps (`JC`, 9,240 applicants): random assignment to the programme
# (`assignment`) and weekly earnings in the fourth year (`earny4`).

# %%
jc = read("JC")
D, Y = jc["assignment"], jc["earny4"]
ex3_1 = nums(ey1=Y[D == 1].mean(), ey0=Y[D == 0].mean(), ate=Y[D == 1].mean() - Y[D == 0].mean())
print(ex3_1.params.round(4))

# %% [markdown]
# ## Example 2 — OLS with heteroskedasticity-robust standard errors

# %%
ex3_2 = sp.regress("earny4 ~ assignment", data=jc, robust="hc3")
print(ex3_2.summary())

# %% [markdown]
# ## Example 3 — Bootstrap standard error
#
# 1,999 bootstrap samples of $(Y, D)$, the OLS coefficient on $D$ in each;
# the t-statistic divides the coefficient by the standard deviation of the
# 1,999 estimates.

# %%
idx = boot_indices("ex3_3", len(jc), 1999, seed=3)
boot3 = sp.bootstrap(jc[["earny4", "assignment"]],
                     lambda d: sp.regress("earny4 ~ assignment", data=d, coef_only=True).params["assignment"],
                     n_boot=1999, indices=idx)
ex3_3 = est(boot3.estimate, boot3.se, len(jc))
ex3_3_p = float(2 * norm.cdf(-abs(boot3.estimate / boot3.se)))
print(f"coefficient {boot3.estimate:.4f}, bootstrap SE {boot3.se:.4f}, "
      f"t {boot3.estimate / boot3.se:.3f}, p {ex3_3_p:.2e}")

# %% [markdown]
# ## Example 4 — Two randomized treatments
#
# An experiment among Swiss students (`wexpect`): information about wages
# (`treatmentinformation`) and the order of the questions (`treatmentorder`)
# were both randomized; the outcome is the expected wage (`wexpect2`).

# %%
wx = read("wexpect")
ex3_4 = sp.regress("wexpect2 ~ treatmentinformation + treatmentorder", data=wx, robust="hc3")
print(ex3_4.summary())

# %% [markdown]
# ## Example 5 — Kernel regression for a continuous treatment
#
# Sales on newspaper advertising (`marketing`, 200 observations): a
# local-constant (Nadaraya–Watson) regression with a Gaussian kernel whose
# bandwidth minimises the least-squares cross-validation criterion, the
# defaults of `np::npregbw`.

# %%
mk = read("marketing")
grid = np.arange(0, 141, 20.0)
kr = sp.lpoly(mk, y="sales", x="newspaper", degree=0, kernel="gaussian", bandwidth="cv",
              grid=grid, ci=False)
ex3_5_bw = float(kr.bandwidth)
print(f"cross-validated bandwidth {ex3_5_bw:.4f}")
print(dict(zip(grid, kr.fitted.round(4))))

# %% [markdown]
# `np::npregbw` (R, the book's own code) finds the same bandwidth, and is the
# reference here ([`r/ch03.R`](r/ch03.R)). Stata's `npregress` stops at
# 18.315, short of the minimum: the leave-one-out mean squared error is
# 37.616 there and 37.590 at 20.162. 18.315 is the number the author's Stata
# code copies into its second call; at that bandwidth both programs give the
# same curve, which is compared at eight points.

# %%
kr_h = sp.lpoly(mk, y="sales", x="newspaper", degree=0, kernel="gaussian", bandwidth=18.31489,
                grid=grid, ci=False)
ex3_5_fit = nums(**{f"m{int(g)}": v for g, v in zip(grid, kr_h.fitted)})
print(ex3_5_fit.params.round(4))

# %%
full = sp.lpoly(mk, y="sales", x="newspaper", degree=0, kernel="gaussian", bandwidth=ex3_5_bw,
                grid=np.linspace(0, 140, 141))
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(mk["newspaper"], mk["sales"], s=8, color="grey")
ax.plot(full.grid, full.fitted, color="black")
ax.fill_between(full.grid, full.ci_lower, full.ci_upper, alpha=0.2)
ax.set_xlabel("newspaper advertising (D)")
ax.set_ylabel("sales (Y)")
plt.show()

# %% [markdown]
# ## Example 6 — Including covariates
#
# A leaflet about the waste produced by coffee capsules, randomized among
# Bulgarian pupils (`coffeeleaflet`); the outcome is awareness of the waste,
# the covariates the mother's education and the pupil's sex.

# %%
cl = read("coffeeleaflet")
ex3_6 = sp.regress("awarewaste ~ treatment + mumedu + sex", data=cl, robust="hc3")
print(ex3_6.summary())

# %%
PARITY_REF = {"ex3_5_bw": "r"}  # r/ch03.R
PARITY_NOTES = {
    "ex3_5_bw": "the bandwidth of np::npregbw, the book's R function, which minimises the leave-one-out mean "
                "squared error (37.590 at 20.162); Stata's npregress stops at 18.315 (37.616)",
}
