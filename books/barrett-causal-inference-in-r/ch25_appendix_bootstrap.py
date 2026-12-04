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
# # Appendix A — Bootstrap
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Appendix A
# (numbered 25 here so that the scripts sort after the chapters), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch25.do`](stata/ch25.do).
#
# Resampling with replacement (`rsample::bootstraps`), a regression refitted
# on each resample, and three intervals for a sample mean: percentile
# (`int_pctl`), bootstrap-t (`int_t`) and bias-corrected and accelerated
# (`int_bca`); then the coverage of t intervals in repeated samples. NumPy
# draws the data and the resamples once; the do-file refits the same
# resamples.
#
# Original code for this chapter:
# [`A-bootstrap.qmd`](original/appendices/A-bootstrap.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path
from cirfit import boot_draws, int_t, q7, scalars
from scipy.stats import norm

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

# %% [markdown]
# ## A regression on 1,000 resamples
#
# ```stata
# regress y x z
# * 1,000 resamples: drop if c`b' == 0; expand c`b'; regress y x z
# * int_pctl: type-7 quantiles 0.025 and 0.975 of each coefficient (q7.ado)
# ```

# %%
rng = np.random.default_rng(1)
n = 1000
z = rng.standard_normal(n)
x = z + rng.standard_normal(n)
sampled = pd.DataFrame({"z": z, "x": x, "y": x + z + rng.standard_normal(n)})
sampled.to_csv(sim_path("chA_sample"), index=False, float_format="%.17g")
ex25_1 = sp.regress("y ~ x + z", data=sampled)
print(ex25_1.params.to_dict())
idx = boot_draws(n, 1000, 20251225, "chA_boot")
coefs = np.array([sp.regress("y ~ x + z", data=sampled.iloc[i]).params[["x", "z", "Intercept"]].to_numpy()
                  for i in idx])
out = {}
for j, term in enumerate(["x", "z", "cons"]):
    out.update({f"{term}_lower": q7(coefs[:, j], 0.025), f"{term}_estimate": coefs[:, j].mean(),
                f"{term}_upper": q7(coefs[:, j], 0.975)})
ex25_2 = scalars(**out)
print(pd.Series(out).round(3))

# %% [markdown]
# ## Three bootstrap intervals for a mean
#
# A population of a million, one sample of 200 from it (the book's sample
# 8), and 1,000 resamples of that sample: the percentile, bootstrap-t and
# BCa intervals of the mean of `x`. BCa as `rsample::int_bca` computes it:
# the bias correction `z0 = qnorm(mean(boot < estimate))`, the acceleration
# from the jackknife means, and type-7 quantiles at the adjusted levels.
#
# ```stata
# * int_pctl and int_t with q7.ado and intt.ado; int_bca by hand
# ```

# %%
rng2 = np.random.default_rng(2)
N = 1_000_000
pz = rng2.standard_normal(N)
px = pz + rng2.standard_normal(N)
population_mean = px.mean()
take = rng2.choice(N, 200, replace=False)
s8 = pd.DataFrame({"x": px[take]})
s8.to_csv(sim_path("chA_s8"), index=False, float_format="%.17g")
bidx = boot_draws(200, 1000, 20251226, "chA_s8boot")


def calculate_mean(v):
    tt = sp.ttest(pd.DataFrame({"x": v}), "x")
    return tt.estimate, tt.se


bm = np.array([calculate_mean(s8["x"].to_numpy()[i]) for i in bidx])
theta, se = calculate_mean(s8["x"].to_numpy())
pct = dict(lower=q7(bm[:, 0], 0.025), estimate=bm[:, 0].mean(), upper=q7(bm[:, 0], 0.975))
tint = int_t(theta, se, bm[:, 0], bm[:, 1])
xv = s8["x"].to_numpy()
loo = (xv.sum() - xv) / (len(xv) - 1)
dev = loo.mean() - loo
a = (dev ** 3).sum() / (6 * ((dev ** 2).sum()) ** 1.5)
z0 = norm.ppf((bm[:, 0] < theta).mean())
lev = [norm.cdf(z0 + (z0 + zq) / (1 - a * (z0 + zq))) for zq in norm.ppf([0.025, 0.975])]
bca = dict(lower=q7(bm[:, 0], lev[0]), estimate=bm[:, 0].mean(), upper=q7(bm[:, 0], lev[1]))
ex25_3 = scalars(**{f"pctl_{k}": v for k, v in pct.items()}, **{f"t_{k}": v for k, v in tint.items()},
                 **{f"bca_{k}": v for k, v in bca.items()})
print(pd.Series(ex25_3.params).round(4), "population mean", round(population_mean, 4))

# %% [markdown]
# ## Coverage in repeated samples
#
# 1,000 samples of 200 from the population: how often does the t interval
# contain the population mean, and how often does it miss low or high? The
# book also bootstraps each of the 1,000 samples (a million refits); that is
# left out here. Shown, not compared.

# %%
hits, below, above = 0, 0, 0
for _ in range(1000):
    v = px[rng2.choice(N, 200, replace=False)]
    lo, hi = sp.ttest(pd.DataFrame({"x": v}), "x").ci
    hits += lo <= population_mean <= hi
    below += population_mean < lo
    above += population_mean > hi
print(f"coverage {hits / 1000:.3f}; population mean below the interval {below / 1000:.3f}, above {above / 1000:.3f}")
