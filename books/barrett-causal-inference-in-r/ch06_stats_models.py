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
# # Chapter 6 — From casual to causal: statistical models and confidence intervals
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 6,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Does updating software daily rather than weekly raise customer
# satisfaction? Four simulated data sets (the true effect is 0 in all of
# them) show stratification, then regression adjustment, and why a model is
# needed once the confounder is continuous. The book draws them with R's
# generator; here NumPy draws them with the same design (10,000 customers),
# writes them to the cache, and the do-file reads the same rows, so the
# numbers differ from the book's by simulation noise only.
#
# Original code for this chapter:
# [`06-stats-models-ci.qmd`](original/chapters/06-stats-models-ci.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path
from cirfit import coef, ns_knots, ntile, rcs, scalars

warnings.filterwarnings("ignore")
PARITY_NOTES = {
    "ex6_8": "exact fit: satisfaction is the cubic itself (the book's data have no noise term), so the "
    "coefficient of update_frequency is 0; both programs return rounding noise (StatsPAI about 5e-15, "
    "Stata -1.5e-13 with se 0); satisfaction is standardised, so the difference is taken on a scale of 1",
}
PARITY_ZERO = {"ex6_8": {"update_frequency": 1}}
rng = np.random.default_rng(1)
n = 10_000


def scale(x):
    return (x - x.mean()) / x.std(ddof=1)


def strat_estimate(d, strata):
    m = d.groupby(strata + ["update_frequency"])["satisfaction"].mean().unstack("update_frequency")
    return float((m[1] - m[0]).mean())


# %% [markdown]
# ## One binary confounder: customer type
#
# ```stata
# tabstat satisfaction, by(update_frequency) stat(mean)
# * stratum-specific differences, then their mean (stratest.ado)
# ```

# %%
ct = rng.binomial(1, 0.5, n)
uf = rng.binomial(1, np.where(ct == 1, 0.75, 0.25))
y0 = ct + rng.standard_normal(n)
s1 = pd.DataFrame({"customer_type": ct, "update_frequency": uf, "satisfaction": scale(y0)})
s1.to_csv(sim_path("ch06_s1"), index=False, float_format="%.17g")
m = s1.groupby("update_frequency")["satisfaction"].mean()
print(m)
ex6_1 = scalars(weekly=m[0], daily=m[1])
strat = s1.groupby(["customer_type", "update_frequency"])["satisfaction"].mean()
print(strat)
ex6_2 = scalars(**{f"m{a}{b}": v for (a, b), v in strat.items()}, estimate=strat_estimate(s1, ["customer_type"]))

# %% [markdown]
# ## Two confounders and a mediator of one of them
#
# Customer type and business hours confound the effect; customer service
# lies between business hours and satisfaction, so stratifying on it instead
# of business hours also closes the backdoor path.

# %%
ct = rng.binomial(1, 0.5, n)
bh = rng.binomial(1, 0.5, n)
p = np.select([(ct == 1) & (bh == 1), (ct == 0) & (bh == 1), (ct == 1) & (bh == 0)], [0.75, 0.9, 0.2], 0.1)
uf = rng.binomial(1, p)
cs = rng.binomial(1, bh * 0.9 + (1 - bh) * 0.2)
sat = 70 + 10 * ct + 15 * cs + rng.standard_normal(n)
s2 = pd.DataFrame({"customer_type": ct, "business_hours": bh, "update_frequency": uf,
                   "customer_service": cs, "satisfaction": scale(sat)})
s2.to_csv(sim_path("ch06_s2"), index=False, float_format="%.17g")
ex6_3 = scalars(hours=strat_estimate(s2, ["customer_type", "business_hours"]),
                service=strat_estimate(s2, ["customer_type", "customer_service"]))
print(ex6_3.params)

# %% [markdown]
# ## A continuous confounder: the number of users
#
# Stratifying on quintiles (`dplyr::ntile`) leaves residual confounding,
# which shrinks as the bins get finer.

# %%
nu = rng.uniform(1, 500, n)
uf = rng.binomial(1, 1 / (1 + np.exp(-nu / 100)))
sat = 70 - 0.2 * nu + rng.standard_normal(n)
s3 = pd.DataFrame({"num_users": nu, "update_frequency": uf, "satisfaction": scale(sat)})
s3.to_csv(sim_path("ch06_s3"), index=False, float_format="%.17g")
bins = {}
for b in list(range(3, 21)) + [30]:
    bins[f"b{b}"] = strat_estimate(s3.assign(q=ntile(s3["num_users"], b)), ["q"])
ex6_4 = scalars(**bins)
print(pd.Series(bins))

# %% [markdown]
# ## Regression adjustment
#
# ```stata
# regress satisfaction update_frequency customer_type business_hours
# regress satisfaction update_frequency num_users
# ```

# %%
ex6_5 = sp.regress("satisfaction ~ update_frequency + customer_type + business_hours", data=s2)
print(ex6_5.params["update_frequency"], ex6_5.conf_int().loc["update_frequency"].tolist())
ex6_6 = sp.regress("satisfaction ~ update_frequency + num_users", data=s3)
print(ex6_6.params["update_frequency"], ex6_6.conf_int().loc["update_frequency"].tolist())

# %% [markdown]
# ## A nonlinear confounder
#
# Satisfaction is a cubic in the number of users. A linear term is not
# enough; a cubic polynomial (`poly(num_users, 3)`) or a natural spline
# (`splines::ns(num_users, 3)`) is, and so is stratifying on 20 bins. The
# coefficient of `update_frequency` does not depend on how the polynomial or
# the spline is parametrised, so raw powers and the restricted cubic spline
# basis with `ns`'s knots (range and terciles) give R's numbers.
#
# ```stata
# regress satisfaction update_frequency c.num_users##c.num_users##c.num_users
# mkspline h = num_users, cubic knots(<min> <q1/3> <q2/3> <max>)
# regress satisfaction update_frequency h*
# ```

# %%
rng4 = np.random.default_rng(11)
nu = rng4.uniform(1, 500, n)
uf = rng4.binomial(1, 1 / (1 + np.exp(-nu / 100)))
sat = 70 - 0.001 * (nu - 300) ** 2 - 0.001 * (nu - 300) ** 3
s4 = pd.DataFrame({"num_users": nu, "update_frequency": uf, "satisfaction": scale(sat)})
s4.to_csv(sim_path("ch06_s4"), index=False, float_format="%.17g")
ex6_7 = sp.regress("satisfaction ~ update_frequency + num_users", data=s4)
s4["nu2"], s4["nu3"] = nu ** 2, nu ** 3
ex6_8 = coef(sp.regress("satisfaction ~ update_frequency + num_users + nu2 + nu3", data=s4),
             {"update_frequency": "update_frequency"})
H = rcs(nu, ns_knots(nu, 3))
s4["h1"], s4["h2"] = H[:, 0], H[:, 1]
ex6_9 = coef(sp.regress("satisfaction ~ update_frequency + num_users + h1 + h2", data=s4),
             {"update_frequency": "update_frequency"})
ex6_10 = scalars(estimate=strat_estimate(s4.assign(q=ntile(nu, 20)), ["q"]))
print(ex6_7.params["update_frequency"], ex6_8.params.iloc[0], ex6_9.params.iloc[0], ex6_10.params.iloc[0])

# %% [markdown]
# ## A randomized version: three estimators, three standard errors
#
# Update frequency is now random. The unadjusted and the adjusted regression
# and inverse probability weighting (the book's `PSW::psw(weight = "ATE")`,
# whose standard error accounts for the estimated propensity score) all
# estimate 0; adjusting for the outcome's causes makes the estimate more
# precise.
#
# ```stata
# regress satisfaction update_frequency
# regress satisfaction update_frequency business_hours customer_type
# teffects ipw (satisfaction) (update_frequency business_hours customer_type), ate
# ```

# %%
ct = rng.binomial(1, 0.5, n)
bh = rng.binomial(1, 0.5, n)
uf = rng.binomial(1, 0.5, n)
cs = rng.binomial(1, bh * 0.9 + (1 - bh) * 0.2)
sat = 70 + 10 * ct + 15 * cs + rng.standard_normal(n)
sr = pd.DataFrame({"customer_type": ct, "business_hours": bh, "update_frequency": uf,
                   "customer_service": cs, "satisfaction": scale(sat)})
sr.to_csv(sim_path("ch06_sr"), index=False, float_format="%.17g")
ex6_11 = sp.regress("satisfaction ~ update_frequency", data=sr)
ex6_12 = sp.regress("satisfaction ~ update_frequency + business_hours + customer_type", data=sr)
ipw = sp.ipw(sr, "satisfaction", "update_frequency", ["business_hours", "customer_type"],
             estimand="ATE", se_method="sandwich")
ex6_13 = scalars(estimate=ipw.estimate, se=ipw.se)
print(ex6_11.params["update_frequency"], ex6_12.params["update_frequency"], ipw.estimate, ipw.se)
