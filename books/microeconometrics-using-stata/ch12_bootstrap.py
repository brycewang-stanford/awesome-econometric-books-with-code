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
# # Chapter 12 — Bootstrap Methods
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 12,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch12.do`](stata/ch12.do) runs the comparable parts of the
# authors' `mus212bootstrap.do`; [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# Stata and NumPy draw different resamples, so bootstrap standard errors
# cannot agree digit for digit and are only shown here. What is compared: the
# estimators being bootstrapped, the jackknife, and the wild cluster
# bootstrap — with 10 clusters the 2¹⁰ Rademacher weights are enumerated, so
# it is exact; Webb weights are Monte Carlo (🎲).
#
# Left out: `boottest` after IV and logit, `clusteff`, and the hand-written
# bootstrap programs (pairs, parametric, residual and wild).
#
# Original code for this chapter:
# [`mus212bootstrap.do`](original/mus212bootstrap.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from mus_data import read_data
from musfit import Fit, summ

boot = read_data("mus212bootdata")
sec12_3_summ = summ(boot, ["docvis", "chronic", "age"])

# %% [markdown]
# ## 12.3 — Bootstrap and robust standard errors of a Poisson fit
#
# ```stata
# poisson docvis chronic, vce(bootstrap, reps(400) seed(10101))
# ```

# %%
sec12_3_robust = sp.poisson("docvis ~ chronic", data=boot, robust="robust")
sec12_3_cluster = sp.poisson("docvis ~ chronic", data=boot, cluster="age")
bs = sp.bootstrap(boot, lambda d: sp.poisson("docvis ~ chronic", data=d).params["chronic"],
                  n_boot=400, seed=10101)
print(sec12_3_robust.summary())
print(f"bootstrap se of chronic (400 resamples): {bs.se:.4f}")

# %% [markdown]
# ## 12.4 — Estimators that need the bootstrap
#
# The negative binomial, the coefficient of variation, Heckman's two-step
# estimator written out by hand, and the contrast b(OLS) − b(2SLS).

# %%
sec12_4_nbreg = sp.nbreg("docvis ~ chronic", data=boot)
sec12_4_cv = float(boot.docvis.std(ddof=1) / boot.docvis.mean())

amb = read_data("mus219mepsambexp")
xlist = ["age", "female", "educ", "blhisp", "totchr", "ins"]
X = " + ".join(xlist)
pr = sp.probit(f"dy ~ {X}", data=amb)
xb = pr.params[pr.params.index[0]] + sum(pr.params[v] * amb[v] for v in xlist)
amb["invmills"] = norm.pdf(xb) / norm.cdf(xb)
two = sp.regress(f"lny ~ {X} + invmills", data=amb[amb.dy == 1])
order = xlist + ["invmills"]
sec12_4_hand2step = Fit(pd.Series(two.params[order + ["Intercept"]].to_numpy(), index=order + ["_cons"]),
                        pd.Series(two.std_errors[order + ["Intercept"]].to_numpy(), index=order + ["_cons"]),
                        nobs=int(two.nobs))
heck = sp.heckman(amb, y="lny", x=xlist, select="dy", z=xlist, method="twostep")
print(heck.summary())
tab = heck.detail.set_index("variable")
names = [v for v in xlist] + ["Intercept"]
sec12_4_heckman = Fit(pd.Series(tab.coefficient[names].to_numpy(), index=xlist + ["_cons"]),
                      pd.Series(tab.se[names].to_numpy(), index=xlist + ["_cons"]))

# %%
rx = read_data("mus207mepspresdrugs")
x2 = ["totchr", "age", "female", "blhisp", "linc"]
X2 = " + ".join(x2)
ols = sp.regress(f"ldrugexp ~ hi_empunion + {X2}", data=rx)
iv = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio)", data=rx, robust="hc1", small=False)
for v in x2 + ["hi_empunion", "_cons"]:
    a = "Intercept" if v == "_cons" else v
    globals()[f"sec12_4_contrast_{v}"] = float(ols.params[a] - iv.params[a])

# %% [markdown]
# ## 12.6 — Few clusters: the wild cluster bootstrap
#
# ```stata
# regress lnw occrate $xlist, vce(cluster occ_id)       // 10 clusters
# boottest occrate, seed(10101) reps(9999) weight(webb)
# boottest occrate
# ```
# With 10 clusters the Rademacher draws are enumerated, so the p-value is a
# step function of the null value, and the interval ends where it steps below
# 0.05. `sp.wild_cluster_ci_inv` locates these steps. `boottest`'s own
# interval, [−0.07982, −0.01104], is interpolated between grid points; the
# do-file therefore finds the steps by bisection on `boottest`'s p-value, and
# that interval is the one compared.

# %%
few = read_data("mus212occfewcluster")
xw = ["potexp", "potexpsq", "educ", "union", "nonwhite", "northe", "midw", "west"]
f = "lnw ~ occrate + " + " + ".join(xw)
sec12_6_robust = sp.regress(f, data=few, robust="hc1")
sec12_6_cluster = sp.regress(f, data=few, cluster="occ_id")
rad = sp.wild_cluster_bootstrap(few, "lnw", ["occrate"] + xw, "occ_id", test_var="occrate",
                                n_boot=9999, seed=10101)
webb = sp.wild_cluster_bootstrap(few, "lnw", ["occrate"] + xw, "occ_id", test_var="occrate",
                                 n_boot=9999, weight_type="webb", seed=10101)
sec12_6_rade_p, sec12_6_webb_p = rad["p_boot"], webb["p_boot"]
# the interval by test inversion, as boottest; sp.wild_cluster_bootstrap's own
# ci_boot is a percentile-t interval
inv = sp.wild_cluster_ci_inv(few, "lnw", ["occrate"] + xw, "occ_id", test_var="occrate",
                             n_boot=9999, weight_type="rademacher", seed=10101)
sec12_6_rade_lo, sec12_6_rade_hi = map(float, inv["ci"])
print(f"Rademacher (enumerated, {rad['n_boot']} draws): p = {sec12_6_rade_p:.4f}, "
      f"CI [{sec12_6_rade_lo:.5f}, {sec12_6_rade_hi:.5f}]; Webb p = {sec12_6_webb_p:.4f}; "
      f"cluster-robust t test p = {rad['p_cluster']:.4f}")

# %% [markdown]
# ## 12.7 — The jackknife
#
# ```stata
# poisson docvis chronic, vce(jackknife, mse)
# ```

# %%
sec12_7_jackknife = sp.jackknife(boot, lambda d: sp.poisson("docvis ~ chronic", data=d).params, mse=True)
print(sec12_7_jackknife.summary())

# %%
PARITY_MC = {"sec12_6_webb_p": 9999}
