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
# # Chapter 8 — The delta method, the jackknife and the bootstrap
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `car::deltaMethod(thetahat, "mu+sigma*q.05", vcov)` | `sp.nlcom((b, V), "mu+sigma*invnormal(0.05)")` | `ereturn post b V`, `nlcom` |
# | `bootstrap::jackknife(x, theta)` | `sp.jackknife(df, statistic)` | `jackknife …: summarize` |
# | `boot(x, statistic, R=999)` | `sp.bootstrap(df, statistic, indices=boot_indices(n, 999, 123))` | the same resamples, in Mata |
#
# Data: monthly simple and cc returns of MSFT, February 1998 to May 2012
# (172 months). W0 = $100,000, r_f = 0.03/12 for the estimates of §8.1.
#
# **How the book's numbers compare.** Estimates, delta-method and jackknife
# standard errors are the book's. The bootstrap numbers are not: R's
# `set.seed(123)` resamples cannot be drawn in Python. Python and Stata use
# the same resamples instead: `zcf_data.boot_indices()` draws them (with
# NumPy, seed 123), `sp.bootstrap(..., indices=)` uses them, and
# `zcf_data.py` writes them to `<cache>/csv/boot_msft172.csv` for Stata.
# Like R, each `boot()` call starts again from seed 123, so all statistics
# share the first 999 resamples.
#
# The book's §8.3 Sharpe-ratio code sets `SRhat = muhatS - r.f`, without
# dividing by σ̂ as its formula does; `ex8_3_sr` reproduces the code and
# adds the ratio as `sr_ratio`.
#
# **Not covered.** `boot.ci` intervals (normal, percentile, BCa):
# `sp.bootstrap(ci_method=)` has the three, but with other conventions (its
# normal interval is not bias-corrected, its percentiles are NumPy's
# linear rule, not `boot.ci`'s (R + 1)α order statistics), and Stata's
# `estat bootstrap` follows a third rule, so there is no common reference.
# The bootstrap plots; §8.7, the Monte Carlo comparison of the three methods
# (`set.seed(111)`, R draws, 1000 × 4 × 999 bootstraps).
#
# Original code for this chapter:
# [`ch08-The-Bootstrap.R`](original/ch08-The-Bootstrap.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from zcf_data import boot_indices
from zcffit import monthly, scalars, simple

RS = simple(monthly("msft", smpl="1998-01::2012-05"))   # columns: MSFT
RC = np.log1p(RS)
n = len(RS)
W0, rf = 100000, 0.03 / 12
s = sp.sumstats(pd.concat([RS["MSFT"].rename("S"), RC["MSFT"].rename("C")], axis=1),
                stats=["mean", "sd"], output="numeric")
muS, sdS, muC, sdC = s.loc["S", "Mean"], s.loc["S", "Std. Dev."], s.loc["C", "Mean"], s.loc["C", "Std. Dev."]
ex8_1_est = scalars(mu_cc=muC, sigma_cc=sdC, mu_simple=muS, sigma_simple=sdS, se_mu_cc=sdC / np.sqrt(n),
                    se_sigma_cc=sdC / np.sqrt(2 * n), se_mu_simple=sdS / np.sqrt(n), se_sigma_simple=sdS / np.sqrt(2 * n))
ex8_1_est

# %% [markdown]
# ## 8.2 — Functions of the GWN parameters
#
# ```r
# f1.hat = muhatS + sigmahatS*qnorm(0.05); f2.hat = -W0*f1.hat
# f3.hat = -W0*(exp(muhatC + sigmahatC*qnorm(0.05)) - 1); f4.hat = (muhatS-r.f)/sigmahatS
# ```

# %%
z05, z01, z001 = norm.ppf([0.05, 0.01, 0.001])
f = {"f1": muS + sdS * z05, "f2": -W0 * (muS + sdS * z05), "f3": -W0 * (np.exp(muC + sdC * z05) - 1),
     "f4": (muS - rf) / sdS}
ex8_2_f = scalars(**f)
ex8_2_f

# %% [markdown]
# ## 8.3 — Standard errors of quantiles, VaR and the Sharpe ratio (analytic)
#
# ```r
# seQhat.05 = (sigmahatS/sqrt(n.obs))*sqrt(1 + 0.5*qnorm(0.05)^2); ... ± 2 SE
# VaR.N.05 = -qhat.05*W0; VaR.LN.05 = -W0*(exp(qhat.05)-1); seVaR.LN.05 = W0*exp(qhat.05)*seQhat.05
# SRhat = (muhatS - r.f); seSRhat = sqrt((1/n.obs)*(1 + 0.5*(SRhat^2)))
# ```

# %%
def qse(mu, sd, z):
    q = mu + sd * z
    return q, sd / np.sqrt(n) * np.sqrt(1 + 0.5 * z ** 2)


out = {}
for lab, z in [("05", z05), ("01", z01), ("001", z001)]:
    q, se = qse(muS, sdS, z)
    out.update({f"q{lab}": q, f"se_q{lab}": se, f"lo_q{lab}": q - 2 * se, f"hi_q{lab}": q + 2 * se})
ex8_3_q = scalars(**out)
out = {}
for lab, z in [("05", z05), ("01", z01)]:
    q, se = qse(muS, sdS, z)
    out.update({f"varN{lab}": -q * W0, f"se_varN{lab}": W0 * se})
    q, se = qse(muC, sdC, z)
    v, sv = -W0 * (np.exp(q) - 1), W0 * np.exp(q) * se
    out.update({f"varLN{lab}": v, f"se_varLN{lab}": sv, f"lo_varLN{lab}": v - 2 * sv, f"hi_varLN{lab}": v + 2 * sv})
ex8_3_var = scalars(**out)
SR = muS - rf                       # the book's code (no division by sigma)
seSR = np.sqrt((1 / n) * (1 + 0.5 * SR ** 2))
ex8_3_sr = scalars(sr=SR, se_sr=seSR, lo=SR - 2 * seSR, hi=SR + 2 * seSR, sr_ratio=(muS - rf) / sdS)
ex8_3_var

# %% [markdown]
# ## 8.3 — The delta method
#
# ```r
# var.thetahatS = diag(c(se.muhatS^2, se.sigmahatS^2))
# dm1 = deltaMethod(thetahatS, "mu+sigma*q.05", var.thetahatS); ... dm4 = "(mu-r.f)/sigma"
# dm3 = deltaMethod(thetahatC, "-W0*(exp(mu+sigma*q.05)-1)", var.thetahatC)
# ```
#
# `sp.nlcom` takes the pair (θ̂, V̂) directly, as `car::deltaMethod` and
# Stata's `ereturn post b V` + `nlcom` do, and its expressions may use
# `invnormal()`.


# %%
def posted(mu, sd):
    b = pd.Series({"mu": mu, "sigma": sd})
    V = pd.DataFrame(np.diag([sd ** 2 / n, sd ** 2 / (2 * n)]), index=b.index, columns=b.index)
    return b, V


thS, thC = posted(muS, sdS), posted(muC, sdC)
q05 = "invnormal(0.05)"
exprs = {"dm1": (thS, f"mu+sigma*{q05}"), "dm2": (thS, f"-{W0}*(mu+sigma*{q05})"),
         "dm3": (thC, f"-{W0}*(exp(mu+sigma*{q05})-1)"), "dm4": (thS, f"(mu-{rf!r})/sigma")}
dm = {k: sp.nlcom(fit, e) for k, (fit, e) in exprs.items()}
for k, d in dm.items():
    globals()[f"ex8_3_{k}"] = scalars(est=d["estimate"], se=d["se"])
pd.DataFrame({k: [d["estimate"], d["se"]] for k, d in dm.items()}, index=["estimate", "SE"])

# %% [markdown]
# ## 8.5 — The jackknife
#
# ```r
# muhat.jack = jackknife(coredata(msftRetS), mean); muhat.jack$jack.se
# f1.jack = jackknife(1:n.obs, theta=theta.f1, coredata(msftRetS)); ... f4
# varhat.jack = (((n.obs-1)^2)/n.obs)*var(thetahat.loo)     # leave-one-out (mu, sigma)
# ```


# %%
def fstat(k):
    def g(d):
        x = d["MSFT"]
        mu, sd = x.mean(), x.std()
        return {"f1": mu + sd * z05, "f2": -W0 * (mu + sd * z05), "f3": -W0 * (np.exp(mu + sd * z05) - 1),
                "f4": (mu - rf) / sd, "mu": mu, "sigma": sd}[k]
    return g


jk = sp.jackknife(RS, fstat("mu"))
ex8_5_jack_mu = scalars(est=jk.estimate, se=jk.se, se_analytic=sdS / np.sqrt(n))
for k in ["f1", "f2", "f3", "f4"]:
    j = sp.jackknife(RC if k == "f3" else RS, fstat(k))
    globals()[f"ex8_5_jack_{k}"] = scalars(est=j.estimate, se=j.se, se_dm=dm[f"dm{k[1]}"]["se"])
jv = sp.jackknife(RS, lambda d: pd.Series({"mu": d["MSFT"].mean(), "sigma": d["MSFT"].std()}))
Vj = jv.vcov()
ex8_5_jack_vec = scalars(v_mu=Vj.loc["mu", "mu"], v_sigma=Vj.loc["sigma", "sigma"], c_mu_sigma=Vj.loc["mu", "sigma"],
                         corr=Vj.loc["mu", "sigma"] / np.sqrt(Vj.loc["mu", "mu"] * Vj.loc["sigma", "sigma"]))
ex8_5_jack_vec

# %% [markdown]
# ## 8.6 — The nonparametric bootstrap
#
# ```r
# B = 1000; set.seed(123)
# for (i in 1:B) { boot.data = sample(msftRetS, n.obs, replace=TRUE); muhat.boot[i] = mean(boot.data) }
# mean(muhat.boot) - muhatS; sd(muhat.boot)
# set.seed(123); muhat.boot = boot(msftRetS, statistic = mean.boot, R=999)   # and sd, f1..f4
# ```
#
# The bias (`BootstrapResult.bias`) is the mean of the bootstrap replicates
# minus the estimate; the standard error is their standard deviation.


# %%
def boot(df, k, reps):
    b = sp.bootstrap(df, fstat(k), indices=boot_indices(len(df), reps, 123))
    return scalars(est=b.estimate, bias=b.bias, se=b.se)


ex8_6_boot_brute = boot(RS, "mu", 1000)
ex8_6_boot_mu = boot(RS, "mu", 999)
ex8_6_boot_sigma = boot(RS, "sigma", 999)
ex8_6_boot_f1 = boot(RS, "f1", 999)
ex8_6_boot_f2 = boot(RS, "f2", 999)
ex8_6_boot_f3 = boot(RC, "f3", 999)
ex8_6_boot_f4 = boot(RS, "f4", 999)
pd.DataFrame({k: globals()[f"ex8_6_boot_{k}"].params for k in ["mu", "sigma", "f1", "f2", "f3", "f4"]})
