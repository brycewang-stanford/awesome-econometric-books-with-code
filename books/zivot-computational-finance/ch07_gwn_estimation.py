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
# # Chapter 7 — Estimating the Gaussian white noise (GWN) model
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `apply(gwnRetC, 2, mean)`, `var`, `sd` | `sp.sumstats(df, stats=["mean", "variance", "sd"])` | `summarize` |
# | `var(gwnRetC)`, `cor(gwnRetC)` | pandas `.cov()`, `sp.pwcorr` | `correlate, covariance` |
# | `muhat ± qt(0.975, n-1)*seMuhat` | `sp.ttest(df, y="MSFT").ci` | `ci means` |
# | standard errors and ±2 SE intervals from the GWN formulas | arithmetic on the estimates | arithmetic |
#
# Data: monthly continuously compounded returns of MSFT, SBUX and the S&P
# 500, February 1998 to May 2012 (172 months), as in the book.
#
# **Not covered.** §7.6, the Monte Carlo study of the estimators
# (`set.seed(111)`, R's `rnorm`/`rmvnorm` draws, which NumPy cannot
# reproduce; the book's coverage numbers would not be matched); the plots.
#
# Original code for this chapter:
# [`ch07-Estimation-of-The-GWN-Model.R`](original/ch07-Estimation-of-The-GWN-Model.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from zcffit import monthly, scalars, simple, vector

names = ["MSFT", "SBUX", "SP500"]
pairs = [("MSFT", "SBUX"), ("MSFT", "SP500"), ("SBUX", "SP500")]
r = np.log1p(simple(monthly("msft", "sbux", "sp500", smpl="1998-01::2012-05")))[names]
n = len(r)
s = sp.sumstats(r, stats=["mean", "variance", "sd"], output="numeric")
s

# %% [markdown]
# ## 7.4 — Estimates of μ, σ², σ, the covariances and the correlations
#
# ```r
# muhat = apply(gwnRetC, 2, mean); sigma2hat = apply(gwnRetC, 2, var); sigmahat = apply(gwnRetC, 2, sd)
# covmat = var(gwnRetC); cormat = cor(gwnRetC)
# ```

# %%
mu, s2, sd = s["Mean"], s["Variance"], s["Std. Dev."]
C = r.cov()
Rho = sp.pwcorr(r, output="dataframe")
cov = pd.Series({f"{a}_{b}": C.loc[a, b] for a, b in pairs})
rho = pd.Series({f"{a}_{b}": Rho.loc[a, b] for a, b in pairs})
ex7_4_mu = scalars(**vector("mu_", mu))
ex7_4_sigma = scalars(**vector("s2_", s2), **vector("sd_", sd))
ex7_4_cov = scalars(**vector("cov_", cov))
ex7_4_cor = scalars(**vector("cor_", rho))
ex7_4_cor

# %% [markdown]
# ## 7.5.2 — Standard errors
#
# ```r
# seMuhat = sigmahat/sqrt(n.obs); seSigma2hat = sigma2hat/sqrt(n.obs/2); seSigmahat = sigmahat/sqrt(2*n.obs)
# seCovhat = sqrt(sigma2_i*sigma2_j*(1 + rhohat^2))/sqrt(n.obs); seRhohat = (1 - rhohat^2)/sqrt(n.obs)
# ```

# %%
se_mu, se_s2, se_sd = sd / np.sqrt(n), s2 / np.sqrt(n / 2), sd / np.sqrt(2 * n)
se_cov = pd.Series({f"{a}_{b}": np.sqrt(s2[a] * s2[b] * (1 + rho[f"{a}_{b}"] ** 2)) / np.sqrt(n) for a, b in pairs})
se_rho = (1 - rho ** 2) / np.sqrt(n)
ex7_5_se = scalars(**vector("mu_", se_mu), **vector("s2_", se_s2), **vector("sd_", se_sd),
                   **vector("cov_", se_cov), **vector("cor_", se_rho), tstat_MSFT=mu["MSFT"] / se_mu["MSFT"],
                   tstat_SBUX=mu["SBUX"] / se_mu["SBUX"], tstat_SP500=mu["SP500"] / se_mu["SP500"])
ex7_5_se

# %% [markdown]
# ## 7.5.3 — Confidence intervals
#
# ```r
# t.975 = qt(0.975, df=n.obs-1); lower = muhat - t.975*seMuhat; upper = muhat + t.975*seMuhat
# lowerSigma2 = sigma2hat - 2*seSigma2hat; ...   # approximate 95% intervals for σ², σ, σij, ρij
# ```
#
# The exact t interval for μ is what `sp.ttest` reports.

# %%
ci = {}
for v in names:
    t = sp.ttest(r, y=v)
    ci[f"lo_{v}"], ci[f"hi_{v}"] = t.ci
ex7_5_ci_mu = scalars(**ci)
ap = {}
for lab, est, se in [("s2", s2, se_s2), ("sd", sd, se_sd), ("cov", cov, se_cov), ("cor", rho, se_rho)]:
    for k in est.index:
        ap[f"{lab}lo_{k}"], ap[f"{lab}hi_{k}"] = est[k] - 2 * se[k], est[k] + 2 * se[k]
ex7_5_ci_other = scalars(**ap)
ex7_5_ci_mu

# %% [markdown]
# ## 7.9 — Problems: monthly cc returns of five stocks
#
# ```r
# fiveStocks = to.monthly(merge(amznDailyPrices, baDailyPrices, costDailyPrices, jwnDailyPrices, sbuxDailyPrices))
# fiveStocksRet = na.omit(Return.calculate(fiveStocks, method = "log"))
# ```
#
# Amazon's prices start in January 1998, so the returns run from February
# 1998 to December 2014 (203 months).

# %%
five = np.log(monthly("amzn", "ba", "cost", "jwn", "sbux")).diff().dropna()
ex7_9_five = scalars(n=len(five), **vector("first_", five.iloc[0]), **vector("last_", five.iloc[-1]))
ex7_9_five
