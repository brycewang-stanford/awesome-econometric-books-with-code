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
# # Chapter 9 — Hypothesis testing in the GWN model
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `(muhat - mu0)/sehat.muhat`, `2*(1 - pt(S, 59))` | `sp.ttest(df, y="ret", mu=mu0)` | `ttest ret == mu0` |
# | z-scores, ±2 SE intervals, tests of ρ = 0.5, of μ₁ = μ₂ and of equal Sharpe ratios | arithmetic on `sp.sumstats` / `sp.pwcorr` estimates | arithmetic |
# | `skewness`, `kurtosis`, JB = n(S²/6 + K²/24), `jarque.bera.test` | `sp.jarque_bera(df, "MSFT")` | `summarize, detail`, then the formula |
# | `rollapply(…, 24, mean)`, `sd` | `sp.rolling("SBUX ~ 1", window=24)` | moving windows in Mata |
# | bootstrap loop with `sample()`, `boot(x, ValueAtRisk.boot, R=999)` | `sp.bootstrap(df, statistic, indices=boot_indices(n, B, 123))` | the same resamples, in Mata |
#
# Data: monthly cc returns of MSFT, SBUX and the S&P 500, February 1998 to
# May 2012 (172 months); the five stocks of §9.11 (AMZN, BA, COST, JWN,
# SBUX), February 1998 to December 2014 (203 months).
#
# **How the book's numbers compare.** The data-based numbers are the
# book's. Two parts rest on random draws R cannot share with Python:
#
# * §9.3 tests hypotheses on 60 simulated GWN returns (`set.seed(123)`,
#   μ = 0.05, σ = 0.10). The sample here is drawn with NumPy
#   (`zcf_data.sim_returns()`, written to `<cache>/csv/sim60.csv` for Stata),
#   so the test statistics differ from the book's; the computations are the
#   same.
# * The bootstraps of §9.11 use the resamples `zcf_data.boot_indices()`
#   draws (NumPy, seed 123), passed to `sp.bootstrap(..., indices=)` and
#   exported to Stata in `<cache>/csv/boot_five203.csv`. In R the five
#   `boot()` calls for the VaR follow each other without a new `set.seed`;
#   here each starts from seed 123.
#
# **Not covered.** The plots (time series, rolling estimates with bands,
# bootstrap histograms and QQ plots); `boot.ci` intervals (see Chapter 8:
# `sp.bootstrap`'s intervals follow other conventions than `boot.ci`'s and
# Stata's).
#
# Original code for this chapter:
# [`ch09-Hypothesis-Testing.R`](original/ch09-Hypothesis-Testing.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import chi2, norm, t as tdist
from zcf_data import boot_indices, sim_returns
from zcffit import monthly, scalars, simple, vector

names = ["MSFT", "SBUX", "SP500"]
r = np.log1p(simple(monthly("msft", "sbux", "sp500", smpl="1998-01::2012-05")))[names]
n = len(r)
sim = pd.DataFrame({"ret": sim_returns()})
sim.describe().T

# %% [markdown]
# ## 9.3 — z and t tests on a simulated GWN sample
#
# ```r
# set.seed(123); ret.sim = 0.05 + rnorm(60, sd = 0.10)
# z.score.05 = (muhat - 0.05)/(sigma/sqrt(n.obs)); p.value = 2*(1 - pnorm(abs(z.score.05)))
# t.ratio.05 = (muhat - 0.05)/(sigmahat/sqrt(n.obs)); 2*(1 - pt(S.vals, df=59))
# ```

# %%
m60, n60 = sim["ret"].mean(), len(sim)
se_known = 0.10 / np.sqrt(n60)
out, one, tt = {}, {}, {}
for mu0, lab in [(0.05, "05"), (0.06, "06"), (0.10, "10")]:
    z = (m60 - mu0) / se_known
    out.update({f"z{lab}": z, f"p{lab}": 2 * (1 - norm.cdf(abs(z)))})
    one.update({f"z{lab}": z, f"p{lab}": 1 - norm.cdf(z)})
    res = sp.ttest(sim, y="ret", mu=mu0)
    tt.update({f"t{lab}": res.statistic, f"p{lab}": res.pvalue})
ex9_3_z = scalars(muhat=m60, se=se_known, **out)
ex9_3_z1 = scalars(**one)
ex9_3_t = scalars(sehat=res.se, qt975=tdist.ppf(0.975, n60 - 1), **tt)
ex9_3_t

# %% [markdown]
# ## 9.4 — Tests on the GWN estimates of MSFT, SBUX and the S&P 500
#
# ```r
# z.scores = muhat.vals/se.muhat; 2*(1-pnorm(S.vals))                  # H0: mu = 0
# se.rhohat = (1 - rhohat.vals^2)/sqrt(n.obs); z.scores = (rhohat.vals - 0.5)/se.rhohat
# lower = muhat.vals - 2*se.muhat; ...                                   # ±2 SE intervals
# delta.hat = muhat["MSFT"] - muhat["SBUX"]; sehat.deltahat = sqrt((s2_1 + s2_2 - 2*cov)/n.obs)
# SR.msft - SR.sbux, var = 2 + 0.5*(SR1^2 + SR2^2) - 2*rho*(1 + 0.5*SR1*SR2)
# ```
#
# `sp.ttest` gives the z-score of μ = 0 (it is the t statistic); the book's
# p-value uses the normal distribution.

# %%
s = sp.sumstats(r, stats=["mean", "sd", "variance"], output="numeric")
mu, sd = s["Mean"], s["Std. Dev."]
se_mu = sd / np.sqrt(n)
zmu = pd.Series({v: sp.ttest(r, y=v).statistic for v in names})
C = sp.pwcorr(r, output="dataframe")
pairs = [("MSFT", "SBUX"), ("MSFT", "SP500"), ("SBUX", "SP500")]
rho = pd.Series({f"{a}_{b}": C.loc[a, b] for a, b in pairs})
se_rho = (1 - rho ** 2) / np.sqrt(n)
zr = (rho - 0.5) / se_rho
ex9_4_means = scalars(**vector("mu_", mu), **vector("se_", se_mu), **vector("z_", zmu),
                      **vector("p_", pd.Series(2 * norm.sf(zmu.abs()), index=zmu.index)), **vector("lo_", mu - 2 * se_mu),
                      **vector("hi_", mu + 2 * se_mu))
ex9_4_cor = scalars(**vector("cor_", rho), **vector("se_", se_rho), **vector("z_", zr),
                    **vector("p_", pd.Series(2 * norm.sf(zr.abs()), index=zr.index)), **vector("lo_", rho - 2 * se_rho),
                    **vector("hi_", rho + 2 * se_rho))
cov_ms = r["MSFT"].cov(r["SBUX"])
d = mu["MSFT"] - mu["SBUX"]
se_d = np.sqrt((s.loc["MSFT", "Variance"] + s.loc["SBUX", "Variance"] - 2 * cov_ms) / n)
rf = 0.03 / 12
sr1, sr2 = (mu["MSFT"] - rf) / sd["MSFT"], (mu["SBUX"] - rf) / sd["SBUX"]
se_sr = np.sqrt(2 + 0.5 * (sr1 ** 2 + sr2 ** 2) - 2 * rho["MSFT_SBUX"] * (1 + 0.5 * sr1 * sr2))
ex9_4_diff = scalars(delta=d, se=se_d, S=abs(d / se_d))
ex9_4_sharpe = scalars(sr_MSFT=sr1, sr_SBUX=sr2, delta=sr1 - sr2, se=se_sr, S=abs((sr1 - sr2) / se_sr))
ex9_4_means

# %% [markdown]
# ## 9.6 — Normality (Jarque–Bera) and rolling estimates for SBUX
#
# ```r
# qchisq(c(0.90, 0.95, 0.99), 2)
# skewhat = skewness(gwnMonthlyRetC); ekurthat = kurtosis(gwnMonthlyRetC)
# JB = n.obs*((skewhat^2)/6 + (ekurthat^2)/24); jarque.bera.test(gwnMonthlyRetC[, 1])
# roll.muhat = rollapply(gwnMonthlyRetC, width = 24, FUN = mean); roll.sigmahat = ... sd
# ```
#
# `sp.jarque_bera` is `tseries::jarque.bera.test`: its skewness and
# kurtosis are the moment ratios PerformanceAnalytics reports (kurtosis − 3
# is the excess kurtosis), and its JB is `n(S²/6 + K²/24)`, as in the book.
# (`sp.sktest` is the D'Agostino test that Stata's `sktest` runs, not JB.)

# %%
jb = {v: sp.jarque_bera(r, v) for v in names}
nt = pd.DataFrame({v: {"skewness": t.skewness, "excess_kurtosis": t.kurtosis - 3, "jarque_bera": t.statistic,
                       "jb_pvalue": t.pvalue} for v, t in jb.items()}).T
ex9_6_jb = scalars(**vector("q", chi2.ppf([0.90, 0.95, 0.99], 2)), **vector("skew_", nt["skewness"]),
                   **vector("ekurt_", nt["excess_kurtosis"]), **vector("jb_", nt["jarque_bera"]),
                   **vector("p_", nt["jb_pvalue"]))
w = sp.rolling("SBUX ~ 1", data=r.reset_index(drop=True), window=24)
m, s_ = w["Intercept"], w["rmse"]
lo_m, hi_m, lo_s, hi_s = m - 2 * s_ / np.sqrt(24), m + 2 * s_ / np.sqrt(24), s_ - 2 * s_ / np.sqrt(48), s_ + 2 * s_ / np.sqrt(48)
ex9_6_roll = scalars(mumin=m.min(), mumax=m.max(), sdmin=s_.min(), sdmax=s_.max(), lomu_min=lo_m.min(),
                     himu_max=hi_m.max(), losd_min=lo_s.min(), hisd_max=hi_s.max(), nwin=len(w))
ex9_6_jb

# %% [markdown]
# ## 9.11 — Problems: GWN estimates and bootstrap standard errors for five stocks
#
# ```r
# muhat.vals = apply(fiveStocksRet, 2, mean); ... rhohat.vals = cor.mat[lower.tri(cor.mat)]
# se.muhat = sigmahat.vals/sqrt(nobs); se.sigma2hat = sigma2hat.vals/sqrt(nobs/2); ...
# B = 1000; set.seed(123); for (i in 1:B) { idx = sample(1:n.obs, replace=TRUE); ... }
# AMZN.VaR.boot = boot(coredata(fiveStocksRet)[, "AMZN"], statistic = ValueAtRisk.boot, R=999)
# ```

# %%
stocks = ["AMZN", "BA", "COST", "JWN", "SBUX"]
five = np.log(monthly("amzn", "ba", "cost", "jwn", "sbux")).diff().dropna()[stocks]
n5 = len(five)
lower = [(a, b) for i, a in enumerate(stocks) for b in stocks[i + 1:]]


def gwn(d):
    c = d.corr()
    return pd.Series({**{f"mu_{v}": d[v].mean() for v in stocks}, **{f"s2_{v}": d[v].var() for v in stocks},
                      **{f"sd_{v}": d[v].std() for v in stocks}, **{f"cor_{a}_{b}": c.loc[a, b] for a, b in lower}})


g = gwn(five)
s5 = sp.sumstats(five, stats=["mean", "variance", "sd"], output="numeric")
C5 = sp.pwcorr(five, output="dataframe")
ex9_11_est = scalars(**vector("mu_", s5["Mean"]), **vector("s2_", s5["Variance"]), **vector("sd_", s5["Std. Dev."]))
ex9_11_corr = scalars(**{f"cor_{a}_{b}": C5.loc[a, b] for a, b in lower},
                      **{f"cov_{a}_{b}": five[a].cov(five[b]) for a, b in lower})
se = {**{f"mu_{v}": g[f"sd_{v}"] / np.sqrt(n5) for v in stocks}, **{f"s2_{v}": g[f"s2_{v}"] / np.sqrt(n5 / 2) for v in stocks},
      **{f"sd_{v}": g[f"sd_{v}"] / np.sqrt(2 * n5) for v in stocks},
      **{f"cor_{a}_{b}": (1 - g[f"cor_{a}_{b}"] ** 2) / np.sqrt(n5) for a, b in lower}}
ex9_11_se = scalars(**se)
bt = sp.bootstrap(five, gwn, indices=boot_indices(n5, 1000, 123))
ex9_11_boot = scalars(**bt.std_errors)
pd.DataFrame({"analytic": pd.Series(se), "bootstrap": bt.std_errors})

# %%
def var05(d, v):
    x = d[v]
    return (np.exp(x.mean() + x.std() * norm.ppf(0.05)) - 1) * 100000


out = {}
for v in stocks:
    b = sp.bootstrap(five, lambda d, v=v: var05(d, v), indices=boot_indices(n5, 999, 123))
    out.update({f"est_{v}": b.estimate, f"bias_{v}": b.bias, f"se_{v}": b.se})
ex9_11_varboot = scalars(**out)
ex9_11_varboot
