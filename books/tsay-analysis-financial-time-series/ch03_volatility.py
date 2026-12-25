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
# # Chapter 3 — Conditional heteroscedastic models
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 3,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Book (R, fGarch) | StatsPAI | Stata |
# |---|---|---|
# | `Box.test(x^2, lag, type="Ljung")` | `sp.ljungbox` | `wntestq` |
# | `archTest(x, m)` (regression of the squared series on its lags) | `sp.regress` | `regress` |
# | Engle's LM test | `sp.estat(fit, "archlm", lags=m)` | `estat archlm, lags(m)` |
# | `garchFit(~garch(q,0))` | `sp.garch(x, p=0, q=q)` | `arch x, arch(1/q)` |
# | `garchFit(~arma(3,0)+garch(1,1))` | `sp.garch(x, ar=3)` | `arch x, ar(1/3) arch(1) garch(1)` |
# | `cond.dist="std"` | `dist="t"` | `distribution(t)` |
# | GARCH-M | `sp.garch(x, in_mean=True)` | `arch x, archm arch(1) garch(1)` |
# | EGARCH (book's own program) | `sp.garch(x, model="egarch")` | `arch x, earch(1) egarch(1)` |
# | TGARCH / GJR | `sp.garch(x, model="gjr")` | `arch x, arch(1) tarch(1) garch(1)` |
# | IGARCH(1,1) | `sp.garch(x, model="igarch")` | `arch x, arch(1) garch(1) constraints()` with α + β = 1 |
#
# **How these numbers compare with the book's.** fGarch and the RATS programs
# start the variance recursion differently from Stata's `arch`, whose
# convention `sp.garch` follows (`presample="stata"`), so the book's estimates
# differ from these in the third or fourth digit. Tsay's EGARCH(1,0) writes
# the log variance with the AR(1) operator on the left,
# `(1 − αB) ln σ²_t = (1 − α) α₀ + g(ε_{t−1})`, `g(ε) = θε + γ(|ε| − E|ε|)`:
# that is Nelson's EGARCH(1,1) below (Stata `earch(1) egarch(1)`), with the
# constant reparametrised. Standard errors: the inverse of the observed
# information, `sp.garch(vce="oim")`, Stata `arch, vce(oim)`.
#
# **Not covered.** CHARMA and random-coefficient AR models, which StatsPAI
# 1.48.0 does not fit. The APARCH and NGARCH models: `sp.garch(model="aparch")`
# and `model="ngarch"` fit them, but Stata has no reference for them (Stata's
# `arch, aparch` likelihood does not equal the sum over its own predicted
# variances, and Stata has no NGARCH). The stochastic volatility model, which
# StatsPAI fits by MCMC (`sp.stochvol`) and Stata does not fit at all; the
# forecasts of the volatility. Plots.
#
# Chapter 3 has no code on the book's page; the data are listed there
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import Fit, arch_fit, gjr_fit, lb, scalars

PARITY_NOTES = {
    "sec3_5_sp_ar3_garch": "same log likelihood on both sides; the estimates agree to 3e-6, the observed-information "
                           "standard errors (two numerical Hessians) to 3e-4",
    "sec3_6_garchm": "same log likelihood on both sides; the estimates agree to 3e-6, the observed-information "
                     "standard errors (two numerical Hessians) to 3e-4",
    "sec3_8_egarch_lb": "from the standardised residuals of sec3_8_egarch (same do-file run)",
    "sec3_8_egarch": "Stata from its default starting values stops at a lower local maximum (log likelihood 1131.55); from"
                    " a neutral start (stata/ch03.do) it reaches the maximum, 1166.03. The absolute-value term puts kinks in the "
                    "likelihood, which Stata's default difference steps cross: its standard error of the mean is then 1% "
                    "off. The do-file takes the last Newton steps from Stata's own estimates with smaller difference "
                    "steps (stata/tsfine.ado)",
}


def arch_test(x, m) -> Fit:
    """The book's ``archTest``: OLS of the squared demeaned series on its m
    lags; the F statistic of the regression and its p-value."""
    y = (np.asarray(x, float) - np.mean(x)) ** 2
    d = pd.DataFrame({"a": y})
    for i in range(1, m + 1):
        d[f"l{i}"] = d.a.shift(i)
    r = sp.regress("a ~ " + " + ".join(f"l{i}" for i in range(1, m + 1)), data=d.dropna())
    return scalars(F=r.diagnostics["F-statistic"], p=r.diagnostics["Prob (F-statistic)"], N=r.nobs)


def std_lb(fit) -> Fit:
    """Ljung-Box Q(10) and Q(20) of the standardised residuals and their squares."""
    z = np.asarray(fit.std_residuals)
    q = lb(z, [10, 20]).params
    q2 = lb(z ** 2, [10, 20]).params
    return scalars(Q10=q["Q10"], Q20=q["Q20"], Qsq10=q2["Q10"], Qsq20=q2["Q20"])


# %% [markdown]
# ## 3.3 — ARCH effects in the monthly log returns of Intel (Example 3.1)
#
# Monthly log returns of Intel, 1973–2008 (`m-intc7308.txt`): the Ljung–Box
# statistics of the returns, their absolute values and their squares, the
# F test of `archTest` and Engle's LM test with 12 lags.

# %%
intc = np.log1p(read("m-intc7308").rtn.to_numpy())
sec3_3_lb = lb(intc, 12)
sec3_3_lb_abs = lb(np.abs(intc), 12)
y = intc - intc.mean()
sec3_3_lb_sq = lb(y ** 2, 12)
sec3_3_archtest = arch_test(intc, 12)
fit0 = sp.regress("intc ~ 1", data=pd.DataFrame({"intc": intc}))
a = sp.estat(fit0, "archlm", lags=12, print_results=False)
sec3_3_archlm = scalars(chi2=a["statistic"], p=a["pvalue"])
print(sec3_3_lb, sec3_3_lb_sq, sec3_3_archtest, sec3_3_archlm, sep="\n\n")

# %% [markdown]
# ## 3.4 — ARCH models of the Intel returns
#
# An ARCH(3), then an ARCH(1) with Gaussian and with Student-t innovations.
# `sp.garch(p, q)` counts the GARCH terms in `p` and the ARCH terms in `q`
# (Stata's `garch(p)` and `arch(q)`).

# %%
arch3 = sp.garch(intc, p=0, q=3, vce="oim")
sec3_4_arch3 = arch_fit(arch3)
arch1 = sp.garch(intc, p=0, q=1, vce="oim")
sec3_4_arch1 = arch_fit(arch1)
sec3_4_arch1_lb = std_lb(arch1)
arch1t = sp.garch(intc, p=0, q=1, dist="t", vce="oim")
sec3_4_arch1_t = arch_fit(arch1t)
print(arch3.summary(), arch1.summary(), arch1t.summary(), sep="\n")

# %% [markdown]
# ## 3.5 — GARCH(1,1) models of the Intel returns

# %%
g11 = sp.garch(intc, vce="oim")
sec3_5_intc_garch = arch_fit(g11)
sec3_5_intc_garch_lb = std_lb(g11)
g11t = sp.garch(intc, dist="t", vce="oim")
sec3_5_intc_garch_t = arch_fit(g11t)
print(g11.summary(), g11t.summary(), sep="\n")

# %% [markdown]
# ## 3.7 — IGARCH(1,1) of the Intel returns
#
# The integrated GARCH model imposes α₁ + β₁ = 1:
# `σ²_t = α₀ + β₁ σ²_{t−1} + (1 − β₁) a²_{t−1}`. Fitted here to the monthly
# Intel log returns of Sections 3.4–3.5 (as Tsay's `Igarch` R function is
# applied to them in his R book). `sp.garch(model="igarch")` (StatsPAI 1.48.0)
# computes β₁ from the constraint, with a delta-method standard error; Stata
# fits `arch` with the constraint `[ARCH]L.arch + [ARCH]L.garch = 1`.

# %%
ig = sp.garch(intc, model="igarch", vce="oim")
sec3_7_intc_igarch = arch_fit(ig)
sec3_7_intc_igarch_ll = scalars(ll=ig.log_likelihood)
print(ig.summary())

# %% [markdown]
# ## 3.5 — S&P 500 monthly excess returns (Example 3.3)
#
# Monthly excess returns of the S&P 500 index, 1926–1991 (`sp500.dat`): an
# AR(3)-GARCH(1,1) and a GARCH(1,1) with a constant mean.

# %%
spx = read("sp500").sp.to_numpy()
sp_ar3 = sp.garch(spx, ar=3, vce="oim")
sec3_5_sp_ar3_garch = arch_fit(sp_ar3)
sp_g = sp.garch(spx, vce="oim")
sec3_5_sp_garch = arch_fit(sp_g)
sec3_5_sp_garch_lb = std_lb(sp_g)
print(sp_ar3.summary(), sp_g.summary(), sep="\n")

# %% [markdown]
# ## 3.6 — GARCH-M of the S&P 500 excess returns
#
# The conditional variance enters the mean equation (Stata's `archm`).

# %%
gm = sp.garch(spx, in_mean=True, vce="oim")
sec3_6_garchm = arch_fit(gm)
print(gm.summary())

# %% [markdown]
# ## 3.8 — EGARCH of the monthly IBM log returns (Example 3.4)
#
# Monthly log returns of IBM, 1926–1997: an AR(1) mean and Nelson's
# EGARCH(1,1) variance. The book's file `m-ibmvwew2697.txt` has no IBM return
# for July 1927 and March 1933 (a `.`); the IBM column of
# `m-ibmvwewsp2603.txt`, which has both months, is used here for the same
# 864 months.

# %%
ibm = np.log1p(read("m-ibmvwewsp2603").ibm.to_numpy()[:864])
eg = sp.garch(ibm, model="egarch", ar=1, vce="oim")
sec3_8_egarch = arch_fit(eg)
sec3_8_egarch_lb = std_lb(eg)
print(eg.summary(), sec3_8_egarch_lb, sep="\n")

# %% [markdown]
# ## 3.9 — Threshold GARCH of the monthly IBM log returns in percent
#
# Monthly log returns of IBM in percent, 1926–2003 (`m-ibmvwewsp2603.txt`).
# The book's TGARCH(1,1),
# `σ²_t = α₀ + (α₁ + γ₁ N_{t−1}) a²_{t−1} + β₁ σ²_{t−1}` with `N = 1` after a
# negative shock, is `sp.garch(model="gjr")`. Stata's `tarch` term is on
# positive shocks, so `α₁ = arch + tarch` and `γ₁ = −tarch` (the do-file
# computes them with `lincom`).

# %%
ibm100 = 100 * np.log1p(read("m-ibmvwewsp2603").ibm.to_numpy())
gjr = sp.garch(ibm100, model="gjr", vce="oim")
sec3_9_gjr = gjr_fit(gjr)
sec3_9_gjr_lb = std_lb(gjr)
print(gjr.summary(), sec3_9_gjr_lb, sep="\n")
