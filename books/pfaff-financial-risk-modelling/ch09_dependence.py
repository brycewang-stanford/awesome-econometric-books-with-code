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
# # Chapter 9 — Modelling dependence
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 9 (listings `C9R1`, `C9R2`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `garchFit(~garch(1,1), cond.dist = "std")` | `sp.garch(y, dist="t", vce="oim")` | `arch y, arch(1) garch(1) distribution(t)` |
# | `x@residuals / sqrt(x@h.t)` | `res.std_residuals` | `predict, residuals` / `predict, variance` |
# | `cor(x, y, method = "kendall")` | `sp.ktau(d, "x", "y")` (tau-b) | `ktau x y` (`r(tau_b)`) |
# | `copClayton@iTau`, `copGumbel@iTau` | 2τ/(1 − τ), 1/(1 − τ) | the same |
#
# **How the estimates compare with the book's.** As in Chapter 8, fGarch
# starts the variance recursion differently from Stata's `arch`; StatsPAI
# follows Stata (`presample="stata"`) and is compared with it.
#
# **Not covered.** The t copula fitted by Kendall's tau
# (`QRM::fit.tcopula`), its simulation (`rcopula.t`) and the 95% ES of the
# portfolio from 100,000 simulated draws (`C9R1`); the Clayton–Gumbel
# mixture copula estimated by maximum likelihood (`C9R2`). StatsPAI has
# no copula functions, and Stata no copula command.
#
# Original code for this chapter:
# [`C9R1.R`](original/inst/BookEx/C9R1.R),
# [`C9R2.R`](original/inst/BookEx/C9R2.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from frapo_data import read
from pffit import scalars, arch_fit, returnseries

PARITY_NOTES = {
    "ex9_1_garch_cac": "the same maximum: log likelihood -2752.5164541568 in StatsPAI, "
                       "-2752.5164541708 in Stata; the likelihood is flat in the GARCH terms, so the "
                       "two optimisers stop 1e-4 apart",
    "ex9_1_garch_ftse": "the same maximum: log likelihood -2109.3449450624 in StatsPAI, "
                        "-2109.3449450630 in Stata; the t degrees of freedom are poorly "
                        "determined, and the standard errors differ in the fourth decimal",
}

# %% [markdown]
# ## Listing 9.1 — t-GARCH(1,1) of the losses of DAX, SMI, CAC and FTSE
#
# ```r
# loss <- as.data.frame(na.omit(-1.0 * diff(log(EuStockMarkets)) * 100.0))
# gfit <- lapply(loss, garchFit, formula = ~ garch(1,1), cond.dist = "std", trace = FALSE)
# gprog <- unlist(lapply(gfit, function(x) predict(x, n.ahead = 1)[3]))
# gshape <- unlist(lapply(gfit, function(x) x@fit$coef[5]))
# gresid <- as.matrix(data.frame(lapply(gfit, function(x) x@residuals / sqrt(x@h.t))))
# ```

# %%
eu = read("EuStockMarkets")
loss = (-np.log(eu).diff() * 100).iloc[1:].reset_index(drop=True)
fits = {c: sp.garch(loss[c].to_numpy(), p=1, q=1, dist="t", vce="oim") for c in loss.columns}
ex9_1_garch_dax = arch_fit(fits["DAX"])
ex9_1_garch_smi = arch_fit(fits["SMI"])
ex9_1_garch_cac = arch_fit(fits["CAC"])
ex9_1_garch_ftse = arch_fit(fits["FTSE"])
fc, res = {}, {}
for c, g in fits.items():
    z = np.asarray(g.std_residuals)
    fc[f"sigma_{c}"] = float(np.sqrt(g.forecast(1)[0]))
    fc[f"nu_{c}"] = g.nu
    res.update({f"mean_{c}": z.mean(), f"sd_{c}": z.std(ddof=1),
                f"z1_{c}": z[0], f"z2_{c}": z[1], f"z3_{c}": z[2]})
ex9_1_fcst = scalars(**fc)
ex9_1_resid = scalars(**res)
print(pd.DataFrame({c: arch_fit(g).params for c, g in fits.items()}).round(5), ex9_1_fcst, sep="\n")

# %% [markdown]
# ## Listing 9.2 — GM and UTX: Kendall's tau and the copula parameters it implies
#
# ```r
# R <- returnseries(DJ.df[, c("GM", "UTX")], method = "discrete", trim = TRUE)
# par1 <- copula::fitCopula(claytonCopula(2), U, "itau")@estimate   # 2 tau / (1 - tau)
# par2 <- copula::fitCopula(gumbelCopula(2), U, "itau")@estimate    # 1 / (1 - tau)
# ```
#
# The pseudo-observations `edf()` are ranks, so Kendall's tau of the
# returns and of `U` is the same. `DJ.df`'s `DATE` column is stored an
# hour before midnight; the dates are only used to order the rows.

# %%
dj = read("DJ.df")[["GM", "UTX"]]
R = returnseries(dj).reset_index(drop=True)
kt = sp.ktau(R, "GM", "UTX")
tau = float(kt.statistic)          # tau-b (the result's `estimates` holds tau-a)
ex9_2_tau = scalars(N=len(R), tau_b=tau)
ex9_2_itau = scalars(clayton=2 * tau / (1 - tau), gumbel=1 / (1 - tau))
print(kt, ex9_2_itau, sep="\n")
