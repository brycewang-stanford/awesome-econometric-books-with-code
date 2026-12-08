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
# # Chapter 19 — Cointegration
#
# Hamilton, *Time Series Analysis* (1994), Chapter 19: purchasing power
# parity between Italy and the U.S. (pp. 582–586) and the consumption–income
# relation (pp. 600–612), as RcompHam94's `p582.R` computes them, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch19.do`](stata/ch19.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `dynlm(y ~ L(y) + tt + L(d(y),1:k) + 1)`, `Dickey.Fuller`, `Wald.F.Test` | `sp.regress`, `dickey_fuller` (book helper), `sp.test` | `regress y L.y tt L(1/k)D.y`, `test` |
# | `Phillips.Perron(...)` with `Newey.West(u, q)` | `sp.unitroot(x, test="pp", trend="c"/"n", lags=q)` | `pperron x, lags(q)` / `pperron u, noconstant lags(q)` |
# | `ar(x, order.max=13, method="ols", aic=FALSE)`, `arima.sim` for the impulse response | `sp.var(d, ["rer"], lags=13)`, `sp.irf(..., orthogonal=False)` | `var rer, lags(1/13)`, `irf table irf` |
# | `lm(p ~ 1 + ner + pstar)` | `sp.regress("p ~ ner + pstar", d)` | `regress p ner pstar` |
# | `dynlm(c ~ 1 + y + L(d(y),-4:4))` (dynamic OLS) | `sp.regress` with the leads and lags of Δy | `regress c y F4D.y ... L4D.y` |
#
# **The book's numbers.** The PPP data run 1973:1–1989:10 (202 months),
# each series in 100 × log relative to January 1973; the consumption data
# 1947Q1–1989Q3 (171 quarters), 100 × log. The Dickey–Fuller regressions
# of `do.DF` use 12 (PPP) or 6 (consumption) lagged differences and a time
# trend that starts at 1 in the first month of the window, as the book's.
# The Phillips–Perron statistic of the cointegrating residuals is compared
# with Engle–Granger critical values in the book, not with Dickey–Fuller
# ones: only the statistic is compared here.
#
# **Not covered.** Plots (Figures 19.2–19.6).
#
# Original code for this chapter:
# [`p582.R`](original/RcompHam94/demo/p582.R), explained in
# [`p582.H`](original/RcompHam94/doc/p582.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import scalars, vector, window, lag, dickey_fuller, coefs

s = window(read("ppp"), 1973.0, 1989 + 9 / 12)
first = s.iloc[0]
ppp = pd.DataFrame({
    "pstar": 100 * np.log(s.PC6IT / first.PC6IT).to_numpy(),
    "p": 100 * np.log(s.PZUNEW / first.PZUNEW).to_numpy(),
    "ner": -100 * np.log(s.EXRITL / first.EXRITL).to_numpy(),
})
ppp["rer"] = ppp.p - ppp.ner - ppp.pstar


def do_df(series, k):
    """RcompHam94's ``do.DF``: the Dickey-Fuller regression with a trend and
    k lagged differences, Hamilton's DF statistics and the F test of
    (rho, delta) = (1, 0)."""
    d = pd.DataFrame({"y": np.asarray(series, float)})
    d["tt"] = np.arange(1, len(d) + 1)
    d["L_y"] = lag(d.y)
    dy = d.y.diff()
    for j in range(1, k + 1):
        d[f"LD{j}"] = lag(dy, j)
    zeta = [f"LD{j}" for j in range(1, k + 1)]
    fit = sp.regress("y ~ L_y + tt + " + " + ".join(zeta), d)
    return fit, dickey_fuller(fit, "L_y", zeta), sp.test(fit, ["L_y = 1", "tt = 0"])


# %% [markdown]
# ## Unit-root tests of the prices, the exchange rate and the real exchange rate (pp. 582–585)
#
# ```r
# for (series.name in c("p", "pstar", "ner", "rer")) do.DF(series=ppp.data[,series.name], lag=12)
# ```
#
# Stata: `regress x L.x tt L(1/12)D.x`; `test (L.x = 1) (tt = 0)`

# %%
ex19_582_df_p, ex19_582_df_p_stat, ex19_582_df_p_F = do_df(ppp.p, 12)
ex19_582_df_pstar, ex19_582_df_pstar_stat, ex19_582_df_pstar_F = do_df(ppp.pstar, 12)
ex19_582_df_ner, ex19_582_df_ner_stat, ex19_582_df_ner_F = do_df(ppp.ner, 12)
ex19_582_df_rer, ex19_582_df_rer_stat, ex19_582_df_rer_F = do_df(ppp.rer, 12)
for v in ("p", "pstar", "ner", "rer"):
    print(v, globals()[f"ex19_582_df_{v}_stat"].params.round(3).to_dict(),
          round(globals()[f"ex19_582_df_{v}_F"]["statistic"], 3))

# %% [markdown]
# ## Phillips–Perron test of the real exchange rate, q = 12
#
# ```r
# pp.lms <- summary(dynlm(z ~ L(z) + 1, ...)); Phillips.Perron(..., Newey.West(u, 12))
# ```
#
# Stata: `pperron rer, lags(12)`

# %%
pp = sp.unitroot(ppp.rer.to_numpy(), test="pp", trend="c", lags=12)
ex19_582_pp_rer = scalars(Z_rho=pp.z_rho, Z_t=pp.statistic)
print(ex19_582_pp_rer)

# %% [markdown]
# ## AR(13) for the real exchange rate and its impulse response (Figure 19.4)
#
# ```r
# ar.results <- ar(ppp.data$rer, aic=FALSE, order.max=13, method="ols", demean=TRUE)
# irf <- arima.sim(list(order=c(13,0,0), ar=ar.results$ar), n=72, innov=<unit impulse>, ...)
# ```
#
# `ar.ols` with `demean=TRUE` fits the same slopes as an OLS regression with
# a constant. The impulse response is the moving-average representation
# ψ_0, ψ_1, …, ψ_58 (the 59 periods plotted). Stata: `var rer, lags(1/13)`;
# `irf create`, `irf table irf`.

# %%
ar13 = sp.var(ppp, ["rer"], lags=13)
ex19_582_ar13 = coefs(ar13, rename={"rer:_cons": "_cons"}, nobs=ar13.n_obs)
psi = sp.irf(ar13, periods=58, orthogonal=False)["irf"]["rer -> rer"]
ex19_582_irf = vector("psi", psi, start=0)
print(ex19_582_ar13)
print(np.round(psi[:13], 4))

# %% [markdown]
# ## Cointegrating regression and the Phillips–Perron test of its residuals
#
# ```r
# poh.cointegration.lm <- lm(p ~ 1 + ner + pstar, ppp.data)
# poh.residual.lms <- summary(dynlm(u ~ 0 + L(u), ...)); Phillips.Perron(..., Newey.West(u, 12))
# ```
#
# Stata: `regress p ner pstar`; `predict u, residuals`; `pperron u, noconstant lags(12)`

# %%
ex19_582_coint = sp.regress("p ~ ner + pstar", ppp)
u = ex19_582_coint.residuals()
ppu = sp.unitroot(np.asarray(u), test="pp", trend="n", lags=12)
ex19_582_coint_pp = scalars(Z_rho=ppu.z_rho, Z_t=ppu.statistic)
print(ex19_582_coint.params, ex19_582_coint_pp, sep="\n")

# %% [markdown]
# ## Consumption and income: unit-root tests, Engle–Granger regression (pp. 600–612)
#
# ```r
# coninc.data <- window(cbind(c=100*log(GC82), y=100*log(GYD82)), start=c(1947,1), end=c(1989,3))
# for (series.name in c("y", "c")) do.DF(series, lag=6)
# poh.cointegration.lm <- lm(c ~ 1 + y, coninc.data)   # then Phillips.Perron on u, q = 6
# ```
#
# Stata: `regress x L.x tt L(1/6)D.x`; `regress c y`; `pperron u, noconstant lags(6)`

# %%
ci = window(read("coninc"), 1947.0, 1989.5)
cy = pd.DataFrame({"c": 100 * np.log(ci.GC82.to_numpy()), "y": 100 * np.log(ci.GYD82.to_numpy())})
cy["tt"] = np.arange(1, len(cy) + 1)
ex19_582_df_y, ex19_582_df_y_stat, ex19_582_df_y_F = do_df(cy.y, 6)
ex19_582_df_c, ex19_582_df_c_stat, ex19_582_df_c_F = do_df(cy.c, 6)
ex19_582_cy = sp.regress("c ~ y", cy)
ppc = sp.unitroot(np.asarray(ex19_582_cy.residuals()), test="pp", trend="n", lags=6)
ex19_582_cy_pp = scalars(Z_rho=ppc.z_rho, Z_t=ppc.statistic)
print(ex19_582_df_y_stat, ex19_582_df_c_stat, ex19_582_cy.params, ex19_582_cy_pp, sep="\n")

# %% [markdown]
# ## Dynamic OLS with four leads and lags of Δy, and the corrected t statistic (pp. 608–612)
#
# ```r
# no.trend.lm <- dynlm(c ~ 1 + y + L(d(y),-4:4), coninc.data)
# trend.lm    <- dynlm(c ~ 1 + y + tt + L(d(y),-4:4), coninc.data)
# # AR(2) of the residuals: lambda.11 = sigma1 / (1 - sum(phi)); t.a = t.rho * s / lambda.11
# ```
#
# Stata: `regress c y F4D.y F3D.y F2D.y FD.y D.y LD.y L2D.y L3D.y L4D.y` (and with `tt`);
# `regress u L.u L2.u, noconstant` on the residuals.

# %%
dy = cy.y.diff()
leads = []
for j in range(-4, 5):
    name = f"dy_f{-j}" if j < 0 else (f"dy_l{j}" if j > 0 else "dy")
    cy[name] = lag(dy, j)
    leads.append(name)


def dols(formula):
    fit = sp.regress(formula, cy)
    T, s = fit.nobs, float(np.sqrt(np.sum(np.asarray(fit.residuals()) ** 2) / fit.df_resid))
    t_rho = (fit.params["y"] - 1) / fit.std_errors["y"]
    e = pd.DataFrame({"u": np.asarray(fit.residuals(), float)})
    e["u1"], e["u2"] = lag(e.u, 1), lag(e.u, 2)
    ar2 = sp.regress("u ~ 0 + u1 + u2", e)
    sigma1_sq = float(np.mean(np.asarray(ar2.residuals()) ** 2))
    lambda11 = np.sqrt(sigma1_sq) / (1 - ar2.params.sum())
    return fit, ar2, scalars(T=T, s=s, t_rho=t_rho, sigma1_sq=sigma1_sq, lambda11=lambda11,
                             t_a=t_rho * s / lambda11)


ex19_582_dols, ex19_582_dols_ar2, ex19_582_dols_t = dols("c ~ y + " + " + ".join(leads))
ex19_582_dols_tt, ex19_582_dols_tt_ar2, ex19_582_dols_tt_t = dols("c ~ y + tt + " + " + ".join(leads))
print(ex19_582_dols.params[["Intercept", "y"]], ex19_582_dols_t, sep="\n")
print(ex19_582_dols_tt.params[["Intercept", "y", "tt"]], ex19_582_dols_tt_t, sep="\n")
