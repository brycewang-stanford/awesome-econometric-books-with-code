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
# # Chapter 4 — Cointegration
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# a spurious regression, the Engle–Granger two-step error-correction model,
# and Johansen's test and VECM on three simulated series, with the VECM
# rewritten as a VAR for forecasts, impulse responses and the FEVD
# (listings 4-1 to 4-4). Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(y1 ~ y2)`, `dwtest()` | `sp.regress`, `sp.estat(r, "dwatson")` | `regress y1 y2`, `estat dwatson` |
# | `lm(dy2 ~ error.lagged + dy1.1 + dy2.1)` | `sp.regress` | `regress D.y2 L.e LD.y1 LD.y2` |
# | `ca.jo(y, type="eigen", K=2)` | `sp.johansen(d, lags=1, trend="c")` | `vecrank y1 y2 y3, lags(2) max` |
# | `cajorls(vecm, r=2)` | `sp.vec(d, lags=1, rank=2)` | `vec y1 y2 y3, lags(2) rank(2)` |
# | `predict(vec2var(vecm, r=2))` | `.forecast(10)` | `fcast compute F_, step(10)` |
# | `irf(vec2var(...))`, `fevd(vec2var(...))` | `.irf(10)`, `.fevd(10)` | `irf table oirf`, `irf table fevd` |
#
# **The book's numbers.** R's random numbers cannot be reproduced in NumPy.
# The series here are NumPy draws (seeds 123456 and 12345, as in the book)
# from the book's data-generating processes, written to CSV files that the
# do-file reads: StatsPAI and Stata see the same series, the book another.
# `arima.sim` starts its AR(1) errors after a burn-in; here they start from
# zero.
#
# **Not covered.** Two diagnostic tests of listing 4-4 on the VAR form of
# the VECM: the multivariate ARCH-LM test (`arch.test`) and the
# portmanteau test (`serial.test`). StatsPAI 1.48.0 has both
# (`.arch_test()`, and `.portmanteau()` on a VAR), but Stata has no
# command for either to check them against. The `ca.jo` summary objects
# (`class`, `slotNames`) are R bookkeeping.
#
# Original code for this chapter: [`Rcode-4-1.R`](original/inst/book-ex/Rcode-4-1.R),
# [`Rcode-4-2.R`](original/inst/book-ex/Rcode-4-2.R),
# [`Rcode-4-3.R`](original/inst/book-ex/Rcode-4-3.R) and
# [`Rcode-4-4.R`](original/inst/book-ex/Rcode-4-4.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from urca_data import sim_path
from pffit import reg, scalars, table_scalars, vec_beta, vec_eq

# %% [markdown]
# ## 4.1 — Spurious regression (listing 4-1)
#
# Two independent random walks with drift; the regression of one on the
# other has a high R² and a Durbin–Watson statistic near zero.
#
# ```stata
# regress y1 y2
# estat dwatson
# ```

# %%
rng = np.random.default_rng(123456)
e1, e2 = rng.standard_normal(500), rng.standard_normal(500)
trd = np.arange(1, 501)
spur = pd.DataFrame({"y1": 0.8 * trd + np.cumsum(e1), "y2": 0.6 * trd + np.cumsum(e2)})
spur.to_csv(sim_path("ch04_spurious"), index=False, float_format="%.17g")
sr = sp.regress("y1 ~ y2", data=spur)
ex4_1_spurious = reg(sr, ["y2"])
dw = sp.estat(sr, "dwatson", print_results=False)
print(dw)
ex4_1_dw = scalars(dw=dw["statistic"] if isinstance(dw, dict) else float(dw), r2=sr.r2)
print(sr.summary())

# %% [markdown]
# ## 4.2 — The Engle–Granger two-step ECM (listing 4-2)
#
# ```stata
# regress y2 y1
# predict double e, residuals
# regress D.y2 L.e LD.y1 LD.y2
# ```

# %%
rng = np.random.default_rng(123456)
e1, e2 = rng.standard_normal(100), rng.standard_normal(100)
y1 = np.cumsum(e1)
eg = pd.DataFrame({"y1": y1, "y2": 0.6 * y1 + e2})
eg.to_csv(sim_path("ch04_ecm"), index=False, float_format="%.17g")
lr = sp.regress("y2 ~ y1", data=eg)
ex4_2_lr = reg(lr, ["y1"])
d = eg.assign(e=lr.residuals())
ecm = pd.DataFrame({"dy2": d.y2.diff(), "e_1": d.e.shift(1), "dy1_1": d.y1.diff().shift(1),
                    "dy2_1": d.y2.diff().shift(1)}).dropna()
er = sp.regress("dy2 ~ e_1 + dy1_1 + dy2_1", data=ecm)
ex4_2_ecm = reg(er, ["e_1", "dy1_1", "dy2_1"])
print(er.summary())

# %% [markdown]
# ## 4.3 — Johansen's test and the VECM (listing 4-3)
#
# y3 is a random walk; y1 = 0.8 y3 + u1 and y2 = −0.3 y3 + u2 with AR(1)
# errors u1 (φ = 0.75) and u2 (φ = 0.3): two cointegrating relations.
# `ca.jo`'s default is the maximum eigenvalue test with K = 2 lags in levels
# and an unrestricted constant (`ecdet="none"`); `cajorls` normalises β on
# the first r variables, as Stata does.
#
# ```stata
# vecrank y1 y2 y3, lags(2) max
# vec y1 y2 y3, lags(2) rank(2)
# ```

# %%
rng = np.random.default_rng(12345)
e = rng.normal(0, 0.5, (250, 3))
u1, u2 = np.zeros(250), np.zeros(250)
u1[0], u2[0] = e[0, 0], e[0, 1]
for t in range(1, 250):
    u1[t] = 0.75 * u1[t - 1] + e[t, 0]
    u2[t] = 0.3 * u2[t - 1] + e[t, 1]
y3 = np.cumsum(e[:, 2])
Y = ["y1", "y2", "y3"]
ymat = pd.DataFrame({"y1": 0.8 * y3 + u1, "y2": -0.3 * y3 + u2, "y3": y3})
ymat.to_csv(sim_path("ch04_jo"), index=False, float_format="%.17g")
tr = sp.johansen(ymat, Y, lags=1, trend="c", test="trace")
mx = sp.johansen(ymat, Y, lags=1, trend="c", test="maxeig")
ex4_3_cajo = scalars(**{f"trace{r}": s for r, s in enumerate(tr.test_stats)},
                     **{f"max{r}": s for r, s in enumerate(mx.test_stats)},
                     **{f"lambda{r + 1}": s for r, s in enumerate(tr.eigenvalues)})
print(mx.summary())

vm = sp.vec(ymat, Y, lags=1, rank=2)
ex4_3_beta = vec_beta(vm)
for x in Y:
    globals()[f"ex4_3_vec_{x}"] = vec_eq(vm, f"D_{x}")
print(vm.beta)
print(vm.summary())
ex4_3_ll = vm.log_likelihood

# %% [markdown]
# ## 4.4 — The VECM as a VAR: forecasts, impulse responses, FEVD (listing 4-4)
#
# `vec2var` turns the rank-2 VECM into a VAR(2) in levels; StatsPAI's VECM
# result forecasts and computes responses from that VAR form directly, as
# Stata does after `vec`. The defaults of `predict`, `irf` and `fevd` in
# `vars` are 10 steps, orthogonalised responses. Stata's `fcast` and `irf`
# after `vec` use the residual covariance with divisor T − d (d = 6 here,
# the coefficients of one equation); `sigma_df="unbiased"` asks StatsPAI
# for the same. Its default, the ML divisor T, gives standard errors and
# orthogonalised responses √(242/248) = 0.9878 times Stata's.
#
# ```stata
# fcast compute F_, step(10)
# irf create vec, set(ch04_irf) step(10)
# irf table oirf
# irf table fevd
# ```

# %%
fc = vm.forecast(10, sigma_df="unbiased")
H = [1, 2, 5, 10]
ex4_4_fcast = scalars(**{f"{x}_{h}": fc.loc[h, x] for x in Y for h in H})
ex4_4_fcast_se = scalars(**{f"{x}_{h}": fc.loc[h, f"{x}_se"] for x in Y for h in H})
print(fc.round(4))
oi = vm.irf(10, sigma_df="unbiased")["irf"]
ex4_4_oirf = scalars(**{f"{k.replace(' -> ', '_')}_{s}": oi[k][s] for k in oi for s in (0, 1, 2, 5, 10)})
fv = vm.fevd(10)
fv = fv[fv.period.isin(H)]
ex4_4_fevd = scalars(**{f"{r.shock}_{r.response}_{r.period}": r.fevd for r in fv.itertuples()})
print(fv.pivot_table(index="period", columns=["shock", "response"], values="fevd").round(4))

# %% [markdown]
# ## 4.4b — Residual normality of the VECM (listing 4-4)
#
# `normality.test(vec2var(vecm, r=2))`. Stata's `vecnorm` uses the
# residuals as they are; with the unrestricted constant of this model they
# have mean zero, so R's centring changes nothing.
#
# ```stata
# vecnorm, jbera skewness kurtosis
# ```

# %%
nt = vm.normality_test()
ex4_4_norm = table_scalars(nt, ["test", "equation"], ["chi2"])
print(nt)
