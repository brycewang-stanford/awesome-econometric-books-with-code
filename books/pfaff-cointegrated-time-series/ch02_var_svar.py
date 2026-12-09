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
# # Chapter 2 — Multivariate analysis of stationary time series
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# a simulated VAR(2) — lag selection, estimation, roots, residual normality,
# Granger causality, forecasts, impulse responses and the forecast error
# variance decomposition — and two simulated structural VARs, an A-model and
# a B-model (listings 2-1 to 2-11). Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R (`vars`) | StatsPAI | Stata |
# |---|---|---|
# | `VARselect(y, lag.max=3, type="const")` | `sp.varsoc(d, maxlag=3)` | `varsoc y1 y2, maxlag(3)` |
# | `VAR(y, p=2, type="const")` | `sp.var(d, lags=2)` | `var y1 y2, lags(1/2)` |
# | `roots(var)` | `.stability()` | `varstable` |
# | `normality.test(var)` | `.normality_test()` | `varnorm, jbera skewness kurtosis` |
# | `stability(var, type="OLS-CUSUM")` | `sp.cusum_test(d, y, X, method="ols")` per equation | `estat sbcusum, ols` after `regress` |
# | `causality(var, cause="y2")$Granger` | `.granger_test("y1", "y2")`, `.granger_table()` | `test [y1]L.y2 [y1]L2.y2` after `var, small`; `vargranger` |
# | `predict(var, n.ahead=25)` | `.forecast(25, param_uncertainty=True)` | `fcast compute F_, step(25)` |
# | `irf(var, ortho=FALSE)`, `irf(var, cumulative=TRUE)` | `sp.irf(fit, 10, ...)` | `irf table irf`, `irf table coirf` |
# | `fevd(var, n.ahead=10)` | `.fevd(10)` | `irf table fevd` |
# | `SVAR(var, Amat=A)` | `sp.svar(fit, A=A, B=I)` | `svar y1 y2, lags(1/2) noconstant aeq(A) beq(I)` |
# | `SVAR(var, Bmat=B)` | `sp.svar(fit, A=I, B=B)` | `svar y1 y2, lags(1/2) noconstant aeq(I) beq(B)` |
# | `irf(svar.A)`, `fevd(svar.B)` | `.irf(10)`, `.fevd(5)` | `irf table sirf`, `irf table sfevd` |
#
# **The book's numbers.** The book simulates with `dse1` and R's random
# numbers, which NumPy cannot reproduce. The three data sets here are drawn
# by NumPy (seed 123456) from the book's lag polynomials, written to CSV
# files and read by the do-file: StatsPAI and Stata see the same series, but
# neither sees the book's, so only the methods — not the printed numbers —
# can be compared with the book.
#
# **Conventions.** R's `causality()` reports an F test with
# K·(T − Kp − 1) denominator degrees of freedom; StatsPAI's
# `.granger_test()` uses the single-equation T − Kp − 1, which is what
# Stata's `test` gives after `var, small`. The Wald χ² of `.granger_table()`
# is Stata's `vargranger`. Forecast standard errors include parameter
# uncertainty, as Stata's `fcast compute` does (`vars::predict` leaves it
# out).
#
# **Not covered.** The multivariate portmanteau and Breusch–Godfrey tests
# (`serial.test`), the multivariate ARCH-LM test (`arch.test`), the
# fluctuation stability test (`stability(type="fluctuation")`), the test for
# instantaneous causality (`causality()$Instant`) and the fan charts.
# StatsPAI 1.48.0 has the portmanteau, ARCH-LM, fluctuation and
# instantaneous-causality tests (`VARResult.portmanteau`, `.arch_test`,
# `.fluctuation_test`, `.instant_causality`), but Stata has no built-in
# command for any of them to check against. R's `SVAR(estmethod="scoring")` and `"direct"` are two
# optimisers for the same likelihood, which StatsPAI and Stata maximise
# their own way.
#
# Original code for this chapter: [`Rcode-2-1.R`](original/inst/book-ex/Rcode-2-1.R)
# to [`Rcode-2-11.R`](original/inst/book-ex/Rcode-2-11.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from urca_data import sim_path
from pffit import Fit, scalars, table_scalars, var_eq

nan = np.nan
Y = ["y1", "y2"]

# %% [markdown]
# ## 2.1 — Simulating and fitting a VAR(2) (listing 2-1)
#
# `dse1` writes the model as A(L) y_t = B e_t + c with A(L) = I + A₁L + A₂L²:
# y_t = c − A₁ y_{t−1} − A₂ y_{t−2} + B e_t. The draws start from zero and
# the first 100 values are dropped.

# %%
A1 = np.array([[-0.5, -0.2], [0.2, 0.5]])
A2 = np.array([[0.3, 0.7], [0.1, -0.3]])


def simulate(A0, B, c, n=500, burn=100, seed=123456):
    rng = np.random.default_rng(seed)
    e = rng.standard_normal((n + burn, 2))
    A0i = np.linalg.inv(A0)
    y = np.zeros((n + burn, 2))
    for t in range(2, n + burn):
        y[t] = A0i @ (c - A1 @ y[t - 1] - A2 @ y[t - 2] + B @ e[t])
    out = pd.DataFrame(y[burn:], columns=Y)
    return out


vardat = simulate(np.eye(2), np.eye(2), np.array([5.0, 10.0]))
vardat.to_csv(sim_path("ch02_var2"), index=False, float_format="%.17g")
print(vardat.describe().round(3))

# %% [markdown]
# ```stata
# varsoc y1 y2, maxlag(3)
# var y1 y2, lags(1/2)
# varstable
# ```

# %%
soc = sp.varsoc(vardat, Y, maxlag=3)
ex2_1_varselect = scalars(**{f"{c}_{lag}": soc.loc[lag, c] for lag in soc.index
                             for c in ["LL", "LR", "FPE", "AIC", "HQIC", "SBIC"] if not (lag == 0 and c == "LR")})
print(soc.round(4))
v = sp.var(vardat, Y, lags=2)
for x in Y:
    globals()[f"ex2_1_var2_{x}"] = var_eq(v, x)
print(v.summary())
st = v.stability()
ex2_1_roots = scalars(**{f"mod{i + 1}": m for i, m in enumerate(st.modulus)})
print(st)

# %% [markdown]
# ## 2.2 — Residual normality (listing 2-2)
#
# ```stata
# varnorm, jbera skewness kurtosis
# ```

# %%
nt = v.normality_test()
ex2_2_norm = table_scalars(nt, ["test", "equation"], ["chi2"])
print(nt)

# %% [markdown]
# ## 2.2b — OLS-CUSUM stability (listing 2-3)
#
# `stability(var, type="OLS-CUSUM")` runs `strucchange::efp` on each
# equation of the VAR: the scaled partial sums of the full-sample OLS
# residuals, whose supremum is compared with a Brownian bridge.
#
# ```stata
# regress y1 L(1/2).y1 L(1/2).y2
# estat sbcusum, ols
# ```

# %%
lagged = vardat.assign(**{f"{x}_l{l}": vardat[x].shift(l) for x in Y for l in (1, 2)}).dropna()
LX = [f"{x}_l{l}" for x in Y for l in (1, 2)]
for x in Y:
    cu = sp.cusum_test(lagged, x, LX, method="ols")
    globals()[f"ex2_3_cusum_{x}"] = scalars(stat=cu["statistic"], N=cu["n_obs"])
    print(x, {k: cu[k] for k in ("statistic", "p_value", "critical_value")})

# %% [markdown]
# ## 2.3 — Granger causality (listing 2-4)
#
# ```stata
# var y1 y2, lags(1/2) small
# test [y1]L.y2 [y1]L2.y2
# vargranger
# ```

# %%
g = v.granger_test("y1", "y2")
ex2_4_granger_F = scalars(F=g["F_stat"], p=g["p_value"], df2=g["df2"])
gt = v.granger_table()
ex2_4_granger = table_scalars(gt, ["equation", "excluded"], ["chi2", "p"])
print(g)
print(gt)

# %% [markdown]
# ## 2.4 — Forecasts (listing 2-5)
#
# ```stata
# fcast compute F_, step(25)
# ```

# %%
fc = v.forecast(25, param_uncertainty=True)
H = [1, 2, 5, 10, 25]
ex2_5_fcast = scalars(**{f"{e}_{h}": fc.loc[h, e] for e in Y for h in H})
ex2_5_fcast_se = scalars(**{f"{e}_{h}": fc.loc[h, f"{e}_se"] for e in Y for h in H})
print(fc.head(10).round(4))

# %% [markdown]
# ## 2.5 — Impulse responses and FEVD (listings 2-6, 2-7)
#
# The forecast error impulse response of y2 to y1 and the cumulated
# orthogonalised response of y1 to y2, ten steps.
#
# ```stata
# irf create var2, set(ch02_irf) step(10)
# irf table irf, impulse(y1) response(y2)
# irf table coirf, impulse(y2) response(y1)
# irf table fevd
# ```

# %%
r1 = sp.irf(v, 10, impulse="y1", response="y2", orthogonal=False)["irf"]["y1 -> y2"]
r2 = sp.irf(v, 10, impulse="y2", response="y1", orthogonal=True, cumulative=True)["irf"]["y2 -> y1"]
ex2_6_irf = scalars(**{f"s{s}": r1[s] for s in range(11)})
ex2_6_coirf = scalars(**{f"s{s}": r2[s] for s in range(11)})
print(pd.DataFrame({"irf y1->y2": r1, "coirf y2->y1": r2}).round(4))
fv = v.fevd(10)
fv = fv[fv.period.isin([1, 2, 5, 10])]
ex2_7_fevd = scalars(**{f"{r.shock}_{r.response}_{r.period}": r.fevd for r in fv.itertuples()})
print(fv.pivot_table(index="period", columns=["shock", "response"], values="fevd").round(4))

# %% [markdown]
# ## 2.6 — SVAR: the A-model (listings 2-8, 2-10)
#
# The data come from A₀ y_t = −A₁ y_{t−1} − A₂ y_{t−2} + e_t with
# A₀ = [[1, −0.7], [0.8, 1]]. The VAR(2) has no constant; A has ones on
# the diagonal and free off-diagonal elements, B = I. With three distinct
# elements of Σ and two free parameters the model is over-identified by one.
#
# This likelihood has two maxima close together (ll −1174.890 and
# −1174.972, with the off-diagonal elements roughly swapped) and a poor
# third one: Stata's default start stops at ll −1677.79. The do-file
# therefore starts `svar` from a 4 × 4 grid of off-diagonal values and keeps
# the best fit, which is the one StatsPAI finds.
#
# ```stata
# var y1 y2, lags(1/2) noconstant
# matrix A = (1,.\.,1)
# matrix B = I(2)
# svar y1 y2, lags(1/2) noconstant aeq(A) beq(B)
# irf create svarA, set(ch02_irf) step(10)
# irf table sirf, impulse(y1) response(y2)
# ```

# %%
def svar_fit(r) -> Fit:
    t = r.table.copy()
    ij = t.index.str.extract(r"(\w)\[(\d),(\d)\]").to_numpy()
    t["name"] = [f"{m.lower()}_{i}_{j}" for m, i, j in ij]
    t["key"] = [("abc".index(m.lower()), int(j), int(i)) for m, i, j in ij]
    t = t.sort_values("key")
    return Fit(pd.Series(t.estimate.to_numpy(), index=t.name), pd.Series(t.se.to_numpy(), index=t.name),
               nobs=int(r.n_obs))


svardatA = simulate(np.array([[1, -0.7], [0.8, 1]]), np.eye(2), np.zeros(2))
svardatA.to_csv(sim_path("ch02_svarA"), index=False, float_format="%.17g")
vA = sp.var(svardatA, Y, lags=2, trend="n")
svA = sp.svar(vA, A=[[1, nan], [nan, 1]], B=np.eye(2))
ex2_8_svarA = svar_fit(svA)
ex2_8_svarA_lr = scalars(ll=svA.log_likelihood, chi2=svA.overid["statistic"], p=svA.overid["pvalue"])
print(svA.summary())
ir = svA.irf(10)
ir = ir[(ir.shock == "shock1") & (ir.response == "y2")]
ex2_10_sirf = scalars(**{f"s{r.period}": r.irf for r in ir.itertuples()})
print(ir.round(4))

# %% [markdown]
# ## 2.7 — SVAR: the B-model (listings 2-9, 2-11)
#
# The data come from y_t = −A₁ y_{t−1} − A₂ y_{t−2} + B e_t with
# B = [[1, 0], [−0.8, 1]]. B has ones on the diagonal and a free [2,1]
# element, A = I: over-identified by two.
#
# ```stata
# matrix B = (1,0\.,1)
# matrix A = I(2)
# svar y1 y2, lags(1/2) noconstant aeq(A) beq(B)
# irf create svarB, set(ch02_irf) step(5)
# irf table sfevd
# ```

# %%
svardatB = simulate(np.eye(2), np.array([[1, 0], [-0.8, 1]]), np.zeros(2))
svardatB.to_csv(sim_path("ch02_svarB"), index=False, float_format="%.17g")
vB = sp.var(svardatB, Y, lags=2, trend="n")
svB = sp.svar(vB, A=np.eye(2), B=[[1, 0], [nan, 1]])
ex2_9_svarB = svar_fit(svB)
ex2_9_svarB_lr = scalars(ll=svB.log_likelihood, chi2=svB.overid["statistic"], p=svB.overid["pvalue"])
print(svB.summary())
fb = svB.fevd(5)
fb = fb[fb.period >= 1]
ex2_11_sfevd = scalars(**{f"{r.shock}_{r.response}_{r.period}": r.fevd for r in fb.itertuples()})
print(fb.pivot_table(index="period", columns=["shock", "response"], values="fevd").round(4))
