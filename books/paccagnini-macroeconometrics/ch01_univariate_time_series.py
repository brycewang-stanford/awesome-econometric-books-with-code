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
# # Chapter 1 — Univariate time series: ARIMA, cointegration, GARCH
#
# Paccagnini, *Macroeconometrics* (De Gruyter, 2026), Chapter 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): the three
# empirical examples of the author's companion code
# (`example1_arima.py`, `example2_cointegration.py`, `example3_garch.py`).
# The series are the author's simulated data, `ex1_data.csv` to
# `ex3_data.csv`, published with the code; the spurious regression of
# Example 2 is drawn here with the author's own seed search. Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | Book (Python) | StatsPAI | Stata |
# |---|---|---|
# | `adfuller(y, autolag='AIC')` | `sp.unitroot(y, lags="aic")` | `dfuller y, lags(k)` |
# | `kpss(y, nlags='auto')` | `sp.unitroot(y, test="kpss", lags=k)` | `kpss y, maxlag(k) notrend` |
# | `ARIMA(y, order).fit()` | `sp.arima(y, order)` | `arima y, arima(p,0,q)` |
# | `acorr_ljungbox` | `sp.ljungbox` | `wntestq` |
# | `OLS` | `sp.regress` | `regress` |
# | `durbin_watson` | `sp.estat(fit, "dwatson")` | `estat dwatson` |
# | `het_arch(x, nlags)` | `sp.regress` of $x^2$ on its lags, $nR^2$ | the same regression |
# | `arch_model(..., vol='Garch')` | `sp.garch(y, model="garch")` | `arch y, arch(1) garch(1)` |
# | GJR, EGARCH | `model="gjr"`, `"egarch"` | `tarch(1)`, `earch(1) egarch(1)` |
#
# **How the numbers compare with the book's.** The book's GARCH models come
# from the `arch` package, which starts the variance recursion from a
# back-cast and reports robust standard errors; Stata starts it from the
# mean squared residual and reports OPG standard errors, as `sp.garch(...,
# presample="stata", vce="opg")` does here. The estimates are therefore
# close to the book's but not identical. Everything else follows the book's
# code.
#
# Original code for this chapter: [`Chapter1/`](original/Chapter1/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import ex, sim_path
from pafit import Fit, scalars, ols_fit, arima_fit, jb

pd.set_option("display.width", 160)


def adf(x, lags="aic"):
    """adfuller(x, autolag='AIC'): statsmodels searches up to
    ceil(12 (n/100)^(1/4)) lags; sp.unitroot's default is the floor."""
    x = np.asarray(x, float)
    n = len(x)
    maxlag = min(int(np.ceil(12 * (n / 100) ** 0.25)), n // 2 - 2)
    return sp.unitroot(x, test="adf", trend="c", lags=lags, max_lags=maxlag)


def lb(resid, lags, model_df=0) -> Fit:
    t = sp.ljungbox(np.asarray(resid, float), lags=list(lags), model_df=model_df)
    out = {}
    for k, r in t.iterrows():
        out[f"q{int(k)}"] = r["statistic"]
        out[f"p{int(k)}"] = r["p_value"]
    return scalars(**out)


def archlm(x, k) -> Fit:
    """The book's het_arch: x² on a constant and k of its lags, LM = n R²."""
    d = pd.DataFrame({"x2": np.asarray(x, float) ** 2})
    for j in range(1, k + 1):
        d[f"l{j}"] = d.x2.shift(j)
    r = sp.regress("x2 ~ " + " + ".join(f"l{j}" for j in range(1, k + 1)), data=d.dropna())
    n = int(r.nobs)
    return scalars(lm=n * r.diagnostics["R-squared"], n=n)


# %% [markdown]
# ## Example 1 — Box–Jenkins: an ARMA for GDP growth (`example1_arima.py`)
#
# ```stata
# dfuller y, lags(1)              // the lag AIC picks, as adfuller(autolag='AIC')
# kpss y, maxlag(4) notrend       // the lag of kpss(nlags='auto')
# arima y, arima(1,0,0) ... arima(2,0,2)
# estat ic
# predict e, residuals
# wntestq e, lags(5) ...
# ```

# %%
y = ex(1).y.to_numpy()
u = adf(y)
ex1_1_adf = scalars(stat=u.statistic, lags=u.lags, n=u.n_obs)
k = sp.unitroot(y, test="kpss", trend="c", lags=4)
ex1_1_kpss = scalars(stat=k.statistic)
print(u.summary() if hasattr(u, "summary") else u)

orders = [(1, 0, 0), (2, 0, 0), (1, 0, 1), (2, 0, 1), (2, 0, 2)]
fits = {}
for o in orders:
    r = sp.arima(y, order=o)
    tag = f"{o[0]}{o[2]}"
    fits[o] = r
    globals()[f"ex1_2_arma{tag}"] = arima_fit(r)
    globals()[f"ex1_2_ic{tag}"] = scalars(ll=r.log_likelihood, aic=r.aic, bic=r.bic)
table = pd.DataFrame({"AIC": [fits[o].aic for o in orders], "BIC": [fits[o].bic for o in orders]},
                     index=[f"ARIMA{o}" for o in orders])
print(table.round(2))
best = min(orders, key=lambda o: fits[o].bic)
print("best by BIC:", best)

# %% [markdown]
# Diagnostic checks of the model with the smallest BIC: Ljung–Box tests of
# the residuals (degrees of freedom reduced by $p + q$, as the book does)
# and the moments of the residuals.

# %%
res = np.asarray(fits[best].residuals, float)
ex1_3_lb = lb(res, [5, 10, 15, 20], model_df=best[0] + best[2])
m = jb(res)
ex1_3_resid = scalars(mean=res.mean(), sd=res.std(ddof=1), skew=m["skew"], kurt=m["kurt"], jb=m["jb"])
print(ex1_3_lb, ex1_3_resid, sep="\n")

# %% [markdown]
# ## Example 2 — Spurious regression and an error-correction model (`example2_cointegration.py`)
#
# The book searches seeds 0, 1, 2, ... for two independent random walks
# whose regression has $R^2 \ge 0.85$; the draws of the seed it finds are
# written to the data cache, and Stata reads them.
#
# ```stata
# regress y x
# estat dwatson
# predict u, residuals
# dfuller u, lags(k)
# ```

# %%
def find_high_r2_seed(n=200, target_r2=0.85, max_seeds=2000):
    best_seed, best_r2 = 0, 0.0
    for seed in range(max_seeds):
        rng = np.random.RandomState(seed)
        a, b = np.cumsum(rng.normal(0, 1, n)), np.cumsum(rng.normal(0, 1, n))
        r2 = np.corrcoef(a, b)[0, 1] ** 2
        if r2 > best_r2:
            best_seed, best_r2 = seed, r2
            if best_r2 >= target_r2:
                break
    return best_seed, best_r2


seed, _ = find_high_r2_seed()
rng = np.random.RandomState(seed)
eps1, eps2 = rng.normal(0, 1, 200), rng.normal(0, 1, 200)
spur = pd.DataFrame({"y": np.cumsum(eps1), "x": np.cumsum(eps2)})
spur.to_csv(sim_path("ch01_spurious"), index=False, float_format="%.17g")
print("seed", seed)

s = sp.regress("y ~ x", data=spur)
ex1_4_spurious = ols_fit(s)
ex1_4_spurious_fit = scalars(r2=s.diagnostics["R-squared"], dw=sp.estat(s, "dwatson", print_results=False)["statistic"])
us = adf(np.asarray(s.data_info["residuals"], float))
ex1_4_spurious_adf = scalars(stat=us.statistic, lags=us.lags, n=us.n_obs)
print(s.summary())

# %% [markdown]
# The cointegrated pair: consumption $c_t = 15 + 0.85\,y_t + z_t$ with an
# AR(1) error $z_t$. ADF tests in levels and differences, the
# Engle–Granger regression, the ADF test of its residuals, and the
# error-correction model
# $\Delta c_t = \gamma + \alpha z_{t-1} + \delta \Delta y_t + \varepsilon_t$.
#
# ```stata
# dfuller income, lags(k)  ...  dfuller D.consumption, lags(k)
# regress consumption income
# predict z, residuals
# regress D.consumption L.z D.income
# ```

# %%
d2 = ex(2)
for name, x in [("income", d2.income), ("cons", d2.consumption),
                ("dincome", d2.income.diff().dropna()), ("dcons", d2.consumption.diff().dropna())]:
    r = adf(x)
    globals()[f"ex1_5_adf_{name}"] = scalars(stat=r.statistic, lags=r.lags, n=r.n_obs)
cr = sp.regress("consumption ~ income", data=d2)
ex1_5_coint = ols_fit(cr)
z = d2.consumption.to_numpy() - (cr.params["Intercept"] + cr.params["income"] * d2.income.to_numpy())
rz = adf(z)
ex1_5_adf_resid = scalars(stat=rz.statistic, lags=rz.lags, n=rz.n_obs)
ex1_5_dw = sp.estat(cr, "dwatson", print_results=False)["statistic"]

ecm = pd.DataFrame({"dc": np.diff(d2.consumption), "ec_lag": z[:-1], "dy": np.diff(d2.income)})
e = sp.regress("dc ~ ec_lag + dy", data=ecm)
ex1_5_ecm = ols_fit(e)
ex1_5_half_life = np.log(0.5) / np.log(1 + e.params["ec_lag"])
print(e.summary())
print(f"half-life of a deviation: {ex1_5_half_life:.2f} quarters")

# %% [markdown]
# ## Example 3 — GARCH volatility (`example3_garch.py`)
#
# ```stata
# summarize returns, detail
# regress r2 L(1/k).r2                 // het_arch, k = 1, 5, 10
# arch returns, arch(1) garch(1) vce(opg)
# arch returns, arch(1) tarch(1) garch(1) vce(opg)
# arch returns, earch(1) egarch(1) vce(opg)
# ```

# %%
r3 = ex(3).returns.to_numpy()
m = jb(r3)
ex1_6_summ = scalars(mean=r3.mean(), sd=r3.std(ddof=1), skew=m["skew"], kurt=m["kurt"])
for k in (1, 5, 10):
    globals()[f"ex1_6_archlm{k}"] = archlm(r3, k)


def garch_fit(g) -> Fit:
    """sp.garch estimates in the order of Stata's arch: mean, then the variance
    equation (ARCH, threshold, GARCH terms), the variance constant last."""
    p, s = g.params, g.std_errors
    keys = ["mu"] + [k for k in p.index if k.startswith(("alpha[", "theta["))] \
        + [k for k in p.index if k.startswith("gamma[")] + [k for k in p.index if k.startswith("beta[")] + ["omega"]
    names = [k.replace("[", "").replace("]", "") for k in keys]
    names = ["m" + n if n in ("mu",) else n for n in names]
    names = [{"alpha1": "a1", "beta1": "b1", "gamma1": "g1", "theta1": "t1", "omega": "w"}.get(n, n) for n in names]
    return Fit(pd.Series(p[keys].to_numpy(), index=names), pd.Series(s[keys].to_numpy(), index=names), nobs=int(g.n))


models = {}
for m_ in ("garch", "gjr", "egarch"):
    g = sp.garch(r3, p=1, q=1, model=m_, vce="opg")
    models[m_] = g
    globals()[f"ex1_7_{m_}"] = garch_fit(g)
    globals()[f"ex1_7_{m_}_ic"] = scalars(ll=g.log_likelihood, aic=g.aic, bic=g.bic)
print(pd.DataFrame({m_: [g.log_likelihood, g.aic, g.bic] for m_, g in models.items()},
                   index=["log L", "AIC", "BIC"]).round(3))
print("GARCH persistence alpha + beta:", round(models["garch"].persistence, 4))

# %% [markdown]
# Stata's `tarch()` term multiplies the squared shock when it is
# *positive*; `sp.garch(model="gjr")` writes it on negative shocks, as the
# book does. The do-file therefore exports $\alpha = \text{arch} +
# \text{tarch}$ and $\gamma = -\text{tarch}$ (with `lincom` standard
# errors), the parameters of the book's model.
#
# Diagnostics of the GARCH(1,1): moments of the standardised residuals,
# ARCH LM tests of them and Ljung–Box tests of their squares.

# %%
z3 = np.asarray(models["garch"].std_residuals, float)
m = jb(z3)
ex1_8_std = scalars(mean=z3.mean(), sd=z3.std(ddof=1), skew=m["skew"], kurt=m["kurt"])
ex1_8_archlm5 = archlm(z3, 5)
ex1_8_archlm10 = archlm(z3, 10)
ex1_8_lb2 = lb(z3 ** 2, [10, 20])
print(ex1_8_lb2)
