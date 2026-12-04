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
# # Chapter 5 — Autocorrelated disturbances
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# `ar1-1.do` (the spread between primary and secondary mortgage rates) and the
# three simulated models of `ar1-mdl1.do`, `ar1-mdl2.do` and `ar1-mdl3.do`.
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `estat dwatson` / `durbinalt` / `bgodfrey` | `sp.estat(fit, "dwatson")` / `"durbinalt"` / `"bgodfrey"` |
# | `newey y x, lag(1)` | `sp.regress(..., robust="newey", hac_lags=1)` |
# | `prais y x` / `corc y x` | `sp.prais(..., method="prais")` / `method="corc"` |
# | `nl (y = ...)` | `sp.nls("y ~ ...", data=d)` |
# | `nlcom` | `sp.nlcom` |
# | `ivregress liml y x (L.y = L.x)` | `sp.iv("y ~ x + (L_y ~ L_x)", data=d, method="liml", small=False)` |
# | `ivregress gmm ..., wmatrix(hac bartlett 1)` | `sp.gmm(moments, ..., vcov="hac", hac_bandwidth=2)` |
# | `runtest x` | no StatsPAI function (computed with NumPy) |
#
# **Simulations.** Stata's `set seed` draws cannot be reproduced in Python, so
# each simulated data set is drawn once with NumPy (fixed seed, the book's
# sample size and parameters) and written to `<cache>/sim/`; the do-file
# reads the same draws. The numbers therefore differ from the book's printed
# ones, but not between StatsPAI and Stata.
#
# Original code for this chapter: [`ar1-1.do`](original/ar1-1.do),
# [`ar1-mdl1.do`](original/ar1-mdl1.do), [`ar1-mdl2.do`](original/ar1-mdl2.do)
# and [`ar1-mdl3.do`](original/ar1-mdl3.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read_data, sim_path
from bkfit import Fit, nl, nlfit, pick, scalars
from scipy import stats


def lagged(d: pd.DataFrame, cols, k: int = 1, time: str = "t") -> pd.DataFrame:
    for c in cols:
        d[f"L{k}_{c}" if k > 1 else f"L_{c}"] = sp.lag(d, c, k, time=time)
    return d


def stat(r, name="statistic"):
    return scalars(chi2=r[name], p=r.get("pvalue", r.get("p_value", np.nan)))


def runtest(x) -> Fit:
    """Stata's runtest: runs above and below the median (ties with it dropped)."""
    x = np.asarray(x, float)
    med = np.median(x)
    s = x[x != med] > med
    n1, n0 = s.sum(), (~s).sum()
    n = n1 + n0
    runs = 1 + np.sum(s[1:] != s[:-1])
    mu = 2 * n1 * n0 / n + 1
    var = 2 * n1 * n0 * (2 * n1 * n0 - n) / (n ** 2 * (n - 1))
    z = (runs - mu) / np.sqrt(var)
    return scalars(runs=runs, n=n, z=z, p=2 * stats.norm.sf(abs(z)))


# %% [markdown]
# ## 5.1 — Mortgage rates (`ar1-1.do`)
#
# ```stata
# use monthly
# keep if fncc30!=. & pmms30!=.
# summarize pmms30 fncc30 D.pmms30 D.fncc30
# generate pssp30 = 100 * (pmms30 - fncc30)
# runtest pssp30
# regress pmms30 fncc30
# estat dwatson
# estat durbinalt
# estat bgodfrey
# newey pmms30 fncc30, lag(1)
# regress pmms30 L.pmms30 fncc30 L.fncc30
# estat durbinalt
# nl (pmms30 = ({b0}*(1-{rho})) + {rho}*L.pmms30 + {b1}*fncc30 - {b1}*{rho}*L.fncc30) in 2/l
# prais pmms30 fncc30
# ```

# %%
m = read_data("monthly")
m = m.dropna(subset=["fncc30", "pmms30"]).reset_index(drop=True)
m = m.rename(columns={"date": "t"})
m["pssp30"] = 100 * (m.pmms30.astype("float32").astype(float) - m.fncc30)
m["pssp30"] = m.pssp30.astype("float32").astype(float)        # generate stores a float
lagged(m, ["pmms30", "fncc30"])
m["D_pmms30"] = m.pmms30 - m.L_pmms30
m["D_fncc30"] = m.fncc30 - m.L_fncc30
s = m[["pmms30", "fncc30", "D_pmms30", "D_fncc30", "pssp30"]].agg(["count", "mean", "std"])
sec5_1_summ = scalars(**{f"{k}_{v}": s.loc[k, v] for v in s.columns for k in s.index})
sec5_1_runtest = runtest(m.pssp30)

sec5_1_ols = sp.regress("pmms30 ~ fncc30", data=m)
sec5_1_dw = sp.estat(sec5_1_ols, "dwatson", print_results=False)["statistic"]
sec5_1_durbinalt = stat(sp.estat(sec5_1_ols, "durbinalt", print_results=False))
sec5_1_bgodfrey = stat(sp.estat(sec5_1_ols, "bgodfrey", print_results=False))
sec5_1_newey = sp.regress("pmms30 ~ fncc30", data=m, robust="newey", hac_lags=1)
sec5_1_transform = sp.regress("pmms30 ~ L_pmms30 + fncc30 + L_fncc30", data=m)
sec5_1_transform_durbinalt = stat(sp.estat(sec5_1_transform, "durbinalt", print_results=False))
m2 = m.iloc[1:]
sec5_1_nl = nlfit(sp.nls("pmms30 ~ {b0}*(1-{rho}) + {rho}*L_pmms30 + {b1}*fncc30 - {b1}*{rho}*L_fncc30", data=m2))
sec5_1_prais = sp.prais("pmms30 ~ fncc30", data=m, time="t", method="prais")
print(sp.regtable(sec5_1_ols, sec5_1_newey, sec5_1_transform, sec5_1_prais))
print(sec5_1_nl.summary())

# %% [markdown]
# ## 5.2 — A regression with AR(1) errors (`ar1-mdl1.do`)
#
# $y_t = 5 + 3 x_t + \epsilon_t$, $\epsilon_t = 0.9\epsilon_{t-1} + \eta_t$,
# 120 observations.
#
# ```stata
# regress y x
# estat durbinalt
# newey y x, lag(1)
# estat durbinalt, force
# regress y L.y x L.x
# estat durbinalt
# nlcom _b[_cons]/(1-_b[L.y])
# nlcom (rho1: _b[L.y]) (rho2: -_b[L.x]/_b[x]), post
# test _b[rho1] = _b[rho2]
# nl (y = ({b0}*(1-{rho})) + {rho}*L.y + {b1}*x - {b1}*{rho}*L.x) in 2/l
# prais y x
# corc y x
# ```

# %%
def simulate(seed: int, kind: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 120
    eta, e0, x = rng.standard_normal(n), rng.standard_normal(), rng.standard_normal(n)
    eps, y = np.empty(n), np.empty(n)
    if kind == 1:                     # AR(1) errors, a static regression
        eps[0] = e0 * np.sqrt(1 / 0.19)
        for t in range(1, n):
            eps[t] = eta[t] + 0.9 * eps[t - 1]
        y = 5 + 3 * x + eps
    else:                             # a lagged dependent variable; kind 3 adds AR(1) errors
        eps[0] = eta[0]
        for t in range(1, n):
            eps[t] = eta[t] + (0.9 * eps[t - 1] if kind == 3 else 0.0)
        y[0] = (5 + 3 * x[0]) / 0.1 + eps[0]
        for t in range(1, n):
            y[t] = 5 + 0.9 * y[t - 1] + 3 * x[t] + eps[t]
    d = pd.DataFrame({"t": np.arange(1, n + 1, dtype=float), "eta": eta, "epsilon": eps, "x": x, "y": y})
    d.to_csv(sim_path(f"ar1_mdl{kind}"), index=False, float_format="%.17g")
    return lagged(lagged(d, ["y", "x"]), ["y"], 2)


d1 = simulate(762, 1)
sec5_2_ols = sp.regress("y ~ x", data=d1)
sec5_2_ols_durbinalt = stat(sp.estat(sec5_2_ols, "durbinalt", print_results=False))
sec5_2_newey = sp.regress("y ~ x", data=d1, robust="newey", hac_lags=1)
sec5_2_newey_durbinalt = stat(sp.estat(sec5_2_newey, "durbinalt", print_results=False))
sec5_2_transform = sp.regress("y ~ L_y + x + L_x", data=d1)
sec5_2_transform_durbinalt = stat(sp.estat(sec5_2_transform, "durbinalt", print_results=False))
sec5_2_nlcom_b0 = nl(sp.nlcom(sec5_2_transform, "_b[Intercept]/(1-_b[L_y])"))
sec5_2_nlcom_rho = nl(sp.nlcom(sec5_2_transform, "_b[L_y]"), sp.nlcom(sec5_2_transform, "-_b[L_x]/_b[x]"))
diff = sp.nlcom(sec5_2_transform, "_b[L_y] + _b[L_x]/_b[x]")
sec5_2_test_rho = (diff["estimate"] / diff["se"]) ** 2
sec5_2_nl = nlfit(sp.nls("y ~ {b0}*(1-{rho}) + {rho}*L_y + {b1}*x - {b1}*{rho}*L_x", data=d1.iloc[1:]))
sec5_2_prais = sp.prais("y ~ x", data=d1, time="t", method="prais")
# Stata's old `corc` command names the constant `_inter`.
corc = sp.prais("y ~ x", data=d1, time="t", method="corc")
sec5_2_corc = pick(corc, ["x", "Intercept"], {"Intercept": "_inter"})
print(sp.regtable(sec5_2_ols, sec5_2_newey, sec5_2_transform, sec5_2_prais, corc))
print(sec5_2_nl.summary())

# %% [markdown]
# ## 5.3 — A lagged dependent variable (`ar1-mdl2.do`)
#
# $y_t = 5 + 0.9 y_{t-1} + 3 x_t + \eta_t$.
#
# ```stata
# regress y L.y x
# estat durbinalt
# newey y L.y x, lag(1)
# estat durbinalt, force
# regress y L.y L2.y x L.x
# estat durbinalt
# nl (y = ({b0}*(1-{rho})) + ({rho}+{alpha})*L.y - {rho}*{alpha}*L2.y + {b1}*x - {b1}*{rho}*L.x) in 3/l
# ```

# %%
d2 = simulate(63, 2)
sec5_3_ols = sp.regress("y ~ L_y + x", data=d2)
sec5_3_ols_durbinalt = stat(sp.estat(sec5_3_ols, "durbinalt", print_results=False))
sec5_3_newey = sp.regress("y ~ L_y + x", data=d2, robust="newey", hac_lags=1)
sec5_3_newey_durbinalt = stat(sp.estat(sec5_3_newey, "durbinalt", print_results=False))
sec5_3_transform = sp.regress("y ~ L_y + L2_y + x + L_x", data=d2)
sec5_3_transform_durbinalt = stat(sp.estat(sec5_3_transform, "durbinalt", print_results=False))
sec5_3_nl = nlfit(sp.nls("y ~ {b0}*(1-{rho}) + ({rho}+{alpha})*L_y - {rho}*{alpha}*L2_y + {b1}*x - {b1}*{rho}*L_x",
                   data=d2.iloc[2:]))
print(sp.regtable(sec5_3_ols, sec5_3_newey, sec5_3_transform))
print(sec5_3_nl.summary())

# %% [markdown]
# ## 5.4 — A lagged dependent variable and AR(1) errors (`ar1-mdl3.do`)
#
# ```stata
# regress y L.y x
# estat durbinalt
# newey y L.y x, lag(1)
# estat durbinalt, force
# regress L(0/2).y L(0/1).x
# estat durbinalt
# nl (y = ({rho}+{alpha})*L.y - {rho}*{alpha}*L2.y + (1-{rho})*{b0} + {b1}*x - {rho}*{b1}*L.x) in 3/l
# ivregress liml y x (L.y = L.x)
# ivregress gmm y x (L.y = L.x), wmatrix(hac bartlett 1)
# ```
#
# `ivregress gmm` with a HAC weight matrix has no counterpart in `sp.iv`
# (its `wmatrix=` takes `robust`, `unadjusted` and `cluster`); the generic
# `sp.gmm` with the linear IV moments and `vcov="hac"` is used instead.
# `sp.gmm`'s `hac_bandwidth` is the Bartlett bandwidth, lags + 1: Stata's
# `hac bartlett 1` (one lag) is `hac_bandwidth=2`.

# %%
d3 = simulate(51, 3)
sec5_4_ols = sp.regress("y ~ L_y + x", data=d3)
sec5_4_ols_durbinalt = stat(sp.estat(sec5_4_ols, "durbinalt", print_results=False))
sec5_4_newey = sp.regress("y ~ L_y + x", data=d3, robust="newey", hac_lags=1)
sec5_4_newey_durbinalt = stat(sp.estat(sec5_4_newey, "durbinalt", print_results=False))
sec5_4_transform = sp.regress("y ~ L_y + L2_y + x + L_x", data=d3)
sec5_4_transform_durbinalt = stat(sp.estat(sec5_4_transform, "durbinalt", print_results=False))
sec5_4_nl = nlfit(sp.nls("y ~ ({rho}+{alpha})*L_y - {rho}*{alpha}*L2_y + (1-{rho})*{b0} + {b1}*x - {rho}*{b1}*L_x",
                   data=d3.iloc[2:]))
iv3 = d3.iloc[1:].reset_index(drop=True)
# `ivregress liml` has large-sample standard errors (divisor N): `small=False`.
# `sp.liml` itself has no `small` option in StatsPAI 1.47.0.
liml = sp.iv("y ~ x + (L_y ~ L_x)", data=iv3, method="liml", small=False)
sec5_4_liml = pick(liml, ["L_y", "x", "Intercept"])   # Stata lists the endogenous regressor first
print(sp.regtable(sec5_4_ols, sec5_4_newey, sec5_4_transform, liml))
print(sec5_4_nl.summary())

# %%
Y = iv3.y.to_numpy()
X = np.column_stack([iv3.L_y, iv3.x, np.ones(len(iv3))])
Z = np.column_stack([iv3.x, iv3.L_x, np.ones(len(iv3))])


def iv_moments(theta, data=None):
    return Z * (Y - X @ theta)[:, None]


b2sls = np.linalg.solve(X.T @ Z @ np.linalg.solve(Z.T @ Z, Z.T @ X), X.T @ Z @ np.linalg.solve(Z.T @ Z, Z.T @ Y))
sec5_4_gmm_hac = sp.gmm(iv_moments, b2sls, method="twostep", vcov="hac", hac_bandwidth=2,
                        param_names=["L_y", "x", "_cons"], small=False)
print(sec5_4_gmm_hac.summary())
