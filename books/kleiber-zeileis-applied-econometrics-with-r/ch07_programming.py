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
# # Chapter 7 — Programming Your Own Analysis
#
# Kleiber and Zeileis, *Applied Econometrics with R* (2008), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). R code:
# `demo("Ch-Programming", package = "AER")`; Stata reference:
# [`stata/ch07.do`](stata/ch07.do).
#
# A Monte Carlo study of two autocorrelation tests, a case-resampling
# bootstrap of a regression, and maximum likelihood for a production
# function written by hand.
#
# The simulated series and the bootstrap resamples are drawn here, with
# fixed seeds, and written to the data cache, where `stata/ch07.do` reads the
# same draws. R's own draws (`set.seed(123)` with R's generator) cannot be
# reproduced in Python, so the numbers differ from the book's by simulation
# noise; StatsPAI and Stata see identical data.
#
# Original code for this chapter:
# [`Ch-Programming.R`](original/demo/Ch-Programming.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import optimize, stats
from kz_data import CACHE, load
from kzfit import Fit, scalars

# %% [markdown]
# ## 7.1 Simulations
#
# The data-generating process of the book: a trend model
# $y_t = 0.25 - 0.75\,t + u_t$ or a dynamic model
# $y_t = 0.25 - 0.75\,y_{t-1} + u_t$, with AR(1) errors
# $u_t = \varrho\,u_{t-1} + \varepsilon_t$ (R: `filter(..., method =
# "recursive")`, which starts from $u_0 = 0$).

# %%
def dgp(rng, nobs=15, model="trend", corr=0.0, coef=(0.25, -0.75), sd=1.0):
    eps = rng.normal(scale=sd, size=nobs)
    err = np.empty(nobs)
    prev = 0.0
    for t in range(nobs):
        prev = eps[t] + corr * prev
        err[t] = prev
    if model == "trend":
        x = np.arange(1, nobs + 1, dtype=float)
        y = coef[0] + coef[1] * x + err
    else:
        y = np.empty(nobs)
        y[0] = coef[0] + err[0]
        for t in range(1, nobs):
            y[t] = coef[0] + coef[1] * y[t - 1] + err[t]
        x = np.r_[0.0, y[:-1]]
    return pd.DataFrame({"y": y, "x": x})


# %% [markdown]
# The grid of the book, `expand.grid(corr, nobs, model)` (correlation
# varying fastest), with 100 replications per cell. All draws are kept, one
# row per observation, and written to the cache for the Stata run.

# %%
CORR = [0, 0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99]
NOBS = [15, 30, 50]
MODELS = ["trend", "dynamic"]
NREP = 100

rng = np.random.default_rng(123)
cells, frames = [], []
for model in MODELS:
    for nobs in NOBS:
        for corr in CORR:
            cell = len(cells) + 1
            cells.append((cell, model, nobs, corr))
            for rep in range(1, NREP + 1):
                d = dgp(rng, nobs=nobs, model=model, corr=corr)
                d.insert(0, "t", np.arange(1, nobs + 1))
                d.insert(0, "rep", rep)
                d.insert(0, "cell", cell)
                frames.append(d)
sim = pd.concat(frames, ignore_index=True)
CACHE.mkdir(parents=True, exist_ok=True)
sim.to_csv(CACHE / "ch07_power_draws.csv", index=False, float_format="%.17g")
print(sim.shape)

# %% [markdown]
# For each replication: OLS of `y` on `x`, the Durbin–Watson statistic and
# the Breusch–Godfrey LM test of order 1 (R: `dwtest()`, `bgtest()`;
# `sp.estat(..., "dwatson")`, `sp.estat(..., "bgodfrey")`). R's `dwtest()`
# also gives an exact p-value (Pan's algorithm); StatsPAI and Stata report
# only the statistic, so the power of the DW test is not reproduced, only
# its average statistic.

# %%
rows = []
for (cell, rep), d in sim.groupby(["cell", "rep"], sort=True):
    fit = sp.regress("y ~ x", data=d)
    dw = sp.estat(fit, "dwatson", print_results=False)
    bg = sp.estat(fit, "bgodfrey", lags=1, print_results=False)
    rows.append((cell, rep, dw["statistic"], bg["statistic"], bg["pvalue"]))
mc = pd.DataFrame(rows, columns=["cell", "rep", "dw", "bg", "bg_p"])

grid = pd.DataFrame(cells, columns=["cell", "model", "nobs", "corr"]).set_index("cell")
by = mc.groupby("cell")
grid["bg_power"] = by["bg_p"].apply(lambda p: np.mean(p < 0.05))
grid["bg_mean"] = by["bg"].mean()
grid["dw_mean"] = by["dw"].mean()
print(grid.pivot_table(index=["model", "nobs"], columns="corr", values="bg_power"))

# %%
def cell_name(c):
    model, nobs, corr = grid.loc[c, ["model", "nobs", "corr"]]
    return f"{model[0]}{nobs}_r{round(100 * corr):03d}"


sec7_1_bg_power = scalars(**{cell_name(c): grid.loc[c, "bg_power"] for c in grid.index})
sec7_1_bg_mean = scalars(**{cell_name(c): grid.loc[c, "bg_mean"] for c in grid.index})
sec7_1_dw_mean = scalars(**{cell_name(c): grid.loc[c, "dw_mean"] for c in grid.index})

# %%
fig, axes = plt.subplots(2, 3, figsize=(10, 6), sharey=True)
for i, model in enumerate(MODELS):
    for j, nobs in enumerate(NOBS):
        g = grid[(grid["model"] == model) & (grid["nobs"] == nobs)]
        axes[i, j].plot(g["corr"], g["bg_power"], "o-", label="bgtest")
        axes[i, j].set_title(f"{model}, n = {nobs}")
        axes[i, j].set_xlabel("corr")
axes[0, 0].set_ylabel("power")
axes[1, 0].set_ylabel("power")
axes[0, 0].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 7.2 Bootstrapping a linear regression
#
# The journals regression of Chapter 3 and a case-resampling bootstrap
# with 999 replications (R: `boot(journals, refit, R = 999)`;
# `sp.bootstrap()`, Stata's `bootstrap _b: regress`).

# %%
journals = load("Journals")[["subs", "price"]].copy()
journals["citeprice"] = load("Journals")["price"] / load("Journals")["citations"]
journals = journals.reset_index(drop=True)
jour_lm = sp.regress("np.log(subs) ~ np.log(citeprice)", data=journals)
print(jour_lm.summary())

# %% [markdown]
# `sp.bootstrap` resamples rows with
# `np.random.RandomState(seed).choice(n, n)`, one call per replication. The
# same draws are written to the cache as frequency counts (one column per
# replication) so that Stata refits on identical resamples.

# %%
R, SEED = 999, 123
jour_boot = sp.bootstrap(journals, lambda d: sp.regress("np.log(subs) ~ np.log(citeprice)", data=d),
                         n_boot=R, seed=SEED)
print(jour_boot.summary())

draw = np.random.RandomState(SEED)
n = len(journals)
counts = np.zeros((n, R), dtype=int)
for b in range(R):
    counts[:, b] = np.bincount(draw.choice(n, size=n, replace=True), minlength=n)
pd.DataFrame(counts, columns=[f"c{b + 1}" for b in range(R)]).to_csv(
    CACHE / "ch07_boot_counts.csv", index_label="obs")

# the replicates of sp.bootstrap are these resamples
reps = jour_boot.model_info["boot_distribution"]
X = np.column_stack([np.ones(n), np.log(journals["citeprice"])])
yv = np.log(journals["subs"].to_numpy())
w = counts[:, 0]
check = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * yv))
assert np.allclose(reps.iloc[0].to_numpy(), check)

# %% [markdown]
# R's `boot` printout: the original estimate, the bias (mean of the
# replicates minus the estimate) and the bootstrap standard error.

# %%
t0 = jour_lm.params.to_numpy()
bias = jour_boot.model_info["bias"].to_numpy()
se = jour_boot.std_errors.to_numpy()
print(pd.DataFrame({"original": t0, "bias": bias, "std. error": se}, index=jour_lm.params.index))
sec7_2_boot = scalars(bias_cons=bias[0], bias_slope=bias[1], se_cons=se[0], se_slope=se[1])

# %% [markdown]
# The basic bootstrap interval of the slope (R: `boot.ci(..., type =
# "basic")`): $2\hat\theta - \theta^*_{((R+1)(1-\alpha/2))}$ to
# $2\hat\theta - \theta^*_{((R+1)\alpha/2)}$; with $R = 999$ the order
# statistics are the 25th and the 975th exactly. Next to it, the usual
# $t$ interval (R: `confint(jour_lm, parm = 2)`).

# %%
srt = np.sort(reps.iloc[:, 1].to_numpy())
lo, hi = srt[int((R + 1) * 0.025) - 1], srt[int((R + 1) * 0.975) - 1]
basic = (2 * t0[1] - hi, 2 * t0[1] - lo)
tq = stats.t.ppf(0.975, jour_lm.df_resid if hasattr(jour_lm, "df_resid") else n - 2)
tci = (t0[1] - tq * jour_lm.std_errors.iloc[1], t0[1] + tq * jour_lm.std_errors.iloc[1])
print("basic:", basic, " t:", tci)
sec7_2_boot_ci = scalars(basic_lo=basic[0], basic_hi=basic[1], t_lo=tci[0], t_hi=tci[1])

# %% [markdown]
# ## 7.3 Maximizing a likelihood
#
# The generalized production function of Zellner and Revankar (1969) for
# the US transportation equipment industry (`Equipment`, per-firm values):
#
# $$\log y + \theta y = \beta_1 + \beta_2 \log k + \beta_3 \log l + \varepsilon,
# \qquad \varepsilon \sim N(0, \sigma^2),$$
#
# whose log likelihood carries the Jacobian $\log(1 + \theta y) - \log y$.
# StatsPAI has no general-purpose maximum likelihood routine (R's `optim()`,
# Stata's `ml`), so the likelihood is maximized with SciPy, started from
# StatsPAI's OLS fit as in the book.

# %%
eq = load("Equipment")
Y = (eq["valueadded"] / eq["firms"]).to_numpy()
K = (eq["capital"] / eq["firms"]).to_numpy()
L = (eq["labor"] / eq["firms"]).to_numpy()


def nlogL(par):
    b, theta, sigma2 = par[:3], par[3], par[4]
    if sigma2 <= 0 or np.any(1 + theta * Y <= 0):
        return np.inf
    rhs = b[0] + b[1] * np.log(K) + b[2] * np.log(L)
    lhs = np.log(Y) + theta * Y
    return -np.sum(np.log(1 + theta * Y) - np.log(Y)
                   + stats.norm.logpdf(lhs, loc=rhs, scale=np.sqrt(sigma2)))


eqd = pd.DataFrame({"Y": Y, "K": K, "L": L})
fm0 = sp.regress("np.log(Y) ~ np.log(K) + np.log(L)", data=eqd)
par0 = np.r_[fm0.params.to_numpy(), 0.0, np.mean(fm0.residuals() ** 2)]
print("start:", par0)

# %% [markdown]
# R uses Nelder–Mead, which stops early; a quasi-Newton search started from
# the Nelder–Mead point reaches the maximum. Standard errors come from the
# inverse of the numerical Hessian, as R's `optim(..., hessian = TRUE)`.

# %%
nm = optimize.minimize(nlogL, par0, method="Nelder-Mead", options={"maxiter": 5000, "xatol": 1e-10,
                                                                   "fatol": 1e-12})
opt = optimize.minimize(nlogL, nm.x, method="BFGS", options={"gtol": 1e-10})


def hessian(f, x, h=1e-4):
    k = len(x)
    H = np.empty((k, k))
    step = h * np.maximum(np.abs(x), 1e-2)
    for i in range(k):
        for j in range(k):
            ei, ej = np.eye(k)[i] * step[i], np.eye(k)[j] * step[j]
            H[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * step[i] * step[j])
    return H


H = hessian(nlogL, opt.x)
ml_se = np.sqrt(np.diag(np.linalg.inv(H)))
names = ["beta1", "beta2", "beta3", "theta", "sigma2"]
print(pd.DataFrame({"estimate": opt.x, "se": ml_se}, index=names))
print("log-likelihood:", -opt.fun)
sec7_3_zr = Fit(pd.Series(opt.x, index=names), pd.Series(ml_se, index=names), nobs=len(Y))
sec7_3_zr_ll = -opt.fun
