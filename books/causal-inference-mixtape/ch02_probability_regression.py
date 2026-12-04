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
# # Chapter 2 — Probability and Regression Review
#
# Scott Cunningham, *Causal Inference: The Mixtape* (Yale University Press, 2021),
# Chapter 2, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each section shows the book's Stata code it replaces. The do-file
# [`stata/ch02.do`](stata/ch02.do) runs the book's code, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the book's repository (`read_data` mirrors the book's R helper).
#
# Original code for this chapter: [`cluster.do`](original/Do/cluster.do),
# [`cluster1.do`](original/Do/cluster1.do),
# [`cluster2.do`](original/Do/cluster2.do),
# [`cluster3.do`](original/Do/cluster3.do),
# [`cluster4.do`](original/Do/cluster4.do),
# [`cluster4b.do`](original/Do/cluster4b.do), [`ols.do`](original/Do/ols.do),
# [`ols2.do`](original/Do/ols2.do), [`ols3.do`](original/Do/ols3.do),
# [`reganat.do`](original/Do/reganat.do) and [`yule.do`](original/Do/yule.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from mixtape_data import read_data

# %% [markdown]
# ## 2.1 — Yule (1899): pauperism and out-relief
#
# Stata (`yule.do`):
# ```stata
# use https://github.com/scunning1975/mixtape/raw/master/yule.dta, clear
# regress paup outrelief old pop
# ```

# %%
yule = read_data("yule.dta")
ex2_1_yule = sp.regress("paup ~ outrelief + old + pop", data=yule)
print(ex2_1_yule.summary())

# %% [markdown]
# A one-point rise in the out-relief ratio goes with a 0.75-point rise in
# pauperism. Yule read this as causal; the chapter uses it to show why a
# regression coefficient is not a causal effect without an identifying
# assumption.
#
# ## 2.2 — OLS mechanics on simulated data (illustration, no parity)
#
# Stata (`ols.do`): `set seed 1`, `set obs 10000`, `y = 5.5*x + 12*u`,
# `reg y x`. Stata's and NumPy's random number generators differ, so the
# numbers differ from the book's; the algebra they illustrate does not.

# %%
rng = np.random.default_rng(1)
sim = pd.DataFrame({"x": rng.normal(size=10_000), "u": rng.normal(size=10_000)})
sim["y"] = 5.5 * sim["x"] + 12 * sim["u"]
ols_sim = sp.regress("y ~ x", data=sim)
yhat, uhat = ols_sim.fitted_values(), ols_sim.residuals()
print(ols_sim.params.round(4).to_dict())
print(f"mean residual: {uhat.mean():.2e}   corr(x, residual): {np.corrcoef(sim['x'], uhat)[0, 1]:.2e}")

# %% [markdown]
# ### Algebraic properties of OLS (`ols2.do`)
#
# Ten draws of $y = 3 + 2x + u$. The residuals sum to zero, the fitted values
# sum to the sum of $y$, and the residuals are orthogonal to $x$, whatever
# the draw. The true errors $u$ have none of these properties.
#
# Stata: `set obs 10`, `gen x = 9*rnormal()`, `gen u = 36*rnormal()`,
# `gen y = 3 + 2*x + u`, `reg y x`, `predict yhat`, `predict residuals, residual`,
# then `collapse (sum) x u y yhat residuals`

# %%
rng = np.random.default_rng(1234)
ten = pd.DataFrame({"x": 9 * rng.normal(size=10), "u": 36 * rng.normal(size=10)})
ten["y"] = 3 + 2 * ten["x"] + ten["u"]
ols_ten = sp.regress("y ~ x", data=ten)
ten["yhat"] = ols_ten.fitted_values()
ten["residuals"] = ols_ten.residuals()
print(ten.round(3))
print(ten[["x", "u", "y", "yhat", "residuals"]].sum().round(6).to_frame("sum").T)
print(f"sum of x * residuals: {(ten['x'] * ten['residuals']).sum():.2e}")

# %% [markdown]
# ### The sampling distribution of the OLS slope (`ols3.do`)
#
# Repeat the experiment 1,000 times with 10,000 observations each. The slope
# estimates centre on the true value 2.
#
# Stata: `simulate beta=_b[x], reps(1000): ols`, then `su` and `hist beta`

# %%
rng = np.random.default_rng(1)
betas = np.empty(1000)
for r in range(betas.size):
    draw = pd.DataFrame({"x": 9 * rng.normal(size=10_000)})
    draw["y"] = 3 + 2 * draw["x"] + 36 * rng.normal(size=10_000)
    betas[r] = sp.regress("y ~ x", data=draw).params["x"]
print(pd.Series(betas, name="beta").describe().round(4))
plt.hist(betas, bins=30, color="lightgray", edgecolor="black")
plt.axvline(2, color="red")
plt.xlabel("OLS estimate of the slope (true value 2)")
plt.show()

# %% [markdown]
# ## 2.3 — Regression anatomy (Frisch–Waugh–Lovell)
#
# Stata (`reganat.do`):
# ```stata
# sysuse auto.dta, replace
# regress price length
# regress price length weight headroom mpg
# reganat price length weight headroom mpg, dis(length) biline
# ```
# `reganat` draws the bivariate and the multivariate slope of `length`. The
# multivariate slope equals the slope of `price` on the part of `length` that
# the other regressors do not explain.

# %%
auto = read_data("auto.dta")
ex2_3_short = sp.regress("price ~ length", data=auto)
ex2_3_long = sp.regress("price ~ length + weight + headroom + mpg", data=auto)

aux = sp.regress("length ~ weight + headroom + mpg", data=auto)
auto["length_tilde"] = aux.residuals()
ex2_3_anatomy = sp.regress("price ~ length_tilde", data=auto)

print(sp.regtable(ex2_3_short, ex2_3_long, ex2_3_anatomy,
                  model_labels=["Bivariate", "Multivariate", "Anatomy"]))
print(f"slope of length, multivariate : {ex2_3_long.params['length']:.4f}")
print(f"slope on residualised length  : {ex2_3_anatomy.params['length_tilde']:.4f}")

# %% [markdown]
# ## 2.4 — Cluster-robust standard errors (`cluster1.do`–`cluster4b.do`; illustration, no parity)
#
# Three Monte Carlo experiments with 1,000 replications each; the true slope
# is zero, so a 95% confidence interval should miss it 5% of the time.
#
# 1. `cluster1.do`: 100 independent observations, usual OLS standard errors.
# 2. `cluster2.do`, `cluster3.do`: 50 clusters of 20 in which both $x$ and the
#    error share a cluster component ($\rho = 0.5$); usual OLS standard errors.
# 3. `cluster4.do`: the same clustered data with `regress y x, cl(cluster_ID)`.
#
# As in Stata, the interval is $\hat\beta \pm t_{0.975, df}\,\widehat{se}$ with
# $df = n - 2$ for OLS and $G - 1$ for clustered standard errors.
#
# A trap in the book's code: after `restore`, the lines
# `replace beta_1_l = beta_1 - cv*_se[x]` have no ``in `i'``, so each pass
# rewrites every row with the current replication's standard error, and all
# 1,000 intervals end up using the last replication's. Below, each
# replication keeps its own standard error.

# %%
def simulate(n_sims, clustered, cluster_se, seed):
    rng = np.random.default_rng(seed)
    rho, beta0 = 0.5, 0.4
    rows = []
    for _ in range(n_sims):
        if clustered:
            g = np.repeat(np.arange(50), 20)
            x = rng.normal(size=50)[g] + rng.normal(size=1000)
            e = rng.normal(0, np.sqrt(rho), size=50)[g] + rng.normal(0, np.sqrt(1 - rho), size=1000)
        else:
            g = np.arange(100)
            x = rng.normal(size=100)
            e = rng.normal(0, np.sqrt(1 - rho), size=100)
        df = pd.DataFrame({"y": beta0 + 0 * x + e, "x": x, "g": g})
        fit = sp.regress("y ~ x", data=df, cluster="g" if cluster_se else None)
        dof = (df["g"].nunique() - 1) if cluster_se else (len(df) - 2)
        b, se = fit.params["x"], fit.std_errors["x"]
        cv = stats.t.ppf(0.975, dof)
        rows.append((b, b - cv * se, b + cv * se))
    out = pd.DataFrame(rows, columns=["beta_1", "lower", "upper"])
    out["missed"] = (out["lower"] > 0) | (out["upper"] < 0)
    return out


experiments = {
    "independent data, OLS SE": simulate(1000, clustered=False, cluster_se=False, seed=20140),
    "clustered data, OLS SE": simulate(1000, clustered=True, cluster_se=False, seed=20140),
    "clustered data, cluster-robust SE": simulate(1000, clustered=True, cluster_se=True, seed=20140),
}
print(pd.DataFrame({k: {"sd of beta_1": v["beta_1"].std(), "share of CIs missing 0": v["missed"].mean()}
                    for k, v in experiments.items()}).T.round(3))

# %%
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharex=True)
for ax, (title, res) in zip(axes, experiments.items()):
    res = res.sort_values("beta_1").reset_index(drop=True)
    for missed, color in [(False, "steelblue"), (True, "pink")]:
        sub = res[res["missed"] == missed]
        ax.hlines(sub.index, sub["lower"], sub["upper"], color=color, lw=0.6)
    ax.plot(res["beta_1"], res.index, color="black", lw=0.8)
    ax.axvline(0, ls="--", color="black")
    ax.set_title(f"{title}\n{res['missed'].mean():.1%} miss")
    ax.set_xlabel("95% CI of the slope")
axes[0].set_ylabel("Simulation (sorted)")
plt.tight_layout()
plt.show()

# %% [markdown]
# With clustered data the usual standard errors are far too small and many
# more than 5% of the intervals miss the true slope; clustering the standard
# errors restores the nominal coverage.
