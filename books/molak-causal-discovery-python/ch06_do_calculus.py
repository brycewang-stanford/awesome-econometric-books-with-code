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
# # Chapter 6 — Nodes, edges and statistical (in)dependence
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 6,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | Book (Python) | StatsPAI | Stata |
# |---|---|---|
# | `np.mean(t)` | `sp.sumstats(df, ["t"], output="numeric")` | `summarize t` |
# | `LinearRegression().fit(X, y)` | `sp.regress("y ~ x", data=df)` | `regress y x` |
# | front-door: `lr_zx.coef_[0] * lr_yxz.coef_[1]` | product of two `sp.regress` coefficients | two `regress` |
# | IV: `lr_yz.coef_[0] / lr_xz.coef_[0]` | `sp.ivreg("y ~ (x ~ z)", data=df)` | `ivregress 2sls y (x = z), small` |
#
# **Seed.** The GPS–memory SCM (c19–c20) and the instrumental SCM (c30–c31)
# are instantiated without a seed, so the book's draws cannot be reproduced.
# This port sets `np.random.seed(45)` before each; `scipy.stats` `rvs()`
# draws from NumPy's global generator, so the data are reproducible. The
# estimates are close to the book's (naive −0.325, experimental −0.421,
# IV 0.796) but not equal. The commute mean (22.56) is exact.
#
# **Not covered.** The graphs (graphviz), the plots, and the DoWhy
# `CausalModel` import in c27 (DoWhy is only imported there; the estimation is
# Chapter 7).
#
# Original code for this chapter:
# [`Chapter_06.ipynb`](original/Chapter_06.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy import stats
import statspai as sp
from cdfit import scalars, write_sim

# %% [markdown]
# ## Example 6.1 — the commute example (c8–c9)
#
# Stata: `summarize t`.

# %%
t = pd.DataFrame({"t": [22.1, 23.7, 25.2, 20.0, 21.8]})
write_sim("ch06_commute", t)
ex6_1 = scalars(mean=sp.sumstats(t, ["t"], output="numeric").loc["t", "Mean"])
print(ex6_1)

# %% [markdown]
# ## The GPS–memory SCM (c19–c20)
#
# GPS use X, hippocampus volume Z, spatial memory Y, and an unobserved
# confounder U of X and Y. The true effect of X on Y is 0.7 × (−0.6) = −0.42.

# %%
class GPSMemorySCM:
    def __init__(self, random_seed=None):
        self.random_seed = random_seed
        self.u_x = stats.truncnorm(0, np.inf, scale=5)
        self.u_y = stats.norm(scale=2)
        self.u_z = stats.norm(scale=2)
        self.u = stats.truncnorm(0, np.inf, scale=4)

    def sample(self, sample_size=100, treatment_value=None):
        if self.random_seed:
            np.random.seed(self.random_seed)
        u_x = self.u_x.rvs(sample_size)
        u_y = self.u_y.rvs(sample_size)
        u_z = self.u_z.rvs(sample_size)
        u = self.u.rvs(sample_size)
        if treatment_value:
            gps = np.array([treatment_value] * sample_size)
        else:
            gps = u_x + 0.7 * u
        hippocampus = -0.6 * gps + 0.25 * u_z
        memory = 0.7 * hippocampus + 0.25 * u
        return gps, hippocampus, memory

    def intervene(self, treatment_value, sample_size=100):
        return self.sample(treatment_value=treatment_value, sample_size=sample_size)


np.random.seed(45)
scm = GPSMemorySCM()
gps_obs, hippocampus_obs, memory_obs = scm.sample(600)
treatments, experiment_results = [], []
for treatment in np.arange(1, 21):
    gps_hours, hippocampus, memory = scm.intervene(treatment_value=treatment, sample_size=30)
    experiment_results.append(memory)
    treatments.append(gps_hours)

obs = write_sim("ch06_gps_obs", pd.DataFrame(
    {"gps": gps_obs, "hippocampus": hippocampus_obs, "memory": memory_obs}))
expt = write_sim("ch06_gps_exp", pd.DataFrame(
    {"gps": np.array(treatments, dtype=float).flatten(),
     "memory": np.array(experiment_results).flatten()}))

# %% [markdown]
# ## Example 6.2 — naive regression on observational data (c22, c26)
#
# Stata: `regress memory gps`. Biased by U.

# %%
ex6_2 = sp.regress("memory ~ gps", data=obs)
print(ex6_2.summary())

# %% [markdown]
# ## Example 6.3 — regression on the experimental data (c23, c26)
#
# Stata: `regress memory gps`. Close to the true −0.42.

# %%
ex6_3 = sp.regress("memory ~ gps", data=expt)
print(ex6_3.summary())

# %% [markdown]
# ## Example 6.4 — the front-door estimate (c28)
#
# E(Z|X) times the effect of Z in E(Y|X, Z). Stata: two `regress` and the
# product of `_b[gps]` and `_b[hippocampus]`.

# %%
b_zx = sp.regress("hippocampus ~ gps", data=obs).params["gps"]
b_yz = sp.regress("memory ~ gps + hippocampus", data=obs).params["hippocampus"]
ex6_4 = scalars(frontdoor=b_zx * b_yz)
print(ex6_4)

# %% [markdown]
# ## Example 6.5 — instrumental variable (c30–c34)
#
# The book divides the reduced-form slope by the first-stage slope (the Wald
# estimator), which is 2SLS with one instrument. Stata:
# `ivregress 2sls y (x = z), small` (StatsPAI's default standard error uses
# n − K, as `small` does). True effect 0.8.

# %%
class InsrumentalSCM:
    def __init__(self, random_seed=None):
        self.random_seed = random_seed
        self.u_xy = stats.norm()
        self.u_z = stats.norm()

    def sample(self, sample_size=100):
        if self.random_seed:
            np.random.seed(self.random_seed)
        u_xy = self.u_xy.rvs(sample_size)
        u_z = self.u_z.rvs(sample_size)
        z = u_z
        x = 0.7 * z + 0.2 * u_xy
        y = 0.8 * x + 0.1 * u_xy
        return z, x, y


np.random.seed(45)
z, x, y = InsrumentalSCM().sample(1000)
ivd = write_sim("ch06_iv", pd.DataFrame({"z": z, "x": x, "y": y}))
ex6_5 = sp.ivreg("y ~ (x ~ z)", data=ivd)
print(ex6_5.summary())
wald = (sp.regress("y ~ z", data=ivd).params["z"]
        / sp.regress("x ~ z", data=ivd).params["z"])
print(f"Wald ratio (book's c33): {wald:.10f}")
