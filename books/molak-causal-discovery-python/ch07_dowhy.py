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
# # Chapter 7 — The four-step process of causal inference (DoWhy)
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 7,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | Book (DoWhy 0.8) | StatsPAI | Stata |
# |---|---|---|
# | `frontdoor.two_stage_regression` | product of two `sp.regress` slopes (`sp.frontdoor` takes only a binary treatment) | two `regress` |
# | `backdoor.linear_regression` | `sp.regress("Y ~ X + Q", data=df)` | `regress Y X Q` |
# | `backdoor.econml.dml.DML` (boosting) | `sp.dml(..., model="plr", ml_g=..., ml_m=...)` | manual cross-fitting with `regress` (linear learners only) |
# | `refute_estimate(...)` | `sp.refute(sp.dml, ..., method=...)` | — |
# | `gcm.counterfactual_samples` (linear additive-noise SCM) | abduction with `sp.regress` | `regress` + `_b[]` |
#
# **Seed.** The notebook sets no seed. This port sets `np.random.seed(45)`
# before the GPS data (c5) and before the five-node data (c15); the GCM
# section (c28) draws fresh data from the same generator, as the book does.
# The book's estimates (front-door −0.410; linear 0.688; DML 0.698) are
# therefore close to, not equal to, the port's.
#
# **What is compared with Stata.** The front-door product, the backdoor
# regression, DML with linear learners on fixed folds (the partialling-out
# estimate and its standard error) and the GCM counterfactual. The book's
# DML uses gradient boosting (EconML), and the refutation tests rerun it on
# shuffled or perturbed data; both are run and shown here with
# scikit-learn's `GradientBoostingRegressor` and `sp.refute`, but not
# compared: Stata has no gradient boosting, and the reruns are random.
#
# **Not covered.** DoWhy's graph-based identification (`identify_effect`,
# printed estimands), `gcm.arrow_strength`, and the plots.
#
# Original code for this chapter:
# [`Chapter_07.ipynb`](original/Chapter_07.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy import stats
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.linear_model import LinearRegression
from cdfit import est, kfold_ids, scalars, write_sim

# %% [markdown]
# ## Example 7.1 — front-door on the GPS data (c4–c11)
#
# DoWhy's `frontdoor.two_stage_regression` multiplies the slope of Z on X by
# the slope of Y on Z (given X). `sp.frontdoor` would be the natural call, but
# it accepts only a 0/1 treatment and GPS hours are continuous, so the port
# runs the two regressions. Stata: the same two `regress`.

# %%
class GPSMemorySCM:
    def __init__(self):
        self.u_x = stats.truncnorm(0, np.inf, scale=5)
        self.u_y = stats.norm(scale=2)
        self.u_z = stats.norm(scale=2)
        self.u = stats.truncnorm(0, np.inf, scale=4)

    def sample(self, sample_size=100):
        u_x = self.u_x.rvs(sample_size)
        u_y = self.u_y.rvs(sample_size)
        u_z = self.u_z.rvs(sample_size)
        u = self.u.rvs(sample_size)
        gps = u_x + 0.7 * u
        hippocampus = -0.6 * gps + 0.25 * u_z
        memory = 0.7 * hippocampus + 0.25 * u
        return gps, hippocampus, memory


np.random.seed(45)
gps_obs, hippocampus_obs, memory_obs = GPSMemorySCM().sample(1000)
gpsd = write_sim("ch07_gps", pd.DataFrame({"X": gps_obs, "Z": hippocampus_obs, "Y": memory_obs}))
b_zx = sp.regress("Z ~ X", data=gpsd).params["X"]
b_yz = sp.regress("Y ~ Z + X", data=gpsd).params["Z"]
ex7_1 = scalars(frontdoor=b_zx * b_yz)
print(ex7_1)

# %% [markdown]
# ## The five-node graph (c14–c15)
#
# S → Q → X → Y with S → Y, Q → Y, and X, Y → P. The backdoor set for X → Y is
# {Q}; P is a collider and must stay out. True effect 0.7.

# %%
def five_nodes(n=1000):
    S = np.random.random(n)
    Q = 0.2 * S + 0.67 * np.random.random(n)
    X = 0.14 * Q + 0.4 * np.random.random(n)
    Y = 0.7 * X + 0.11 * Q + 0.32 * S + 0.24 * np.random.random(n)
    P = 0.43 * X + 0.21 * Y + 0.22 * np.random.random(n)
    return pd.DataFrame({"S": S, "Q": Q, "X": X, "Y": Y, "P": P})


np.random.seed(45)
df = five_nodes()
df["fold"] = kfold_ids(len(df), 5)
write_sim("ch07_five", df)

# %% [markdown]
# ## Example 7.2 — backdoor linear regression (c22)
#
# Stata: `regress Y X Q`.

# %%
ex7_2 = sp.regress("Y ~ X + Q", data=df)
print(ex7_2.summary())

# %% [markdown]
# ## Example 7.3 — double machine learning (c21)
#
# The book: EconML's `DML` with gradient-boosting nuisance models. Here the
# same partially linear model is fitted with `sp.dml`. First with boosting,
# shown only:

# %%
dml_gbr = sp.dml(df, y="Y", treat="X", covariates=["Q"], model="plr",
                 ml_g=GradientBoostingRegressor(random_state=0),
                 ml_m=GradientBoostingRegressor(random_state=0),
                 fold_indices=df["fold"].to_numpy())
print(f"DML, gradient boosting: {dml_gbr.estimate:.4f} (se {dml_gbr.se:.4f})")

# %% [markdown]
# Then with linear nuisance models on the same five folds, which Stata can
# reproduce: out-of-fold `regress` predictions, then
# θ = Σ r_Y r_X / Σ r_X² with the partialling-out standard error
# ([`stata/xfitols.ado`](stata/xfitols.ado), [`stata/plrse.ado`](stata/plrse.ado)).

# %%
dml_lin = sp.dml(df, y="Y", treat="X", covariates=["Q"], model="plr",
                 ml_g=LinearRegression(), ml_m=LinearRegression(),
                 fold_indices=df["fold"].to_numpy())
ex7_3 = est(dml_lin.estimate, dml_lin.se)
print(ex7_3)

# %% [markdown]
# ## Refutation tests (c12–c13, c23–c26)
#
# DoWhy's random-common-cause and placebo-treatment refuters, and the
# data-subset refuter the book applies to the front-door estimate. `sp.refute`
# reruns an estimator on altered data; here it reruns the linear-learner DML
# (boosting reruns are slow and add nothing to the check). Random draws:
# shown, not compared.

# %%
for method in ["random_common_cause", "placebo_treatment", "data_subset"]:
    ref = sp.refute(sp.dml, df.drop(columns="fold"), y="Y", treat="X", covariates=["Q"],
                    method=method, n_simulations=100, seed=0, subset_fraction=0.4,
                    model="plr", ml_g=LinearRegression(), ml_m=LinearRegression())
    print(ref)

# %% [markdown]
# ## Example 7.4 — a counterfactual from the GCM (c27–c34)
#
# DoWhy's `InvertibleStructuralCausalModel` with linear additive-noise
# mechanisms: every node is a linear regression on its parents plus noise.
# The counterfactual for the unit (S, Q, X, Y, P) = (.5, .4, .5, .75, .34)
# under do(X = .21) keeps each node's noise (abduction) and changes only what
# depends on X:
# Y′ = Y + b_YX (.21 − X) and P′ = P + b_PX (.21 − X) + b_PY (Y′ − Y).
# Book: Y′ = 0.5396, P′ = 0.1690 (on its own unseeded draw). Stata:
# `regress Y X S Q`, `regress P X Y`.

# %%
dfg = write_sim("ch07_gcm", five_nodes())
b_y = sp.regress("Y ~ S + Q + X", data=dfg).params
b_p = sp.regress("P ~ X + Y", data=dfg).params
unit = dict(S=.5, Q=.4, X=.5, Y=.75, P=.34)
y_cf = unit["Y"] + b_y["X"] * (.21 - unit["X"])
p_cf = unit["P"] + b_p["X"] * (.21 - unit["X"]) + b_p["Y"] * (y_cf - unit["Y"])
ex7_4 = scalars(Y=y_cf, P=p_cf)
print(ex7_4)
