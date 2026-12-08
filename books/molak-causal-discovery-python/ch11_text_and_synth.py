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
# # Chapter 11 — Causal inference and machine learning: deep learning, NLP and synthetic controls
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 11
# (notebooks 11.1 and 11.2), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata reference:
# [`stata/ch11.do`](stata/ch11.do).
#
# | Book | StatsPAI | Stata |
# |---|---|---|
# | EconML `SLearner`/`XLearner` (LightGBM), `LinearDRLearner`, `CausalForestDML` | `sp.metalearner(learner=...)` with scikit-learn boosting | — |
# | CATENets `TARNet`, `SNet`; `CausalBert` | — | — |
# | CausalPy `SyntheticControl` with `WeightedSumFitter` (Bayesian, Dirichlet weights) | `sp.synth(..., method="bayesian")` | — |
# | (its frequentist counterpart) | `sp.synth(..., method="classic")` | simplex-constrained least squares in Mata |
#
# **The benchmark (11.1, c5–c9).** The book's simulated data (seed 18, as
# in the book: 5,000 rows, 20 features, effect 50·|x₀|^1.2) are reproduced
# exactly; the learners are refitted with scikit-learn boosting and shown with
# their test MAPE, not compared (book: S 3.34, X 4.26, linear DR 8.77,
# causal forest 2.89, TARNet 2.50, SNet 5.04).
#
# **The synthetic control (11.2).** Google Trends interest in Twitter, with
# TikTok, LinkedIn and Instagram as donors, and Musk's takeover
# (2022-10-28) as the treatment. The book fits CausalPy's Bayesian
# weighted-sum model (posterior mean weights 0.08, 0.09, 0.84);
# `sp.synth(method="bayesian")` fits the same kind of model (Dirichlet prior
# on the weights, normal errors) with its own Metropolis sampler, shown and
# not compared (MCMC draws). The frequentist counterpart, weights on the simplex that minimise the
# pre-period squared error, is what `sp.synth(method="classic")` fits when
# there are no covariates; Stata has no built-in solver for it, so
# [`stata/ch11.do`](stata/ch11.do) solves the same problem exactly in Mata
# (equality-constrained least squares on every support, keeping the best
# feasible one).
#
# **Not covered.** TARNet and SNet (CATENets, PyTorch) and CausalBERT on the
# manga Reddit posts (c19–c27): neural networks with no StatsPAI or Stata
# counterpart. The plots.
#
# Original code for this chapter:
# [`Chapter_11.1.ipynb`](original/Chapter_11.1.ipynb),
# [`Chapter_11.2.ipynb`](original/Chapter_11.2.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_absolute_percentage_error
from cidp_data import read
from cdfit import scalars, write_sim

# %% [markdown]
# ## The benchmark data (11.1, c5–c7)

# %%
SEED = 18
np.random.seed(SEED)
SAMPLE_SIZE, TRAIN_SIZE, N_FEATURES = 5000, 4500, 20
X = np.random.normal(0, 1, (SAMPLE_SIZE, N_FEATURES))
T = np.random.binomial(1, 0.5, SAMPLE_SIZE)
weights = np.random.gumbel(5, 10, (SAMPLE_SIZE, N_FEATURES - 1))
y = (50 * T * np.abs(X[:, 0]) ** 1.2) + (weights * X[:, 1:]).sum(axis=1)
effect_true = 50 * np.abs(X[TRAIN_SIZE:, 0]) ** 1.2
cols = [f"x{i}" for i in range(N_FEATURES)]
bench = pd.DataFrame(X, columns=cols).assign(t=T, y=y)
train, test = bench.iloc[:TRAIN_SIZE], bench.iloc[TRAIN_SIZE:]

# %% [markdown]
# ## Meta-learners on the benchmark (c8–c9; shown)

# %%
for name, learner, cate in [("S-learner", "s", None), ("X-learner", "x", None),
                            ("DR-learner, linear", "dr", LinearRegression())]:
    r = sp.metalearner(train, y="y", treat="t", covariates=cols, learner=learner,
                       outcome_model=HistGradientBoostingRegressor(random_state=0),
                       cate_model=cate)
    pred = sp.predict_cate(r, test[cols])
    print(f"{name:20s} MAPE = {mean_absolute_percentage_error(effect_true, pred):.3f}")

# %% [markdown]
# ## Example 11.1 — synthetic control for Twitter (11.2, c3–c10)
#
# Stata: Mata, exact simplex-constrained least squares over the 166
# pre-takeover days; the effect is the mean post-period gap between Twitter
# and its synthetic copy.

# %%
gt = read("gt_social_media_data")
gt["day"] = np.arange(len(gt))
write_sim("ch11_gt", gt)
T0 = int((pd.to_datetime(gt["date"]) < "2022-10-28").sum())
long = gt.melt(id_vars=["date", "day"], var_name="platform", value_name="interest")
sc = sp.synth(long, outcome="interest", unit="platform", time="day", treated_unit="twitter",
              treatment_time=T0, method="classic", placebo=False)
w = sc.model_info["weights"].set_index("unit")["weight"]
print(w)
ex11_1 = scalars(w_tiktok=w["tiktok"], w_linkedin=w["linkedin"], w_instagram=w["instagram"],
                 att=sc.estimate)
print(ex11_1)

# %% [markdown]
# ## The Bayesian synthetic control (c8–c10; shown)
#
# Dirichlet(1) prior on the weights, normal errors, Metropolis–Hastings
# (2 chains of 2,000 draws after 1,000 warm-up). Book (CausalPy, NUTS):
# 0.08, 0.09, 0.84.

# %%
bsc = sp.synth(long, outcome="interest", unit="platform", time="day", treated_unit="twitter",
               treatment_time=T0, method="bayesian", placebo=False, seed=45)
print(pd.DataFrame({"posterior mean": pd.Series(bsc.model_info["weights_posterior_mean"]),
                    "posterior sd": pd.Series(bsc.model_info["weights_posterior_sd"])}).round(3))
print(f"ATT {bsc.estimate:.2f} (posterior sd {bsc.se:.2f})")
