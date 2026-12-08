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
# # Chapter 9 — Causal inference and machine learning: from matching to meta-learners
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 9,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Book (DoWhy 0.8 / EconML) | StatsPAI | Stata |
# |---|---|---|
# | naive difference in means | `sp.regress("earnings ~ t", data=df)` | `regress earnings t` |
# | `backdoor.distance_matching` | `sp.match(..., method="nnmatch", estimand="ATE")` | `teffects nnmatch` |
# | `backdoor.propensity_score_weighting` | `sp.ipw(..., se_method="sandwich")` | `teffects ipw` |
# | regression adjustment (T-learner with linear models) | `sp.g_computation(..., by_arm=True, se_method="analytic")` | `teffects ra` |
# | `econml.dr.DRLearner` (doubly robust) | `sp.aipw(..., cross_fit=False, se_method="sandwich")` | `teffects aipw` |
# | `econml.metalearners.SLearner/TLearner/XLearner`, `DRLearner` with LightGBM | `sp.metalearner(learner="s"/"t"/"x"/"dr")` with scikit-learn boosting | — |
#
# **Data.** The book's `ml_earnings.csv` (200 rows: age, took_a_course,
# earnings) and the train/test files with an effect modifier
# (`python_proficiency`; 5,000 and 100 rows), read with
# [`cidp_data.py`](cidp_data.py). The drug data of c17 are the counts of
# Chapter 1 expanded to 244 rows.
#
# **Why some numbers differ from the book's.**
# - DoWhy's `distance_matching` takes one nearest neighbour and breaks ties
#   arbitrarily (age is an integer, so ties are everywhere); `teffects
#   nnmatch` and `sp.match` use all tied neighbours. Book 10,118; here the
#   tie-aware estimate.
# - DoWhy's propensity score is scikit-learn's `LogisticRegression()`,
#   which by default adds an L2 penalty (C = 1). The port and Stata fit an
#   unpenalised logit, so the IPW estimates move a little (earnings: book
#   10,314; drug: book 0.0481, unpenalised 0.0542).
# - The meta-learners use LightGBM in the book; the port uses
#   scikit-learn's `HistGradientBoostingRegressor` (no new dependency). These
#   are shown, with the MAPE against the test set's true effects, and not
#   compared.
#
# **Linear anchors.** To give the meta-learner section numbers Stata can
# check, the T-learner with linear models (regression adjustment) and the
# doubly robust estimator with a logit propensity and linear outcome models
# are estimated on the interaction training data with `teffects ra` and
# `teffects aipw`.
#
# **Not covered.** DoWhy's graph and identification printouts, the
# refutation of the S-learner (Chapter 7 shows `sp.refute`), and the plots.
# The curse-of-dimensionality simulation (c72–c73) is run and shown with the
# exact probability next to it.
#
# Original code for this chapter:
# [`Chapter_09.ipynb`](original/Chapter_09.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import mean_absolute_percentage_error
from cidp_data import read
from cdfit import est, scalars, write_sim

# %% [markdown]
# ## Example 9.1 — the naive estimate (c4–c8)
#
# Book: 6,695.57. Stata: `regress earnings t`.

# %%
earnings = read("ml_earnings")
earnings["t"] = earnings["took_a_course"].astype(int)
write_sim("ch09_earnings", earnings[["age", "t", "earnings"]])
ex9_1 = scalars(diff=sp.regress("earnings ~ t", data=earnings).params["t"])
print(ex9_1)

# %% [markdown]
# ## Example 9.2 — nearest-neighbour matching on age (c13–c14)
#
# Stata: `teffects nnmatch (earnings age) (t), ate`.

# %%
nn = sp.match(earnings, y="earnings", treat="t", covariates=["age"],
              method="nnmatch", estimand="ATE")
ex9_2 = est(nn.estimate, nn.se)
print(ex9_2)

# %% [markdown]
# ## Example 9.3 — inverse probability weighting (c17–c20)
#
# Earnings on age (book 10,313.6), and the drug data on gender (book
# 0.0481). Stata: `teffects ipw (earnings) (t age)` and
# `teffects ipw (clot) (drug gender)`.

# %%
ipw = sp.ipw(earnings, y="earnings", treat="t", covariates=["age"], se_method="sandwich")
ex9_3a = est(ipw.estimate, ipw.se)
print(ex9_3a)

gender = [1] * (24 + 56 + 17 + 25) + [0] * (3 + 39 + 6 + 74)
clot = [1] * 24 + [0] * 56 + [1] * 17 + [0] * 25 + [1] * 3 + [0] * 39 + [1] * 6 + [0] * 74
drug = [0] * (24 + 56) + [1] * (17 + 25) + [0] * 42 + [1] * 80
drug_data = write_sim("ch09_drug", pd.DataFrame(dict(gender=gender, clot=clot, drug=drug)))
ipw_d = sp.ipw(drug_data, y="clot", treat="drug", covariates=["gender"], se_method="sandwich")
ex9_3b = est(ipw_d.estimate, ipw_d.se)
print(ex9_3b)

# %% [markdown]
# ## The data with an effect modifier (c22–c25)

# %%
train = read("ml_earnings_interaction_train")
test = read("ml_earnings_interaction_test")
train["t"] = train["took_a_course"].astype(int)
write_sim("ch09_train", train[["age", "python_proficiency", "t", "earnings"]])
X = ["age", "python_proficiency"]
effect_true = test["true_effect"].to_numpy()

# %% [markdown]
# ## Example 9.4 — regression adjustment: the T-learner with linear models
#
# One linear regression per arm, averaged over the sample. Stata:
# `teffects ra (earnings age python_proficiency) (t)`.

# %%
ra = sp.g_computation(train, y="earnings", treat="t", covariates=X,
                      by_arm=True, se_method="analytic")
ex9_4 = est(ra.estimate, ra.se)
print(ex9_4)

# %% [markdown]
# ## Example 9.5 — doubly robust (AIPW) with a logit propensity
#
# Stata: `teffects aipw (earnings age python_proficiency)
# (t age python_proficiency)`.

# %%
dr = sp.aipw(train, y="earnings", treat="t", covariates=X, cross_fit=False,
             se_method="sandwich")
ex9_5 = est(dr.estimate, dr.se)
print(ex9_5)

# %% [markdown]
# ## Meta-learners with boosting (c30–c70; shown, not compared)
#
# Book (LightGBM): S-learner ATE 12,547, MAPE 0.050 (0.394 on 100 rows);
# T-learner 12,513, MAPE 0.081; X-learner 12,565, MAPE 0.036 (0.463 on
# 100 rows); DR-learner 12,579, MAPE 0.0055. The book's "ATE" is the mean
# of the fitted CATEs, which is what is printed here. (`r.estimate` from
# `sp.metalearner` is the AIPW average effect, the same number for every
# learner on the same data, so it is not the column to read.)

# %%
small = train.sample(100, random_state=45)
for name, data, learner in [("S-learner", train, "s"), ("S-learner, 100 rows", small, "s"),
                            ("T-learner", train, "t"), ("X-learner", train, "x"),
                            ("X-learner, 100 rows", small, "x"), ("DR-learner", train, "dr")]:
    r = sp.metalearner(data, y="earnings", treat="t", covariates=X, learner=learner,
                       outcome_model=HistGradientBoostingRegressor(random_state=0))
    pred = sp.predict_cate(r, test[X])
    mean_cate = sp.predict_cate(r, data[X]).mean()
    print(f"{name:22s} mean CATE {mean_cate:10.1f}  test MAPE "
          f"{mean_absolute_percentage_error(effect_true, pred):.4f}")

# %% [markdown]
# ## The curse of dimensionality (c72–c73)
#
# Share of 1,000 binary rows with at least one exact match, for 2 to 18
# binary features, averaged over 100 draws (the book's loop, vectorised),
# next to the exact probability 1 − (1 − 2^−d)^999.

# %%
np.random.seed(45)
rows = []
for d in range(2, 19):
    shares = []
    for i in range(100):
        Xb = np.random.binomial(n=1, p=.5, size=(1000, d))
        codes = Xb @ (2 ** np.arange(d))
        counts = np.bincount(codes, minlength=2 ** d)
        shares.append((counts[codes] > 1).mean())
    rows.append({"d": d, "mean": np.mean(shares), "sd": np.std(shares, ddof=1),
                 "exact": 1 - (1 - 2.0 ** -d) ** 999})
print(pd.DataFrame(rows).round(4).to_string(index=False))
