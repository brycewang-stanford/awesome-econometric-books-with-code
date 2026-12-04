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
# # Chapter 21 — Meta Learners
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 21](https://matheusfacure.github.io/python-causality-handbook/21-Meta-Learners.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch21.do`](stata/ch21.do).
#
# S-, T- and X-learners of the effect of an investment email, fitted on
# biased (observational) data and evaluated on data where the emails were
# sent at random. The book builds each learner by hand from LightGBM
# regressors; `sp.metalearner(learner="s" | "t" | "x", ...)` builds them
# from any scikit-learn models, and `sp.predict_cate` predicts the effect on
# new data. The book's cumulative gain curves are `sp.cate_gain_curve`
# (see Chapter 20).
#
# **What is compared with Stata.** LightGBM is not a dependency of this
# repository. The learners are run twice:
#
# * with linear models (`LinearRegression`, an unpenalised logit for the
#   propensity score) — deterministic, so Stata's `regress`, `logit` and
#   `predict` reproduce them and the gain curves are compared;
# * with scikit-learn's gradient boosting (the book's depth and leaf sizes)
#   — not compared.
#
# With linear models the S-learner's effect is the coefficient of the
# treatment, the same for everyone, and the X-learner equals the T-learner
# exactly (an OLS fit of `Y - m0(X)` on the treated gives `m1 - m0`). The
# ATE and standard error that `sp.metalearner` reports come from a
# cross-fitted AIPW score with random folds; the book does not compute them
# and they are not compared.
#
# Original code for this chapter:
# [`21-Meta-Learners.ipynb`](original/causal-inference-for-the-brave-and-true/21-Meta-Learners.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.linear_model import LinearRegression, LogisticRegression
from fb_data import read
from fbfit import gain, scalars

# %%
test = read("invest_email_rnd.csv")
train = read("invest_email_biased.csv")
print(train.head())

y, T = "converted", "em1"
X = ["age", "income", "insurance", "invested"]
baseline = sp.regress(f"{y} ~ {T}", data=test).params[T]


def learn(learner, outcome, propensity=None, cate=None):
    return sp.metalearner(train, y=y, treat=T, covariates=X, learner=learner, outcome_model=outcome,
                          propensity_model=propensity, cate_model=cate)


def curves(res):
    return (sp.cate_gain_curve(test, sp.predict_cate(res, test), y=y, treat=T, normalize=False),
            sp.cate_gain_curve(train, sp.predict_cate(res, train), y=y, treat=T, normalize=False))


def plot_gains(test_curve, train_curve, title):
    for label, res in [("Test", test_curve), ("Train", train_curve)]:
        plt.plot(100 * res.curve["share"], res.curve["cumulative_gain"], label=label)
    plt.plot([0, 100], [0, baseline], linestyle="--", color="black", label="Baseline")
    plt.title(title)
    plt.legend()
    plt.show()


# %% [markdown]
# ## S-learner
#
# One model of the outcome on the features and the treatment; the effect is
# the prediction with the treatment switched on minus off.
#
# ```stata
# regress converted age income insurance invested em1
# ```

# %%
s_lin = learn("s", LinearRegression())
s_cate = sp.predict_cate(s_lin, test)
print("linear S-learner effect (constant):", s_cate.min(), s_cate.max())
ex21_1 = scalars(cate=s_cate.mean())

s_gbm = learn("s", GradientBoostingRegressor(max_depth=3, min_samples_leaf=30, random_state=123))
plot_gains(*curves(s_gbm), "S-Learner (gradient boosting, not compared)")

# %% [markdown]
# ## T-learner
#
# One model per treatment arm.
#
# ```stata
# regress converted age income insurance invested if em1 == 0
# predict double mu0
# regress converted age income insurance invested if em1 == 1
# predict double mu1
# gen double cate = mu1 - mu0
# gaincurve ex21_2 converted em1 cate        (test set)
# ```

# %%
t_lin = learn("t", LinearRegression())
t_test, t_train = curves(t_lin)
ex21_2, ex21_2_q = gain(t_test)
ex21_3, ex21_3_q = gain(t_train)
plot_gains(t_test, t_train, "T-Learner (linear)")
print(t_test.by_quantile)

t_gbm = learn("t", GradientBoostingRegressor(max_depth=2, min_samples_leaf=60, random_state=123))
plot_gains(*curves(t_gbm), "T-Learner (gradient boosting, not compared)")

# %% [markdown]
# ## X-learner
#
# First stage: the T-learner's two models. Second stage: the imputed effects
# (`m1(X) - Y` for the controls, `Y - m0(X)` for the treated) regressed on
# the features in each arm, and combined with the propensity score as
# weights.
#
# ```stata
# logit em1 age income insurance invested
# predict double ps, pr
# gen double d = cond(em1 == 0, mu1 - converted, converted - mu0)
# regress d age income insurance invested if em1 == 0
# predict double tau0
# regress d age income insurance invested if em1 == 1
# predict double tau1
# gen double cate_x = ps*tau0 + (1 - ps)*tau1
# ```

# %%
logit = LogisticRegression(C=np.inf, max_iter=10_000)
x_lin = learn("x", LinearRegression(), propensity=logit, cate=LinearRegression())
x_cate = sp.predict_cate(x_lin, test)
t_cate = sp.predict_cate(t_lin, test)
print("largest |X - T| difference:", np.abs(x_cate - t_cate).max())
x_test, x_train = curves(x_lin)
ex21_4, ex21_4_q = gain(x_test)
ex21_5 = scalars(mean_cate_test=x_cate.mean(), sd_cate_test=x_cate.std(ddof=1))

x_gbm = learn("x", GradientBoostingRegressor(max_depth=2, min_samples_leaf=30, random_state=123),
              propensity=logit,
              cate=GradientBoostingRegressor(max_depth=2, min_samples_leaf=30, random_state=123))
plot_gains(*curves(x_gbm), "X-Learner (gradient boosting, not compared)")

# %% [markdown]
# The normalised area under each learner's gain curve on the test set (the
# gain above the random ranking, summed over the 100 steps); larger is a
# better ranking. Not compared.

# %%
print(pd.Series({name: sp.cate_gain_curve(test, sp.predict_cate(res, test), y=y, treat=T).auc
                 for name, res in [("S boosting", s_gbm), ("T linear", t_lin), ("T boosting", t_gbm),
                                   ("X linear", x_lin), ("X boosting", x_gbm)]}))
