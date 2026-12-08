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
# # Chapter 10 — Heterogeneous effects, DML and uplift modelling
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 10,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Book (EconML) | StatsPAI | Stata |
# |---|---|---|
# | `hillstrom_clean.visit.mean()` and friends | `sp.sumstats(df, [...], output="numeric")` | `summarize` |
# | `groupby('treatment')['spend'].mean()` | `sp.regress("spend ~ C(treatment)", robust="hc1")` | `regress spend i.treatment, vce(robust)` |
# | linear-model benchmark per e-mail arm | `sp.g_computation(..., by_arm=True, se_method="analytic")`, `sp.aipw(..., cross_fit=False, se_method="sandwich")` | `teffects ra`, `teffects aipw` |
# | `LinearDRLearner`, `DRLearner`, `LinearDML`, `CausalForestDML` (LightGBM) | `sp.metalearner(learner="dr"/"r", ...)` with scikit-learn boosting | — |
# | S/T/X/DR-learners per arm, expected response (Zhao et al. 2017) | `sp.metalearner` + `sp.predict_cate` | — |
#
# **Data.** Hillstrom's MineThatData e-mail experiment (64,000 customers;
# 0 = no e-mail, 1 = women's e-mail, 2 = men's e-mail) as cleaned by the
# book, and the earnings files of Chapter 9, read with
# [`cidp_data.py`](cidp_data.py). The descriptive numbers equal the book's.
#
# **What is compared with Stata.** The descriptive statistics, the
# difference in mean spend between arms, and, as linear benchmarks for the
# uplift models, regression adjustment and AIPW for each e-mail against no
# e-mail. The book's models (LightGBM inside EconML) are replaced by
# scikit-learn's `HistGradientBoostingRegressor` and shown, not compared;
# the train/test split is random in the book (no seed) and seeded here
# (`random_state=45`), so the uplift numbers differ from the book's.
#
# **Not covered.** The randomisation check with a LightGBM classifier
# (c52–c58), `CausalForestDML` and the `effect_interval` confidence bands
# (c75–c77; StatsPAI's meta-learners give per-unit CATEs without intervals),
# the grid-searched nuisance models (c32–c37), the plots.
#
# Original code for this chapter:
# [`Chapter_10.ipynb`](original/Chapter_10.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_absolute_percentage_error
from sklearn.model_selection import train_test_split
from cidp_data import label_mapping, read
from cdfit import est, scalars, write_sim

# %% [markdown]
# ## Earnings data: DR-learner and DML-style learners (c5–c42; shown)
#
# Book (LightGBM): LinearDRLearner MAPE 0.0062; DRLearner with a boosted
# final stage 0.076; LinearDML 0.0125 (0.0081 with 50 trees, 0.0018 with
# grid search); CausalForestDML 0.046.

# %%
train = read("ml_earnings_interaction_train")
test = read("ml_earnings_interaction_test")
train["t"] = train["took_a_course"].astype(int)
X = ["age", "python_proficiency"]
for name, learner, cate in [("DR-learner, linear final stage", "dr", LinearRegression()),
                            ("DR-learner, boosted final stage", "dr", HistGradientBoostingRegressor(random_state=0)),
                            ("R-learner, linear final stage", "r", LinearRegression())]:
    r = sp.metalearner(train, y="earnings", treat="t", covariates=X, learner=learner,
                       outcome_model=HistGradientBoostingRegressor(random_state=0),
                       cate_model=cate)
    pred = sp.predict_cate(r, test[X])
    print(f"{name:32s} mean CATE {sp.predict_cate(r, train[X]).mean():9.1f}  test MAPE "
          f"{mean_absolute_percentage_error(test['true_effect'], pred):.4f}")

# %% [markdown]
# ## Example 10.1 — the Hillstrom data (c43–c62)
#
# P(visit) 0.14678, P(conversion) 0.00903, arm shares 0.3329 / 0.3342 /
# 0.3329, variance of spend in arm 1 228.50, 456 conversions in the e-mail
# arms. Stata: `summarize`, `count`.

# %%
hill = read("hillstrom_clean").drop(["zip_code__urban", "channel__web"], axis=1)
print(label_mapping())
write_sim("ch10_hillstrom", hill)
s = sp.sumstats(hill, ["visit", "conversion"], output="numeric")
arm1 = sp.sumstats(hill[hill.treatment == 1], ["spend"], stats=["variance"], output="numeric")
share = hill["treatment"].value_counts(normalize=True)
ex10_1 = scalars(p_visit=s.loc["visit", "Mean"], p_conversion=s.loc["conversion", "Mean"],
                 share0=share[0], share1=share[1], share2=share[2],
                 var_spend1=arm1.loc["spend", "Variance"],
                 conversions=((hill.spend > 0) & (hill.treatment > 0)).sum())
print(ex10_1)

# %% [markdown]
# ## Example 10.2 — mean spend by arm (c74)
#
# Book: 0.6528, 1.0772, 1.4226. The differences from the control arm with
# heteroskedasticity-robust (HC1) standard errors. Stata:
# `regress spend i.treatment, vce(robust)`.

# %%
fit = sp.regress("spend ~ C(treatment)", data=hill, robust="hc1")
print(fit.summary())
ex10_2a = est(fit.params["C(treatment)[T.1]"], fit.std_errors["C(treatment)[T.1]"])
ex10_2b = est(fit.params["C(treatment)[T.2]"], fit.std_errors["C(treatment)[T.2]"])

# %% [markdown]
# ## Examples 10.3–10.4 — linear benchmarks per e-mail arm
#
# Each e-mail against no e-mail (the other arm left out), adjusting for the
# nine customer features: regression adjustment (one linear regression per
# arm) and AIPW (logit propensity, linear outcomes). Stata:
# `teffects ra (spend $X) (t) if treatment != k` and
# `teffects aipw (spend $X) (t $X) if treatment != k`.

# %%
features = [c for c in hill.columns if c not in ("visit", "conversion", "spend", "treatment")]
for k, other in [(1, 2), (2, 1)]:
    d = hill[hill.treatment != other].assign(t=lambda x: (x.treatment > 0).astype(int))
    ra = sp.g_computation(d, y="spend", treat="t", covariates=features, by_arm=True,
                          se_method="analytic")
    aipw = sp.aipw(d, y="spend", treat="t", covariates=features, cross_fit=False,
                   se_method="sandwich")
    globals()[f"ex10_3_arm{k}"] = est(ra.estimate, ra.se)
    globals()[f"ex10_4_arm{k}"] = est(aipw.estimate, aipw.se)
    print(f"arm {k}: RA {ra.estimate:.4f} ({ra.se:.4f}); AIPW {aipw.estimate:.4f} ({aipw.se:.4f})")

# %% [markdown]
# ## Uplift models and the expected response (c63–c73; shown)
#
# Half the customers train an S-, T-, X- and DR-learner for each e-mail
# against no e-mail; each customer is then assigned the arm with the largest
# predicted uplift (or no e-mail if both are negative), and the expected
# response of that policy is estimated with Zhao et al.'s inverse-probability
# formula. Book (LightGBM, unseeded split), test set: S 1.350, T 1.211,
# X 1.290, DR 1.501, LinearDML 1.350, causal forest 1.311.

# %%
Xh, yh, Th = hill[features], hill["spend"], hill["treatment"]
X_train, X_test, y_train, y_test, T_train, T_test = train_test_split(
    Xh, yh, Th, test_size=.5, random_state=45)
print("conversions in the e-mail arms (train, test):",
      (y_train[T_train > 0] > 0).sum(), (y_test[T_test > 0] > 0).sum())


def expected_response(y_true, t_true, effects_argmax):
    proba_t = t_true.value_counts() / t_true.shape[0]
    z = 0
    for t in proba_t.index:
        z = z + (1 / proba_t[t]) * y_true * (effects_argmax == t) * (t_true == t)
    return z.mean()


def booster():
    return HistGradientBoostingRegressor(max_iter=100, max_depth=10, learning_rate=.01,
                                         random_state=0)


tr = X_train.assign(spend=y_train, treatment=T_train)
for learner in ["s", "t", "x", "dr"]:
    uplift_train, uplift_test = [np.zeros(len(X_train))], [np.zeros(len(X_test))]
    for k in [1, 2]:
        d = tr[tr.treatment.isin([0, k])].assign(t=lambda x: (x.treatment == k).astype(int))
        r = sp.metalearner(d, y="spend", treat="t", covariates=features, learner=learner,
                           outcome_model=booster())
        uplift_train.append(sp.predict_cate(r, X_train))
        uplift_test.append(sp.predict_cate(r, X_test))
    best_train = np.argmax(np.stack(uplift_train).T, axis=1)
    best_test = np.argmax(np.stack(uplift_test).T, axis=1)
    print(f"{learner.upper()}-learner: expected response train "
          f"{expected_response(y_train, T_train, best_train):.4f}, test "
          f"{expected_response(y_test, T_test, best_test):.4f}")
