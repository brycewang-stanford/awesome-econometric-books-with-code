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
# # Chapter 5 — Propensity Score
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# Managers chose whether to take a training; the outcome is their team's
# engagement. The chapter compares regression adjustment, propensity score
# matching, inverse propensity weighting (IPW) and the doubly robust
# estimator, then extends IPW to a continuous treatment (the generalised
# propensity score). The book's bootstrap intervals (200 NumPy resamples)
# are not compared; StatsPAI and Stata report analytic standard errors
# instead.
#
# Original code for this chapter:
# [`05-Propensity-Score.ipynb`](original/causal-inference-in-python/05-Propensity-Score.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from cip_data import read, save_sim
from cipfit import effect, scalars

PARITY_NOTES = {}

# %%
df = read("management_training.csv")
print(df.head())

# %% [markdown]
# ## Adjusting with regression
#
# ```stata
# regress engagement_score intervention
# regress engagement_score i.gender i.role intervention tenure last_engagement_score ///
#     department_score n_of_reports
# ```

# %%
ex5_1 = sp.regress("engagement_score ~ intervention", data=df)
print(ex5_1.summary())
ex5_2 = sp.regress("""engagement_score ~ intervention + tenure + last_engagement_score
                   + department_score + n_of_reports + C(gender) + C(role)""", data=df)
print("ATE:", ex5_2.params["intervention"])
print("95% CI:", ex5_2.conf_int().loc["intervention"].values)

# %% [markdown]
# ## Propensity score estimation
#
# ```stata
# logit intervention i.n_of_reports i.gender i.role tenure last_engagement_score department_score
# predict double propensity_score, pr
# ```

# %%
ps_formula = """tenure + last_engagement_score + department_score
+ C(n_of_reports) + C(gender) + C(role)"""
ps_model = sp.logit("intervention ~ " + ps_formula, data=df)
ex5_3 = ps_model
data_ps = df.assign(propensity_score=np.asarray(ps_model.predict(df)))
print(data_ps[["intervention", "engagement_score", "propensity_score"]].head())

# %% [markdown]
# ## Propensity score and orthogonalisation
#
# ```stata
# regress engagement_score intervention propensity_score
# ```

# %%
ex5_4 = sp.regress("engagement_score ~ intervention + propensity_score", data=data_ps)
print(ex5_4.params["intervention"])

# %% [markdown]
# ## Propensity score matching
#
# The book matches every manager with the nearest manager of the other arm
# on the estimated score (scikit-learn's `KNeighborsRegressor(n_neighbors=1)`)
# and averages the differences. `sp.match(method="nnmatch")` is the same
# matching estimator as Stata's `teffects nnmatch` on the score (no bias
# adjustment), with the Abadie–Imbens standard error. Nearest neighbours
# are sensitive to the last digits of the score: the do-file fits Stata's
# `logit` with tight tolerances (at its defaults the scores stop about 6e-9
# short of the maximum and `teffects nnmatch` gives 0.28764 instead of
# 0.28777).
#
# ```stata
# teffects nnmatch (engagement_score propensity_score) (intervention), ate nneighbor(1)
# ```

# %%
psm = sp.match(data_ps, "engagement_score", "intervention", ["propensity_score"], method="nnmatch",
               estimand="ATE")
print(psm.summary())
ex5_5 = effect(psm)

# %% [markdown]
# ## Inverse propensity weighting
#
# The book's estimator is Horvitz–Thompson: weighted sums divided by n.
# `sp.ipw(normalize=False)` computes it; `normalize=True` divides by the sum
# of the weights (Hájek), which is Stata's `teffects ipw`, with the
# standard error that accounts for the estimated score.

# %%
weight_t = 1 / data_ps.query("intervention==1")["propensity_score"]
weight_nt = 1 / (1 - data_ps.query("intervention==0")["propensity_score"])
t1 = data_ps.query("intervention==1")["engagement_score"]
t0 = data_ps.query("intervention==0")["engagement_score"]
y1 = sum(t1 * weight_t) / len(data_ps)
y0 = sum(t0 * weight_nt) / len(data_ps)
print("E[Y1]:", y1)
print("E[Y0]:", y0)

dummies = pd.get_dummies(df[["n_of_reports", "gender", "role"]].astype(int),
                         columns=["n_of_reports", "gender", "role"], drop_first=True).astype(float)
df_x = pd.concat([df, dummies], axis=1)
X = ["tenure", "last_engagement_score", "department_score"] + list(dummies.columns)
ht = sp.ipw(df_x, "engagement_score", "intervention", X, normalize=False, se_method="sandwich")
print("ATE", ht.estimate)

p_of_t = data_ps["intervention"].mean()
w_t_stable = p_of_t / data_ps.query("intervention==1")["propensity_score"]
w_nt_stable = (1 - p_of_t) / (1 - data_ps.query("intervention==0")["propensity_score"])
ex5_6 = scalars(y1=y1, y0=y0, ate=ht.estimate, sum_w_treated=sum(weight_t), sum_w_untreated=sum(weight_nt),
                sum_ws_treated=sum(w_t_stable), sum_ws_untreated=sum(w_nt_stable),
                ate_stable=sum(t1 * w_t_stable) / len(t1) - sum(t0 * w_nt_stable) / len(t0))
print(ex5_6.params)

# %% [markdown]
# ```stata
# teffects ipw (engagement_score) (intervention i.n_of_reports i.gender i.role tenure ///
#     last_engagement_score department_score, logit), ate
# ```

# %%
hajek = sp.ipw(df_x, "engagement_score", "intervention", X, normalize=True, se_method="sandwich")
print(hajek.summary())
ex5_7 = effect(hajek)

# %% [markdown]
# ## Positivity
#
# Simulated data without overlap (seed 1, n = 1,000; the true ATE is 1):
# the IPW estimate is far off. The draws are written to the cache.
#
# ```stata
# logit t x
# predict double ps, pr
# gen double ht = (t - ps)/(ps*(1 - ps))*y   // mean
# ```

# %%
np.random.seed(1)
n = 1000
x = np.random.normal(0, 1, n)
t = np.random.normal(x, 0.5, n) > 0
y0_ = -x
y1_ = y0_ + t
y = np.random.normal((1 - t) * y0_ + t * y1_, 0.2)
df_no_pos = pd.DataFrame(dict(x=x, t=t.astype(int), y=y))
save_sim(df_no_pos, "ch05_no_pos.csv")
ipw_no_pos = sp.ipw(df_no_pos, "y", "t", ["x"], normalize=False, se_method="sandwich")
ex5_8 = scalars(ate=ipw_no_pos.estimate)
print("ATE:", ipw_no_pos.estimate)

# %% [markdown]
# ## Doubly robust estimation
#
# The book's `doubly_robust`: a logit propensity score and one linear
# regression per arm, combined in the augmented IPW formula. That is
# `teffects aipw` and `sp.aipw(cross_fit=False, trim=0, se_method="sandwich")`;
# `se_method="sandwich"` is the standard error of `teffects aipw`, which
# accounts for the estimated nuisance models (the default influence-function
# standard error takes them as known and is 7% smaller in the simulation
# below, where the outcome model is wrong).
#
# ```stata
# teffects aipw (engagement_score i.n_of_reports i.gender i.role tenure ///
#     last_engagement_score department_score) (intervention <same>, logit), ate
# ```

# %%
dr = sp.aipw(df_x, "engagement_score", "intervention", X, cross_fit=False, trim=0, se_method="sandwich")
print("DR ATE:", dr.estimate)
ex5_9 = effect(dr)

# %% [markdown]
# ### Treatment is easy to model
#
# Simulated data (seed 123, n = 10,000; true ATE 2.006): the outcome is
# cubic in `x`, the propensity score logistic. Linear regression by arm is
# biased, the cubic regression, IPW and DR are not.
#
# ```stata
# regress y x if t == 0   // and t == 1, then predict for everybody
# regress y i.t##(c.x c.x#c.x#c.x)   // then margins r.t
# logit t x ; IPW ; teffects aipw (y x) (t x, logit)
# ```

# %%
def regression_ate(d, formula):
    m0 = sp.regress(formula, data=d.query("t==0"))
    m1 = sp.regress(formula, data=d.query("t==1"))
    return float(np.mean(np.asarray(m1.predict(d)) - np.asarray(m0.predict(d))))


def simulated_ates(d):
    cubic = sp.regress("y ~ t * (x + I(x**3))", data=d)
    cubic_ate = float(np.mean(np.asarray(cubic.predict(d.assign(t=1)))
                              - np.asarray(cubic.predict(d.assign(t=0)))))
    ipw_ = sp.ipw(d, "y", "t", ["x"], normalize=False, se_method="sandwich")
    dr_ = sp.aipw(d, "y", "t", ["x"], cross_fit=False, trim=0, se_method="sandwich")
    return dict(regression=regression_ate(d, "y ~ x"), cubic=cubic_ate, ipw=ipw_.estimate,
                dr=dr_.estimate), dr_


np.random.seed(123)
n = 10000
x = np.random.beta(1, 1, n).round(2) * 2
e = 1 / (1 + np.exp(-(1 + 1.5 * x)))
t = np.random.binomial(1, e)
y1_, y0_ = 1, 1 - 1 * x ** 3
y = t * y1_ + (1 - t) * y0_ + np.random.normal(0, 1, n)
df_easy_t = pd.DataFrame(dict(y=y, x=x, t=t))
save_sim(df_easy_t, "ch05_easy_t.csv")
print("True ATE:", np.mean(y1_ - y0_))
ates, dr_easy_t = simulated_ates(df_easy_t)
ex5_10 = scalars(**ates)
ex5_11 = effect(dr_easy_t)
print(ex5_10.params)

# %% [markdown]
# ### Outcome is easy to model
#
# The outcome is linear in `x`, the propensity score is not logistic-linear
# (seed 123; true ATE −1): regression and DR are right, IPW is not.

# %%
np.random.seed(123)
x = np.random.beta(1, 1, n).round(2) * 2
e = 1 / (1 + np.exp(-(2 * x - x ** 3)))
t = np.random.binomial(1, e)
y1_ = x
y0_ = y1_ + 1
y = t * y1_ + (1 - t) * y0_ + np.random.normal(0, 1, n)
df_easy_y = pd.DataFrame(dict(y=y, x=x, t=t))
save_sim(df_easy_y, "ch05_easy_y.csv")
print("True ATE:", np.mean(y1_ - y0_))
ates, dr_easy_y = simulated_ates(df_easy_y)
ex5_12 = scalars(**ates)
ex5_13 = effect(dr_easy_y)
print(ex5_12.params)

# %% [markdown]
# ## Generalised propensity score for a continuous treatment
#
# The interest rate is the treatment, loan duration the outcome. The
# generalised propensity score is the normal density of the interest rate
# around its prediction from `ml_1` and `ml_2` (with the standard deviation
# of the residuals, divisor n); the outcome regression is weighted by its
# inverse, or by the stabilised weight (the marginal density over the
# conditional one).
#
# ```stata
# regress duration interest
# regress interest ml_1 ml_2
# predict double xb ; predict double e, resid
# gen double gps = normalden(interest, xb, sd_n(e))
# regress duration interest [aweight = 1/gps]
# regress duration interest [aweight = stabilizer/gps]
# ```

# %%
df_cont_t = read("interest_rate.csv")
ex5_14 = sp.regress("duration ~ interest", data=df_cont_t)
print(ex5_14.summary())
model_t = sp.regress("interest ~ ml_1 + ml_2", data=df_cont_t)
ex5_15 = model_t
resid_t = np.asarray(model_t.residuals())
gps = norm(loc=np.asarray(model_t.fitted_values() if callable(getattr(model_t, "fitted_values", None))
                          else df_cont_t["interest"] - resid_t),
           scale=np.std(resid_t)).pdf(df_cont_t["interest"])
stabilizer = norm(loc=df_cont_t["interest"].mean(),
                  scale=np.std(df_cont_t["interest"] - df_cont_t["interest"].mean())).pdf(df_cont_t["interest"])
df_w = df_cont_t.assign(w=1 / gps, sw=stabilizer / gps)
ex5_16 = sp.regress("duration ~ interest", data=df_w, weights="w")
ex5_17 = sp.regress("duration ~ interest", data=df_w, weights="sw")
ex5_18 = scalars(sum_stable_weights=df_w["sw"].sum(), gps1=gps[0], gps2=gps[1])
print(ex5_16.params["interest"], ex5_17.params["interest"])
print("Effective Stable Weights Sample Size:", df_w["sw"].sum())

# %% [markdown]
# ## Key ideas: three ways to adjust
#
# Three groups with different treatment distributions (seed 1): the naive
# regression, the orthogonalised one and the GPS-weighted one.
#
# ```stata
# regress y t
# regress t x ; regress y x   (residuals + means) ; regress y_res t_res
# regress y t [aweight = w]
# ```

# %%
np.random.seed(1)
n = 100
df1 = pd.DataFrame(dict(x=1, t=np.random.beta(2.5, 1, n))).assign(y=lambda d: np.random.normal(d["x"] + d["t"], 0.1))
df2 = pd.DataFrame(dict(x=2, t=np.random.beta(1, 1, n))).assign(y=lambda d: np.random.normal(d["x"] + d["t"], 0.1))
df3 = pd.DataFrame(dict(x=3, t=np.random.beta(1, 2.5, n))).assign(y=lambda d: np.random.normal(d["x"] + d["t"], 0.1))
df_example = pd.concat([df1, df2, df3]).reset_index(drop=True).astype(float)
save_sim(df_example, "ch05_key_ideas.csv")
ex5_19 = sp.regress("y ~ t", data=df_example)
mt = sp.regress("t ~ x", data=df_example)
my = sp.regress("y ~ x", data=df_example)
df_ex_res = df_example.assign(t_res=np.asarray(mt.residuals()) + df_example["t"].mean(),
                              y_res=np.asarray(my.residuals()) + df_example["y"].mean())
ex5_20 = sp.regress("y_res ~ t_res", data=df_ex_res)
mt_res = np.asarray(mt.residuals())
gps_example = norm(loc=df_example["t"] - mt_res, scale=np.std(mt_res)).pdf(df_example["t"])
stab = norm(loc=df_example["t"].mean(), scale=np.std(df_example["t"] - df_example["t"].mean())).pdf(df_example["t"])
ex5_21 = sp.regress("y ~ t", data=df_example.assign(w=stab / gps_example), weights="w")
print(ex5_19.params["t"], ex5_20.params["t_res"], ex5_21.params["t"])
