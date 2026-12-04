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
# # Chapter 4 — The Unreasonable Effectiveness of Linear Regression
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# A recommender A/B test, then the effect of credit limits on default and on
# spending: regression adjustment, Frisch–Waugh–Lovell, non-linear
# treatments, dummies and saturated models, fixed effects as de-meaning,
# omitted variable bias, and good and bad controls. Every `smf.ols` of the
# book is an `sp.regress` here.
#
# Original code for this chapter:
# [`04-The-Unreasonable-Effectiveness-of-Linear-Regression.ipynb`](original/causal-inference-in-python/04-The-Unreasonable-Effectiveness-of-Linear-Regression.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cip_data import read, save_sim
from cipfit import scalars

# %% [markdown]
# ## Regression in A/B tests
#
# ```stata
# encode recommender, gen(rec)
# regress watch_time i.rec
# ```

# %%
data = read("rec_ab_test.csv")
ex4_1 = sp.regress("watch_time ~ C(recommender)", data=data)
print(ex4_1.summary())
print(data.groupby("recommender")["watch_time"].mean())

# %% [markdown]
# ## Adjusting with regression
#
# ```stata
# regress default credit_limit
# regress default credit_limit wage credit_score1 credit_score2
# ```

# %%
risk_data = read("risk_data.csv")
ex4_2 = sp.regress("default ~ credit_limit", data=risk_data)
print(ex4_2.summary())
ex4_3 = sp.regress("default ~ credit_limit + wage + credit_score1 + credit_score2", data=risk_data)
print(ex4_3.summary())

# %% [markdown]
# The book also solves the normal equations with NumPy: the same
# coefficients.

# %%
X = risk_data[["credit_limit", "wage", "credit_score1", "credit_score2"]].assign(intercep=1)
beta = np.linalg.solve(X.T @ X, X.T @ risk_data["default"])
print(beta)

# %% [markdown]
# ## Frisch–Waugh–Lovell: debiasing and denoising
#
# The treatment residualised on the controls (plus its mean, for the
# plots), then the outcome residualised the same way.
#
# ```stata
# regress credit_limit wage credit_score1 credit_score2
# predict double credit_limit_res, resid
# replace credit_limit_res = credit_limit_res + mean(credit_limit)
# regress default credit_limit_res
# regress default wage credit_score1 credit_score2
# predict double default_res, resid   // + mean(default)
# regress default_res credit_limit_res
# ```

# %%
debiasing_model = sp.regress("credit_limit ~ wage + credit_score1 + credit_score2", data=risk_data)
ex4_4 = debiasing_model
risk_data_deb = risk_data.assign(
    credit_limit_res=np.asarray(debiasing_model.residuals()) + risk_data["credit_limit"].mean())
ex4_5 = sp.regress("default ~ credit_limit_res", data=risk_data_deb)
print(ex4_5.summary())

denoising_model = sp.regress("default ~ wage + credit_score1 + credit_score2", data=risk_data_deb)
ex4_6 = denoising_model
risk_data_denoise = risk_data_deb.assign(
    default_res=np.asarray(denoising_model.residuals()) + risk_data_deb["default"].mean())
ex4_7 = sp.regress("default_res ~ credit_limit_res", data=risk_data_denoise)
print(ex4_7.summary())

# %% [markdown]
# ### Standard error of the regression estimator
#
# The standard error of `wage` from the regression, and from the formula
# `σ(ε) / (σ(wage residual) √(n − 4))`.

# %%
model_wage_aux = sp.regress("wage ~ credit_score1 + credit_score2", data=risk_data)
se_formula = (np.std(denoising_model.residuals())
              / (np.std(model_wage_aux.residuals()) * np.sqrt(len(risk_data) - 4)))
ex4_8 = scalars(se_regression=denoising_model.std_errors["wage"], se_formula=se_formula)
print(ex4_8.params)

# %% [markdown]
# ## Positivity and extrapolation
#
# Two simulated data sets (seed 1, n = 1,000): one without overlap, where
# the treated all have positive `x`, and one with random treatment. The
# book fits `y ~ x` separately by arm; the draws are written to the cache.
#
# ```stata
# regress y x if t == 0     // and t == 1, in both data sets
# ```

# %%
np.random.seed(1)
n = 1000
x = np.random.normal(0, 1, n)
t = np.random.normal(x, 0.2, n) > 0
y = np.random.normal((1 - t) * x + t * (1 + x), 0.2)
df_no_pos = pd.DataFrame(dict(x=x, t=t.astype(int), y=y))

np.random.seed(1)
x = np.random.normal(0, 1, n)
t = np.random.binomial(1, 0.5, size=n)
y0 = x * (x < 0) + (x > 0) * 0
y = np.random.normal((1 - t) * y0 + t * (1 + x), 0.2)
df_pos = pd.DataFrame(dict(x=x, t=t.astype(int), y=y))
save_sim(df_no_pos, "ch04_no_pos.csv")
save_sim(df_pos, "ch04_pos.csv")

ex4_9 = sp.regress("y ~ x", data=df_no_pos.query("t==0"))
ex4_10 = sp.regress("y ~ x", data=df_no_pos.query("t==1"))
ex4_11 = sp.regress("y ~ x", data=df_pos.query("t==0"))
ex4_12 = sp.regress("y ~ x", data=df_pos.query("t==1"))

fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
for ax, d, (m0, m1), title in [(axes[0], df_no_pos, (ex4_9, ex4_10), "Dataset 1"),
                               (axes[1], df_pos, (ex4_11, ex4_12), "Dataset 2")]:
    ax.scatter(d.query("t==0")["x"], d.query("t==0")["y"], alpha=.3, label="T=0")
    ax.scatter(d.query("t==1")["x"], d.query("t==1")["y"], alpha=.3, label="T=1")
    xs = np.linspace(-3, 3)
    ax.plot(xs, m0.params["Intercept"] + m0.params["x"] * xs, color="C0")
    ax.plot(xs, m1.params["Intercept"] + m1.params["x"] * xs, color="C1")
    ax.set_title(title)
    ax.legend()
plt.show()

# %% [markdown]
# ## Non-linearities in linear regression
#
# Spending is concave in the credit limit: regress on `sqrt(credit_limit)`.
#
# ```stata
# gen double sqrt_cl = sqrt(credit_limit)
# regress spend sqrt_cl
# regress spend sqrt_cl wage
# ```

# %%
spend_data = read("spend_data.csv")
ex4_13 = sp.regress("spend ~ np.sqrt(credit_limit)", data=spend_data)
print(ex4_13.summary())
ex4_14 = sp.regress("spend ~ np.sqrt(credit_limit) + wage", data=spend_data)
print(ex4_14.summary())

# %% [markdown]
# Non-linear FWL: residualise `sqrt(credit_limit)` and `spend` on wage.
#
# ```stata
# regress sqrt_cl wage
# predict double cl_sqrt_deb, resid   // + mean(sqrt_cl)
# regress spend wage
# predict double spend_den, resid     // + mean(spend)
# regress spend_den cl_sqrt_deb
# ```

# %%
debias_spend_model = sp.regress("np.sqrt(credit_limit) ~ wage", data=spend_data)
denoise_spend_model = sp.regress("spend ~ wage", data=spend_data)
spend_data_deb = spend_data.assign(
    credit_limit_sqrt_deb=np.asarray(debias_spend_model.residuals()) + np.sqrt(spend_data["credit_limit"]).mean(),
    spend_den=np.asarray(denoise_spend_model.residuals()) + spend_data["spend"].mean())
ex4_15 = debias_spend_model
ex4_16 = sp.regress("spend_den ~ credit_limit_sqrt_deb", data=spend_data_deb)
print(ex4_16.summary())

# %% [markdown]
# ## Regression for dummies
#
# Credit limits were randomised within buckets of credit score 1.
#
# ```stata
# regress default credit_limit
# regress default credit_limit sb_200 sb_400 sb_600 sb_800 sb_1000
# regress default i.credit_score1_buckets credit_limit
# ```

# %%
risk_data_rnd = read("risk_data_rnd.csv")
ex4_17 = sp.regress("default ~ credit_limit", data=risk_data_rnd)
risk_data_dummies = risk_data_rnd.join(
    pd.get_dummies(risk_data_rnd["credit_score1_buckets"].astype(int), prefix="sb",
                   drop_first=True).astype(float))
ex4_18 = sp.regress("default ~ credit_limit + sb_200 + sb_400 + sb_600 + sb_800 + sb_1000",
                    data=risk_data_dummies)
print(ex4_18.summary())
ex4_19 = sp.regress("default ~ credit_limit + C(credit_score1_buckets)", data=risk_data_rnd)

# %% [markdown]
# ### Saturated regression model
#
# The slope of `credit_limit` within each bucket, its size-weighted
# average, and the fully interacted regression that gives the same slopes.
#
# ```stata
# regress default credit_limit if credit_score1_buckets == 0   // each bucket
# regress default i.credit_score1_buckets c.credit_limit c.credit_limit#i.credit_score1_buckets
# ```

# %%
buckets = sorted(risk_data_rnd["credit_score1_buckets"].unique())
slopes = {b: sp.regress("default ~ credit_limit", data=risk_data_rnd.query(f"credit_score1_buckets=={b}"))
          for b in buckets}
effect_by_group = pd.Series({b: m.params["credit_limit"] for b, m in slopes.items()})
group_size = risk_data_rnd.groupby("credit_score1_buckets").size()
ate = (effect_by_group * group_size).sum() / group_size.sum()
print(effect_by_group)
ex4_20 = scalars(**{f"b{int(b)}": v for b, v in effect_by_group.items()}, ate=ate)
ex4_21 = sp.regress("default ~ credit_limit * C(credit_score1_buckets)", data=risk_data_rnd)
print(ex4_21.summary())

# %% [markdown]
# ### Regression as a variance-weighted average
#
# Two groups with effects 1 and 2 and treatment variances 1 and 4 (seed
# 123): the size-weighted average of the group slopes is 1.33, the
# regression with a group dummy weights by variance and gives 1.63.
#
# ```stata
# regress y i.g t
# ```

# %%
np.random.seed(123)
t1 = np.random.normal(0, 1, size=1000)
df1 = pd.DataFrame(dict(t=t1, y=1 * t1, g=1))
t2 = np.random.normal(0, 2, size=500)
df2 = pd.DataFrame(dict(t=t2, y=2 * t2, g=2))
df_vw = pd.concat([df1, df2])
save_sim(df_vw, "ch04_variance_weights.csv")
eff = df_vw.groupby("g").apply(lambda d: sp.regress("y ~ t", data=d).params["t"])
sizes = df_vw.groupby("g").size()
ex4_22 = scalars(ate=(eff * sizes).sum() / sizes.sum())
ex4_23 = sp.regress("y ~ t + C(g)", data=df_vw)
print(ex4_23.params)

# %% [markdown]
# ### De-meaning and fixed effects
#
# ```stata
# regress credit_limit i.credit_score1_buckets
# egen double credit_limit_avg = mean(credit_limit), by(credit_score1_buckets)
# gen double cl_dm = credit_limit - credit_limit_avg
# regress default cl_dm
# regress default credit_limit credit_limit_avg
# ```

# %%
ex4_24 = sp.regress("credit_limit ~ C(credit_score1_buckets)", data=risk_data_rnd)
print(risk_data_rnd.groupby("credit_score1_buckets")["credit_limit"].mean())
risk_data_fe = risk_data_rnd.assign(
    credit_limit_avg=lambda d: d.groupby("credit_score1_buckets")["credit_limit"].transform("mean"))
ex4_25 = sp.regress("default ~ I(credit_limit - credit_limit_avg)", data=risk_data_fe)
ex4_26 = sp.regress("default ~ credit_limit + credit_limit_avg", data=risk_data_fe)
print(ex4_25.params, ex4_26.params)

# %% [markdown]
# ## Omitted variable bias
#
# The short regression's slope equals the long regression's plus the wage
# coefficient times the slope of wage on the credit limit.
#
# ```stata
# regress default credit_limit
# regress default credit_limit wage
# regress wage credit_limit
# ```

# %%
short_model = sp.regress("default ~ credit_limit", data=risk_data)
long_model = sp.regress("default ~ credit_limit + wage", data=risk_data)
omitted_model = sp.regress("wage ~ credit_limit", data=risk_data)
ex4_27 = long_model
ex4_28 = omitted_model
ex4_29 = scalars(short=short_model.params["credit_limit"],
                 ovb_formula=long_model.params["credit_limit"]
                 + long_model.params["wage"] * omitted_model.params["credit_limit"])
print(ex4_29.params)

# %% [markdown]
# ## Neutral controls
#
# ```stata
# regress default i.credit_score1_buckets credit_limit credit_score2
# regress spend sqrt_cl                               // spend_data_rnd
# regress spend i.credit_score1_buckets sqrt_cl
# ```

# %%
ex4_30 = sp.regress("default ~ credit_limit + C(credit_score1_buckets) + credit_score2", data=risk_data_rnd)
print(ex4_30.summary())
spend_data_rnd = read("spend_data_rnd.csv")
ex4_31 = sp.regress("spend ~ np.sqrt(credit_limit)", data=spend_data_rnd)
ex4_32 = sp.regress("spend ~ np.sqrt(credit_limit) + C(credit_score1_buckets)", data=spend_data_rnd)
print(ex4_31.summary())
print(ex4_32.summary())

# %% [markdown]
# ## Feature selection: a bias–variance trade-off
#
# A simulated data set (seed 123, n = 100) where `x1` is a strong
# confounder; dropping it leaves bias but a smaller variance.
#
# ```stata
# regress y t x1 x2 x3
# regress y t x2 x3
# ```

# %%
np.random.seed(123)
n = 100
(x1, x2, x3) = (np.random.normal(0, 1, n) for _ in range(3))
t = np.random.normal(10 * x1 + 5 * x2 + x3)
y = np.random.normal(0.05 * t + x1 + 5 * x2 + 10 * x3, 5)
df_fs = pd.DataFrame(dict(y=y, t=t, x1=x1, x2=x2, x3=x3))
save_sim(df_fs, "ch04_feature_selection.csv")
ex4_33 = sp.regress("y ~ t + x1 + x2 + x3", data=df_fs)
ex4_34 = sp.regress("y ~ t + x2 + x3", data=df_fs)
print(ex4_33.summary())
print(ex4_34.summary())
