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
# # Chapter 7 — Meta-Learners
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# The chapter builds CATE models out of ordinary prediction models: the
# T-learner (one outcome model per arm), the X-learner (imputed effects,
# blended by the propensity score), the S-learner (one model with the
# treatment as a feature) and the R-learner / Double ML (residual-on-residual
# regression). The book uses LightGBM as the base learner. LightGBM is not a
# dependency of this repository, and boosted trees have no Stata counterpart
# to check against, so here **every base learner is linear** (OLS, logit):
# the recipe of each learner is the book's, and every number can be checked
# against Stata 18. The data, the train/test split, the folds of the
# cross-fitting and the evaluation are the book's.
#
# Two pieces are left out: the 500-replication simulation of the S-learner's
# bias toward zero (it is about regularised trees, which a linear S-learner
# does not have) and the toy plots of the X-learner (illustrations of
# LightGBM fits). Gain curves use `sp.cate_gain_curve(normalize=False)` (see
# Chapter 6), not fklearn's relative curve.
#
# Original code for this chapter:
# [`07-Meta-Learners.ipynb`](original/causal-inference-in-python/07-Meta-Learners.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold
from cip_data import read, save_sim
from cipfit import effect, gain, scalars

# %% [markdown]
# ## T-learner
#
# Marketing e-mails and next month's page views. The model is trained on
# observational data where the e-mails were targeted, and evaluated on a
# randomised sample.
#
# ```stata
# regress next_mnth_pv age tenure ... health if train & mkt_email == 0   // m0
# regress next_mnth_pv age tenure ... health if train & mkt_email == 1   // m1
# ```

# %%
data_biased = read("email_obs_data.csv")
data_rnd = read("email_rnd_data.csv")
print(len(data_biased), len(data_rnd))

y = "next_mnth_pv"
T = "mkt_email"
X = list(data_rnd.drop(columns=[y, T]).columns)
fx = " + ".join(X)
train, test = data_biased, data_rnd

m0 = sp.regress(f"{y} ~ {fx}", data=train.query(f"{T}==0"))
m1 = sp.regress(f"{y} ~ {fx}", data=train.query(f"{T}==1"))
ex7_1, ex7_2 = m0, m1

# CATE scores are rounded to 1e-8 so that tied scores are the same in Python
# and Stata (see Chapter 6).
t_cate = np.round(np.asarray(m1.predict(test)) - np.asarray(m0.predict(test)), 8)
t_curve = sp.cate_gain_curve(test, t_cate, y=y, treat=T, normalize=False)
ex7_3, ex7_3_q = gain(t_curve)
print(t_curve.by_quantile)

# %% [markdown]
# ## X-learner
#
# A logit propensity score; outcome models per arm weighted by the inverse
# propensity of the arm; imputed effects τ̂₀ = μ̂₁(X) − Y for the untreated
# and τ̂₁ = Y − μ̂₀(X) for the treated, each regressed on X; and the CATE
# ê(x) μ̂τ₀(x) + (1 − ê(x)) μ̂τ₁(x).
#
# ```stata
# logit mkt_email age ... health if train
# predict double ps, pr
# regress next_mnth_pv age ... health [aweight = 1/(1-ps)] if train & mkt_email == 0
# ```

# %%
ps_model = sp.logit(f"{T} ~ {fx}", data=train, tol=1e-12)
ex7_4 = ps_model
ps_train = np.asarray(ps_model.predict(train))
train_w = train.assign(w=np.where(train[T] == 1, 1 / ps_train, 1 / (1 - ps_train)))
train_t0 = train_w.query(f"{T}==0")
train_t1 = train_w.query(f"{T}==1")

mx0 = sp.regress(f"{y} ~ {fx}", data=train_t0, weights="w")
mx1 = sp.regress(f"{y} ~ {fx}", data=train_t1, weights="w")
ex7_5, ex7_6 = mx0, mx1

tau_hat_0 = np.asarray(mx1.predict(train_t0)) - train_t0[y].to_numpy()
tau_hat_1 = train_t1[y].to_numpy() - np.asarray(mx0.predict(train_t1))
m_tau_0 = sp.regress(f"tau ~ {fx}", data=train_t0.assign(tau=tau_hat_0))
m_tau_1 = sp.regress(f"tau ~ {fx}", data=train_t1.assign(tau=tau_hat_1))
ex7_7, ex7_8 = m_tau_0, m_tau_1

ps_test = np.asarray(ps_model.predict(test))
x_cate = np.round(ps_test * np.asarray(m_tau_0.predict(test))
                  + (1 - ps_test) * np.asarray(m_tau_1.predict(test)), 8)
x_curve = sp.cate_gain_curve(test, x_cate, y=y, treat=T, normalize=False)
ex7_9, ex7_9_q = gain(x_curve)
print(x_curve.by_quantile)

# %% [markdown]
# ## S-learner with a continuous treatment
#
# Restaurant sales and discounts (2016–2017 to train, 2018 to test). A
# single model of sales on the covariates and the discount — here quadratic
# in the discount and interacted with every covariate, so the effect can
# vary — predicts sales on a grid of discounts 0, 10, …, 40 for every
# restaurant-day; the CATE is the slope of the predictions on the grid.
#
# ```stata
# regress sales (i.month i.weekday i.hol competitors_price)##c.discounts ///
#     (i.month i.weekday i.hol competitors_price)#c.discounts#c.discounts if train
# foreach d in 0 10 20 30 40 { ... predict double s`d' ... }
# gen double cate = (-20*s0 - 10*s10 + 10*s30 + 20*s40)/1000
# ```

# %%
data_cont = read("discount_data.csv")
train = data_cont.query("day<'2018-01-01'")
test = data_cont.query("day>='2018-01-01'")

Xc = "C(month) + C(weekday) + is_holiday + competitors_price"
s_learner = sp.regress(f"sales ~ ({Xc}) * (discounts + I(discounts**2))", data=train)

grid = np.array([0, 10, 20, 30, 40])
s_hat = np.column_stack([np.asarray(s_learner.predict(test.assign(discounts=d))) for d in grid])
gc = grid - grid.mean()
s_cate = np.round(s_hat @ gc / (gc ** 2).sum(), 8)   # cov(sales_hat, d) / var(d)
ex7_10 = scalars(mean=s_cate.mean(), sd=s_cate.std(ddof=1), min=s_cate.min(), max=s_cate.max())
s_curve = sp.cate_gain_curve(test, s_cate, y="sales", treat="discounts", normalize=False)
ex7_11, ex7_11_q = gain(s_curve)
print(s_curve.by_quantile)

days = ["2018-12-25", "2018-01-01", "2018-06-01", "2018-06-18"]
sel = ((test["rest_id"] == 2) & test["day"].isin(days)).to_numpy()
plt.figure(figsize=(10, 4))
for row, day in zip(s_hat[sel], test.loc[sel, "day"]):
    plt.plot(grid, row, label=day)
plt.xlabel("discounts")
plt.ylabel("sales_hat")
plt.legend()
plt.show()

# %% [markdown]
# ## R-learner and Double ML
#
# Residualise the discount and sales on the covariates with 5-fold
# cross-fitting (`cross_val_predict(cv=5)`: consecutive folds, no shuffling)
# and regress residual on residual without a constant. `sp.dml` with the same
# folds and linear nuisance models gives the same coefficient; its standard
# error is the heteroskedasticity-robust HC0 one.
#
# The CATE model regresses y_res/t_res on the covariates with weights t_res².
#
# ```stata
# * folds: consecutive blocks, the first mod(N,5) one row longer
# forvalues k = 1/5 {
#     regress discounts i.month i.weekday i.hol competitors_price if fold != `k'
#     predict double th, xb
#     replace t_res = discounts - th if fold == `k'
#     ...
# }
# regress y_res t_res, noconstant
# regress y_star i.month i.weekday i.hol competitors_price [aweight = t_res^2]
# ```

# %%
folds = np.empty(len(train), dtype=int)
for k, (_, idx) in enumerate(KFold(5).split(train)):
    folds[idx] = k
Xd = pd.get_dummies(train[["month", "weekday"]].astype("category"), drop_first=True, dtype=float)
Xd = Xd.assign(is_holiday=train["is_holiday"].astype(float), competitors_price=train["competitors_price"])
dml_data = pd.concat([train[["sales", "discounts"]], Xd], axis=1)
dml = sp.dml(dml_data, y="sales", d="discounts", X=list(Xd.columns),
             model_y=LinearRegression(), model_d=LinearRegression(), fold_indices=folds)
ex7_12 = effect(dml, "discounts")
print(dml.summary())


def cross_fit(model_cols, target):
    pred = np.empty(len(train))
    for k in range(5):
        fit = LinearRegression().fit(model_cols[folds != k], target[folds != k])
        pred[folds == k] = fit.predict(model_cols[folds == k])
    return target - pred


t_res = cross_fit(Xd.to_numpy(), train["discounts"].to_numpy())
y_res = cross_fit(Xd.to_numpy(), train["sales"].to_numpy())
ex7_13 = sp.regress("y_res ~ t_res - 1", data=pd.DataFrame(dict(y_res=y_res, t_res=t_res)))
print(ex7_13.summary())

r_data = train.assign(y_star=y_res / t_res, w=t_res ** 2)
cate_model = sp.regress(f"y_star ~ {Xc}", data=r_data, weights="w")
ex7_14 = cate_model
r_cate = np.round(np.asarray(cate_model.predict(test)), 8)
r_curve = sp.cate_gain_curve(test, r_cate, y="sales", treat="discounts", normalize=False)
ex7_15, ex7_15_q = gain(r_curve)
print(r_curve.by_quantile)

fig, ax = plt.subplots(figsize=(10, 4))
size = len(test)
ate = sp.regress("sales ~ discounts", data=test).params["discounts"]
for name, res in [("S-learner", s_curve), ("R-learner", r_curve)]:
    c = res.curve
    ax.plot(c["n"] / size, (c["cumulative_effect"] - ate) * c["n"] / size, label=name)
ax.hlines(0, 0, 1, linestyle="--", color="black")
ax.set_title("Cumulative gain (normalised), test set")
ax.legend()
plt.show()

# %% [markdown]
# ### The R-learner on simulated data
#
# The effect of t on y is 1 + x_h, x_h ∈ {1, 2, 3}; x_c confounds through
# cubic terms. Nuisance models: t on (x_c, x_c², x_c³), y on the same plus
# x_h dummies, 10-fold cross-fitting. Regressing y_res on t_res gives the
# average effect; the weighted average of y_res/t_res within each x_h, with
# weights t_res², gives the CATE (≈ 2, 3, 4). The draws are saved for Stata.

# %%
np.random.seed(123)
n = 5000
x_h = np.random.randint(1, 4, n)
x_c = np.random.uniform(-1, 1, n)
t = np.random.normal(10 + 1 * x_c + 3 * x_c ** 2 + x_c ** 3, 0.3)
yy = np.random.normal(t + x_h * t - 5 * x_c - x_c ** 2 - x_c ** 3, 0.3)
df_sim = pd.DataFrame(dict(x_h=x_h, x_c=x_c, t=t, y=yy))
save_sim(df_sim, "ch07_rlearner.csv")

sim_folds = np.empty(n, dtype=int)
for k, (_, idx) in enumerate(KFold(10).split(df_sim)):
    sim_folds[idx] = k
poly = np.column_stack([x_c, x_c ** 2, x_c ** 3])
hd = pd.get_dummies(df_sim["x_h"].astype("category"), drop_first=True, dtype=float).to_numpy()


def cross_fit_sim(Z, target):
    pred = np.empty(n)
    for k in range(10):
        fit = LinearRegression().fit(Z[sim_folds != k], target[sim_folds != k])
        pred[sim_folds == k] = fit.predict(Z[sim_folds == k])
    return target - pred


df_res = df_sim.assign(t_res=cross_fit_sim(poly, t),
                       y_res=cross_fit_sim(np.column_stack([poly, hd]), yy))
ex7_16 = sp.regress("y_res ~ t_res", data=df_res)
print("ATE:", ex7_16.params["t_res"])

df_star = df_res.assign(y_star=df_res["y_res"] / df_res["t_res"], weight=df_res["t_res"] ** 2)
cates = {f"x_h{x}": np.average(df_star.query(f"x_h=={x}")["y_star"],
                               weights=df_star.query(f"x_h=={x}")["weight"])
         for x in range(1, 4)}
for k, v in cates.items():
    print("CATE", k, v)
ex7_17 = scalars(**cates)

plt.figure(figsize=(10, 6))
for x in range(1, 4):
    d = df_star.query(f"x_h=={x}")
    plt.scatter(d["t_res"], d["y_star"], s=1 + 100 * d["weight"] / df_star["weight"].max(),
                alpha=0.4, label=f"x_h={x}")
    plt.hlines(cates[f"x_h{x}"], -1, 1)
plt.ylim(-1, 8)
plt.legend()
plt.show()
