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
# # Chapter 10 — Geo and Switchback Experiments
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# Designing experiments when there are few units: a sample-size rule for a
# geo experiment; choosing treatment geos whose synthetic control (with an
# intercept) tracks the national average, and a synthetic control of the
# rest; then switchback experiments, where one unit flips between
# treatment and control over time and effects carry over: a regression on
# lags of the treatment, the IPW estimator, and the variance of the
# optimal design.
#
# The book's synthetic controls use cvxpy with a loose tolerance
# (`eps_abs=1`); here the same problem (weights ≥ 0 summing to one, free
# intercept) is solved exactly by `sp.synth` on data demeaned over time,
# which removes the intercept, with weights rounded to three decimals as
# Stata's `synth` reports them. The search over 1,000 random draws of
# treatment geos and the simulations of the switchback designs are left
# out (Monte Carlo on NumPy draws, with no Stata counterpart).
#
# Original code for this chapter:
# [`10-Geo-and-Switchback-Experiments.ipynb`](original/causal-inference-in-python/10-Geo-and-Switchback-Experiments.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from numpy.lib.stride_tricks import sliding_window_view
from cip_data import read
from cipfit import scalars

# %% [markdown]
# ## Geo experiments
#
# Sample size: 16 σ² / δ², with σ² the variance of the city means and δ
# 5% of the average daily downloads.

# %%
df = read("online_mkt.csv").query("post==0")
detectable_diff = df["app_download"].mean() * 0.05
sigma_2 = df.groupby("city")["app_download"].mean().var()
n = np.ceil((sigma_2 * 16) / detectable_diff ** 2)
ex10_1 = scalars(detectable_diff=detectable_diff, sigma_2=sigma_2, n=n)
print(n)

# %% [markdown]
# The target is the national average, the population-weighted mean of the
# cities. Five random cities are candidate treatment geos; the synthetic
# treatment keeps those with positive weight, and the synthetic control is
# fitted on the remaining cities.
#
# ```stata
# * y and every city demeaned over the 61 dates, then
# synth y y(1) ... y(61), trunit(99) trperiod(62) customV(<variances>)
# ```

# %%
df_piv = df.pivot(index="date", columns="city", values="app_download")
f = df.groupby("city")["population"].first() / df.groupby("city")["population"].first().sum()
y_avg = df_piv.dot(f)
geos = list(df_piv.columns)
n_tr = 5
np.random.seed(1)
rand_geos = np.random.choice(geos, n_tr, replace=False)
print(rand_geos)


def sc_intercept(cols):
    """Weights ≥ 0 summing to 1 and a free intercept: least squares of y_avg on
    df_piv[cols] after demeaning both over time; weights rounded as synth does."""
    X = df_piv[cols] - df_piv[cols].mean()
    y = y_avg - y_avg.mean()
    X.index = range(1, len(X) + 1)
    long = X.assign(_target=y.to_numpy()).rename_axis("time").reset_index().melt(
        id_vars="time", var_name="unit", value_name="y")
    last = len(X) + 1
    long = pd.concat([long, pd.DataFrame({"time": last, "unit": long["unit"].unique(), "y": 0.0})])
    res = sp.synth(long, outcome="y", unit="unit", time="time", treated_unit="_target",
                   treatment_time=last, special_predictors=[("y", t, "mean") for t in range(1, last)],
                   v_method="equal", standardize_predictors=False, placebo=False)
    w = res.model_info["weights"].set_index("unit")["weight"].reindex(cols).fillna(0.0).round(3)
    intercept = y_avg.mean() - df_piv[cols].mean() @ w
    return w, intercept


w_tr, a_tr = sc_intercept(sorted(rand_geos))
st_geos = list(w_tr[w_tr > 0].index)
remaining = [g for g in geos if g not in st_geos]
w_co, a_co = sc_intercept(remaining)
sc_geos = list(w_co[w_co > 0].index)
print("treatment:", st_geos, " control:", sc_geos)
ex10_2 = scalars(**{f"w_{g}": v for g, v in w_tr[w_tr > 0].items()}, intercept=a_tr)
ex10_3 = scalars(**{f"w_{g}": v for g, v in w_co[w_co > 0].items()}, intercept=a_co)

plt.figure(figsize=(10, 4))
plt.plot(pd.to_datetime(y_avg.index), y_avg, label="Average")
plt.plot(pd.to_datetime(y_avg.index), df_piv[remaining] @ w_co + a_co, label="sc", ls=":")
plt.plot(pd.to_datetime(y_avg.index), df_piv[sorted(rand_geos)] @ w_tr + a_tr, label="st")
plt.legend()
plt.show()

# %% [markdown]
# ## Switchback experiments
#
# Delivery times, with the treatment re-randomised every period. The effect
# of being treated for the last m + 1 periods is the sum of the lag
# coefficients; the book's standard error adds the squared standard errors
# (it ignores their covariances).
#
# ```stata
# tsset t
# regress delivery_time L(0/6).d
# ```

# %%
sb = read("sb_exp_every.csv")
df_lags = sb.assign(**{f"d_l{l}": sb["d"].shift(l) for l in range(7)})
lags = [f"d_l{l}" for l in range(7)]
model = sp.regress("delivery_time ~ " + "+".join(lags), data=df_lags)
ex10_4 = model
print(model.summary())

tau_all = model.params[lags].sum()
se_all = np.sqrt((model.std_errors[lags] ** 2).sum())
tau_3 = model.params[lags[:3]].sum()
se_3 = np.sqrt((model.std_errors[lags[:3]] ** 2).sum())
print("tau_m:", tau_all, "95% CI:", [tau_all - 1.96 * se_all, tau_all + 1.96 * se_all])
print("lags 0-2:", tau_3, "95% CI:", [tau_3 - 1.96 * se_3, tau_3 + 1.96 * se_3])
ex10_5 = scalars(tau_all=tau_all, se_all=se_all, tau_012=tau_3, se_012=se_3)

# %% [markdown]
# ### IPW
#
# A period counts toward Y(1) when the last m + 1 treatments were all 1,
# weighted by the inverse probability of that path, p to the number of
# randomisation points in the window plus one (and likewise for Y(0)).
#
# ```stata
# gen double ipw = delivery_time*(all1/p^k - all0/(1-p)^k) if _n > m
# ```

# %%
def compute_p(rand_points, m, p=0.5):
    n_windows_last_m = np.concatenate([
        [np.nan] * m,
        np.diff(sliding_window_view(rand_points.cumsum(), m + 1), axis=1).sum(axis=1) + 1])
    return p ** n_windows_last_m


def last_m_d_equal(d_vec, d, m):
    return np.concatenate([[np.nan] * m, (sliding_window_view(d_vec, m + 1) == d).all(axis=1)])


def ipw_switchback(d, y, rand_points, m, p=0.5):
    p1 = compute_p(rand_points, m=m, p=p)
    p0 = compute_p(rand_points, m=m, p=1 - p)
    y1_rec = y * last_m_d_equal(d, 1, m) / p1
    y0_rec = y * last_m_d_equal(d, 0, m) / p0
    return np.mean((y1_rec - y0_rec)[m:])


tau_every = ipw_switchback(sb["d"].to_numpy(), sb["delivery_time"].to_numpy(),
                           np.ones(len(sb)) == 1, m=2, p=0.5)
print("IPW, every period:", tau_every)

# %% [markdown]
# ### The optimal design
#
# Randomise at period 1 and then every m periods from 2m + 1 on; the
# variance has a closed form over blocks of m periods.

# %%
df_opt = read("sb_exp_opt.csv")
rand_opt = df_opt["rand_points"].astype(str).eq("True").to_numpy()
tau_hat = ipw_switchback(df_opt["d"].to_numpy(), df_opt["delivery_time"].to_numpy(), rand_opt, m=2, p=0.5)


def var_opt_design(d_opt, y_opt, T, m):
    assert (T // m == T / m) & (T // m >= 4), "T must be divisible by m and T/m >= 4"
    y_m_blocks = np.vstack(np.hsplit(y_opt, int(T / m))).sum(axis=1)[1:]
    d_m_blocks = np.vstack(np.split(d_opt, int(T / m))[1:])[:, 0]
    return (8 * y_m_blocks[0] ** 2
            + (32 * y_m_blocks[1:-1] ** 2 * (np.diff(d_m_blocks) == 0)[:-1]).sum()
            + 8 * y_m_blocks[-1] ** 2) / (T - m) ** 2


se_hat = np.sqrt(var_opt_design(df_opt["d"].to_numpy(), df_opt["delivery_time"].to_numpy(), T=120, m=2))
print("tau:", tau_hat, " 95% CI:", [tau_hat - 1.96 * se_hat, tau_hat + 1.96 * se_hat])
ex10_6 = scalars(tau_every=tau_every, tau_opt=tau_hat, se_opt=se_hat)
