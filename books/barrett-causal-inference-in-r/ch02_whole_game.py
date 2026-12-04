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
# # Chapter 2 — The whole game: mosquito nets and malaria
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 2,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# The chapter runs a whole causal analysis on the simulated `net_data` of the
# causalworkshop package: an unadjusted difference, a propensity score model,
# ATE weights, a weighted outcome model, a bootstrap confidence interval and a
# sensitivity analysis for an unmeasured confounder.
#
# Original code for this chapter:
# [`02-whole-game.qmd`](original/chapters/02-whole-game.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cir_data import load, sim_path
from cirfit import q7, scalars

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

net = load("net_data")
net["net"] = net["net_num"].astype(float)  # TRUE/FALSE in R
print(net.head())

# %% [markdown]
# ## The unadjusted difference
#
# ```stata
# tabstat malaria_risk, by(net) stat(mean)
# regress malaria_risk net
# ```

# %%
means = net.groupby("net")["malaria_risk"].mean()
print(means)
ex2_1 = scalars(no_net=means[0.0], net=means[1.0])
ex2_2 = sp.regress("malaria_risk ~ net", data=net)
print(ex2_2.summary())

# %% [markdown]
# ## The propensity score and ATE weights
#
# `glm(net ~ income + health + temperature, family = binomial())`, then
# `propensity::wt_ate(.fitted, net)`, which is `sp.ps_weights(ps, net, "ATE")`.
#
# ```stata
# logit net income health temperature
# predict double ps, pr
# gen double wts = cond(net, 1/ps, 1/(1 - ps))
# ```

# %%
ex2_3 = sp.logit("net ~ income + health + temperature", data=net)
print(ex2_3.summary())
net["ps"] = ex2_3.predict(net)
net["wts"] = np.asarray(sp.ps_weights(net["ps"].to_numpy(), net["net"].to_numpy(), "ATE"))
print(net[["net", "ps", "wts"]].head(6))
ex2_3_wts = scalars(ps1=net["ps"].iloc[0], wts1=net["wts"].iloc[0], mean=net["wts"].mean(),
                    min=net["wts"].min(), max=net["wts"].max(), sum=net["wts"].sum())

# %%
fig, ax = plt.subplots(figsize=(7, 3.5))
for v, c in [(0, "C0"), (1, "C1")]:
    s = net[net["net"] == v]
    ax.hist(s["ps"], bins=50, alpha=0.5, color=c, label=f"net = {v}")
    ax.hist(s["ps"], bins=50, weights=s["wts"], histtype="step", color=c)
ax.set_xlabel("propensity score"); ax.legend()
plt.show()

# %% [markdown]
# Balance after weighting (the book's Love plot uses `halfmoon::tidy_smd`;
# `sp.balance_diagnostics` reports the same standardized differences, shown
# but not compared).

# %%
print(sp.balance_diagnostics(net, "net", ["income", "health", "temperature"],
                             weights=net["wts"].to_numpy()).table)

# %% [markdown]
# ## The weighted outcome model
#
# `lm(malaria_risk ~ net, weights = wts)`: classical weighted least squares.
#
# ```stata
# regress malaria_risk net [aweight = wts]
# ```

# %%
ex2_4 = sp.regress("malaria_risk ~ net", data=net, weights="wts")
print(ex2_4.summary())
ci = ex2_4.conf_int().loc["net"]
ex2_4_ci = scalars(lower=ci.iloc[0], upper=ci.iloc[1])
print("estimate and 95% CI:", round(ex2_4.params["net"], 1), ci.round(1).tolist())

# %% [markdown]
# ## A bootstrap confidence interval
#
# The book refits the propensity model and the weighted regression on 1,000
# bootstrap resamples (`rsample::bootstraps`) and reports the bootstrap-t
# interval (`rsample::int_t`):
#
# $$\hat\theta - q_{1-\alpha/2}\,\widehat{se},\quad \hat\theta - q_{\alpha/2}\,\widehat{se},$$
#
# with $q$ the type-7 quantiles of $(\theta^*_b - \hat\theta)/se^*_b$; its
# `.estimate` is the mean of the resampled estimates. The resamples are drawn
# here with NumPy and written to the cache, so the do-file refits the same
# 1,000 resamples (R's draws differ, so the book's interval, −13.4 to −11.6,
# differs slightly).

# %%
rng = np.random.default_rng(20251203)
n, B = len(net), 1000
idx = rng.integers(0, n, size=(B, n))
counts = np.stack([np.bincount(i, minlength=n) for i in idx], axis=1)
pd.DataFrame(counts, columns=[f"c{b}" for b in range(1, B + 1)]).to_csv(sim_path("ch02_boot"), index=False)


def fit_ipw(df):
    ps = sp.logit("net ~ income + health + temperature", data=df).predict(df)
    df = df.assign(wts=np.asarray(sp.ps_weights(np.asarray(ps), df["net"].to_numpy(), "ATE")))
    m = sp.regress("malaria_risk ~ net", data=df, weights="wts")
    return m.params["net"], m.std_errors["net"]


boot = np.array([fit_ipw(net.iloc[i].reset_index(drop=True)) for i in idx])
theta, se = ex2_4.params["net"], ex2_4.std_errors["net"]
z = (boot[:, 0] - theta) / boot[:, 1]
ci_t = theta - np.array([q7(z, 0.975), q7(z, 0.025)]) * se
ex2_5 = scalars(lower=ci_t[0], estimate=boot[:, 0].mean(), upper=ci_t[1])
print("bootstrap-t interval:", ci_t, "mean of resampled estimates:", boot[:, 0].mean())

# %%
plt.figure(figsize=(6, 3))
plt.hist(boot[:, 0], bins=30)
plt.xlabel("bootstrapped ATE")
plt.show()

# %% [markdown]
# ## Sensitivity analysis
#
# `tipr::tip_coef(upper, exposure_confounder_effect = 1:5)`: how strongly a
# confounder whose standardized mean differs by 1–5 between the arms must
# affect the outcome to move the upper bound to 0, and
# `tipr::adjust_coef_with_binary(...)`: the estimate and bounds after a binary
# confounder with prevalence 0.26 / 0.05 and effect −10: `sp.confounder_tip`
# and `sp.confounder_adjust` (tipr's `tip_coef` and `adjust_coef_with_binary`).
#
# ```stata
# * tip: gamma = upper / delta;  adjust: b - (p1 - p0) * gamma
# ```

# %%
tips = sp.confounder_tip(ci_t[1], exposure_confounder_effect=np.arange(1, 6))
print(tips)
ex2_6 = scalars(**{f"d{j}": v for j, v in enumerate(tips["confounder_outcome_effect"], start=1)})
adj = sp.confounder_adjust(np.array([boot[:, 0].mean(), ci_t[0], ci_t[1]]), exposed_prev=0.26,
                           unexposed_prev=0.05, confounder_outcome_effect=-10)
print(adj)
ex2_7 = scalars(estimate=adj["effect_adjusted"].iloc[0], lower=adj["effect_adjusted"].iloc[1],
                upper=adj["effect_adjusted"].iloc[2])
