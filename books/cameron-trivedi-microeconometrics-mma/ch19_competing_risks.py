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
# # Chapter 19 — Models of Multiple Hazards: competing risks
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 19.4 (`mma19p1comprisks.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch19.do`](stata/ch19.do).
#
# Unemployment spells end in one of three ways: reemployment in a full-time
# job (`censor1`), a part-time job (`censor2`) or a job of unknown type
# (`censor3`); other spells are censored. With independent competing risks
# each cause-specific hazard is estimated by treating the other exits as
# censored (Table 19.1): exponential, Weibull, Weibull with inverse-Gaussian
# frailty and Cox models, one per risk. The book's exponential models with
# inverse-Gaussian frailty are commented out of its program (they did not
# converge) and are not repeated.
#
# Original code for this chapter:
# [`mma19p1comprisks.do`](original/mma19p1comprisks.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.optimize import brentq
from mma_data import read
from mma_duration import hazard_form, ph_ml
from mmafit import Fit, scalars

ema = read("ema1996.dta").rename(columns={"reprate": "RR", "disrate": "DR", "ui": "UI", "logwage": "LOGWAGE"})
ema["RRUI"], ema["DRUI"] = ema.RR * ema.UI, ema.DR * ema.UI
XLIST = ("RR DR UI RRUI DRUI LOGWAGE tenure slack abolpos explose stateur houshead married female child "
         "ychild nonwhite age schlt12 schgt12 smsa bluecoll mining constr transp trade fire services pubadmin "
         "year85 year87 year89 midatl encen wncen southatl escen wscen mountain pacific").split()
n = len(ema)
X = np.column_stack([ema[XLIST].to_numpy(float), np.ones(n)])
t = ema.spell.to_numpy(float)
print(ema[["censor1", "censor2", "censor3", "censor4"]].mean().round(4))

# %% [markdown]
# ## Table 19.1 — exponential and Weibull cause-specific hazards
#
# `sp.survreg` (accelerated failure time) converted to the hazard form of
# `streg, nohr`, robust standard errors.

# %%
for r in (1, 2, 3):
    ev = f"censor{r}"
    a = sp.survreg(data=ema, duration="spell", event=ev, x=XLIST, dist="exponential", robust="robust")
    globals()[f"ex19_4_exponential_r{r}"], _ = hazard_form(a, XLIST, n, weibull=False)
    globals()[f"ex19_4_exponential_r{r}_ll"] = a.model_info["ll_log_time"]
    w = sp.survreg(data=ema, duration="spell", event=ev, x=XLIST, dist="weibull", robust="robust")
    fit, (lnp, lnp_se) = hazard_form(w, XLIST, n, weibull=True)
    globals()[f"ex19_4_weibull_r{r}"] = fit
    globals()[f"ex19_4_weibull_r{r}_aux"] = scalars(ln_p=lnp, se_ln_p=lnp_se)
    globals()[f"ex19_4_weibull_r{r}_ll"] = w.model_info["ll_log_time"]
KEY = ["RR", "DR", "UI", "RRUI", "DRUI", "LOGWAGE", "tenure"]
print(pd.DataFrame({f"{m} risk {r}": globals()[f"ex19_4_{m}_r{r}"].params[KEY]
                    for m in ("exponential", "weibull") for r in (1, 2, 3)}).round(3))

# %% [markdown]
# ## Table 19.1 — Weibull with inverse-Gaussian frailty
#
# StatsPAI's `survreg` offers gamma frailty only, so this likelihood,
# $S(t) = \exp\{(1 - \sqrt{1 + 2\theta e^{x'\beta} t^p})/\theta\}$, is
# maximized by hand (`mma_duration.ph_ml`), starting from the Weibull fit.

# %%
for r in (1, 2, 3):
    d = ema[f"censor{r}"].to_numpy(float)
    wb = globals()[f"ex19_4_weibull_r{r}"].params[XLIST + ["_cons"]].to_numpy()
    start = np.append(wb, [globals()[f"ex19_4_weibull_r{r}_aux"].params["ln_p"], 0.0])
    f = ph_ml(t, d, X, XLIST + ["_cons"], weibull=True, frailty="invgauss", start=start)
    globals()[f"ex19_4_weibull_ig_r{r}"] = f.fit
    globals()[f"ex19_4_weibull_ig_r{r}_aux"] = f.aux()
    globals()[f"ex19_4_weibull_ig_r{r}_ll"] = f.ll
print(pd.DataFrame({f"risk {r}": globals()[f"ex19_4_weibull_ig_r{r}"].params[KEY] for r in (1, 2, 3)}).round(3))
print(pd.DataFrame({f"risk {r}": globals()[f"ex19_4_weibull_ig_r{r}_aux"].params for r in (1, 2, 3)}).round(4))

# %% [markdown]
# ## Table 19.1 — Cox models, and Figures 19.1–19.2
#
# Stata's `stcox` uses Breslow's method for ties and, with `robust`, the
# $N/(N-1)$ factor (`ssc="stata"`). The baseline cumulative hazard
# ($x = 0$, Breslow) of each risk is compared at a few durations. Stata's
# `basesurv()` is not $\exp(-H_0)$, which `baseline_hazard()` reports, but
# the Kalbfleisch–Prentice product $\prod_{t_j \le t} \alpha_j$, where
# $\alpha_j$ solves $\sum_{i \in D_j} \theta_i / (1 - \alpha_j^{\theta_i}) =
# \sum_{i \in R_j} \theta_i$, $\theta_i = e^{x_i'\beta}$; it is computed by
# hand below.

# %%
def kp_baseline_survival(beta, event):
    """Kalbfleisch-Prentice baseline survivor at x = 0 (Stata's basesurv)."""
    theta = np.exp(ema[XLIST].to_numpy(float) @ beta)
    ev = ema[event].to_numpy() == 1
    times = np.unique(t[ev])
    alpha = []
    for tj in times:
        risk = theta[t >= tj].sum()
        dj = theta[ev & (t == tj)]
        if len(dj) == 1:
            alpha.append((1 - dj[0] / risk) ** (1 / dj[0]))
        else:
            alpha.append(brentq(lambda a: np.sum(dj / (1 - a ** dj)) - risk, 1e-300, 1 - 1e-15, xtol=1e-15))
    return pd.Series(np.cumprod(alpha), index=times)


TIMES = [1, 2, 5, 10, 20, 28]
curves = {}
for r in (1, 2, 3):
    c = sp.cox(data=ema, duration="spell", event=f"censor{r}", x=XLIST, ties="breslow", robust="robust",
               ssc="stata", hazard_ratio=False)
    globals()[f"ex19_4_cox_r{r}"] = Fit(c.params[XLIST], c.std_errors[XLIST], n)
    globals()[f"ex19_4_cox_r{r}_ll"] = c.diagnostics["Log-likelihood"]
    bh = c.baseline_hazard().set_index("time")
    curves[r] = bh
    step = bh.reindex(np.union1d(bh.index, TIMES)).ffill()
    globals()[f"ex19_4_cox_r{r}_basechazard"] = scalars(**{f"t{s}": step.baseline_cumhaz[s] for s in TIMES})
    kp = kp_baseline_survival(c.params[XLIST].to_numpy(), f"censor{r}")
    kp = kp.reindex(np.union1d(kp.index, TIMES)).ffill().fillna(1.0)
    globals()[f"ex19_4_cox_r{r}_basesurv"] = scalars(**{f"t{s}": kp[s] for s in TIMES})
    print(f"risk {r}: baseline survivor, Kalbfleisch-Prentice vs exp(-H0)")
    print(pd.DataFrame({"K-P": kp[TIMES], "exp(-H0)": step.baseline_survival[TIMES]}).round(4).T)
print(pd.DataFrame({f"risk {r}": globals()[f"ex19_4_cox_r{r}"].params[KEY] for r in (1, 2, 3)}).round(3))

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for r, lab in zip((1, 2, 3), ["full-time job", "part-time job", "unknown job"]):
    axes[0].step(curves[r].index, curves[r].baseline_survival, where="post", label=f"risk {r} ({lab})")
    axes[1].step(curves[r].index, curves[r].baseline_cumhaz, where="post", label=f"risk {r} ({lab})")
axes[0].set_title("Baseline survival functions")
axes[1].set_title("Baseline cumulative hazards")
axes[1].legend()
plt.tight_layout()
