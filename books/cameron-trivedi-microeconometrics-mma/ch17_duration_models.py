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
# # Chapter 17 — Models of Duration Data
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Chapter 17 (`mma17p1km.do`, `mma17p2kmextra.do`, `mma17p3weib.do`,
# `mma17p4duration.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch17.do`](stata/ch17.do).
#
# Stata's `sts gen` attaches to each observation the Kaplan–Meier survivor
# function, its confidence bounds, the Nelson–Aalen cumulative hazard and the
# hazard contribution $d_j/n_j$ at the observation's own time; the book
# summarizes those columns with `summarize`. The same columns are built here
# from `sp.survival.kaplan_meier`'s table, so the two runs compare the whole
# curves and the values at a few chosen times.
#
# Original code for this chapter: [`mma17p1km.do`](original/mma17p1km.do),
# [`mma17p2kmextra.do`](original/mma17p2kmextra.do),
# [`mma17p3weib.do`](original/mma17p3weib.do) and
# [`mma17p4duration.do`](original/mma17p4duration.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mma_duration import at_times, column_summary, hazard_form, sts_columns
from mmafit import Fit, scalars

# %% [markdown]
# ## 17.5.1 Figure 17.1 — Kennan's strike durations
#
# 566 contract strikes, all complete; `dur` is the length in days.

# %%
strk = read("strkdur.dta")
strk["fail"] = 1.0
print(strk.describe().T.round(3))
sk = sts_columns(strk, "dur", "fail")
for v in ["surv", "lbsurv", "ubsurv", "cumhaz", "haz"]:
    globals()[f"sec17_5_strike_{v}"] = column_summary(sk[v])
TIMES = [5, 10, 20, 50, 100, 200]
sec17_5_strike_s_at = at_times(strk, "dur", sk.surv, TIMES, "min")
sec17_5_strike_na_at = at_times(strk, "dur", sk.cumhaz, TIMES, "max")
print(pd.DataFrame({"S(t)": sec17_5_strike_s_at.params.values, "H(t)": sec17_5_strike_na_at.params.values},
                   index=TIMES).round(4))

order = np.argsort(strk.dur.to_numpy())
ax = pd.DataFrame({"K-M survivor": sk.surv.to_numpy()[order], "lower": sk.lbsurv.to_numpy()[order],
                   "upper": sk.ubsurv.to_numpy()[order]}, index=strk.dur.to_numpy()[order]
                  ).plot(drawstyle="steps-post", title="Strike duration: Kaplan-Meier survivor function")

# %% [markdown]
# The book also fits `stcox one` (a Cox model with a constant regressor) only
# to have `stcox` save the baseline survivor and cumulative hazard; they are
# the Kaplan–Meier and Nelson–Aalen estimates above, so it is not repeated.
#
# ## 17.5.1 Table 17.1 — a small example by hand
#
# 80 durations with censoring; the book computes the Nelson–Aalen and
# Kaplan–Meier estimates at the first three failure times by hand.

# %%
dur = [10] * 6 + [15] * 4 + [20] * 5 + [25] * 3 + [30] * 2 + [35] + [40] + [45] * 30 + [50] * 28
fail = [1] * 6 + [0] * 4 + [1] * 5 + [0] * 3 + [1] * 2 + [0] + [1] + [0] * 30 + [1] * 28
toy = pd.DataFrame({"duration": np.array(dur, float), "failed": np.array(fail, float)})
km_toy = sp.survival.kaplan_meier(toy, duration="duration", event="failed")
tab = km_toy.survival_table.set_index("time")
tab = tab[tab.n_event > 0]
tab["na"] = (tab.n_event / tab.n_risk).cumsum()
print(tab.round(4))
sec17_5_toy_km = scalars(**{f"s{int(t)}": v for t, v in tab.survival.items()},
                         **{f"se{int(t)}": v for t, v in tab.std_err.items() if t < 50})  # S(50) = 0: no s.e.
sec17_5_toy_na = scalars(**{f"h{int(t)}": v for t, v in tab.na.items()})
# stsum: time at risk, incidence rate and the median
risk = toy.duration.sum()
sec17_5_toy_stsum = scalars(time_at_risk=risk, incidence=toy.failed.sum() / risk,
                            median=float(km_toy.median_survival))
sec17_5_toy_byhand = scalars(cumhaz1=6 / 80, cumhaz2=6 / 80 + 5 / 70, cumhaz3=6 / 80 + 5 / 70 + 2 / 62,
                             surv1=1 - 6 / 80, surv2=(1 - 6 / 80) * (1 - 5 / 70),
                             surv3=(1 - 6 / 80) * (1 - 5 / 70) * (1 - 2 / 62))

# %% [markdown]
# ## 17.6 Figure 17.2 — the Weibull distribution
#
# $\gamma = 0.01$, $\alpha = 1.5$: density, survivor, hazard and cumulative
# hazard (`mma17p3weib.do`, a figure only).

# %%
t = 0.1 * np.arange(1, 801)
gam, alp = 0.01, 1.5
surv = np.exp(-gam * t ** alp)
ax = pd.DataFrame({"density": gam * alp * t ** (alp - 1) * surv, "survivor": surv,
                   "hazard": gam * alp * t ** (alp - 1), "cumulative hazard": -np.log(surv)}, index=t
                  ).plot(subplots=True, layout=(2, 2), figsize=(9, 6), legend=False, title=
                         ["density", "survivor", "hazard", "cumulative hazard"])

# %% [markdown]
# ## 17.11 — unemployment duration (Moffitt / McCall CPS displaced workers)
#
# 3,343 spells measured in two-week periods; `censor1 = 1` is reemployment in
# a full-time job. Table 17.7 is the Kaplan–Meier and Nelson–Aalen
# estimates, Figure 17.5 the curves by unemployment-insurance status.

# %%
ema = read("ema1996.dta")
es = sts_columns(ema, "spell", "censor1")
for v in ["surv", "lbsurv", "ubsurv", "cumhaz", "haz"]:
    globals()[f"sec17_11_km_{v}"] = column_summary(es[v])
STIMES = [1, 2, 3, 5, 10, 15, 20, 28]
sec17_11_km_s_at = at_times(ema, "spell", es.surv, STIMES, "min")
sec17_11_km_na_at = at_times(ema, "spell", es.cumhaz, STIMES, "max")
sec17_11_km_na_se_at = at_times(ema, "spell", es.na_se, STIMES, "max")
eu = sts_columns(ema, "spell", "censor1", group="ui")
for g in (0, 1):
    sel = ema.ui == g
    globals()[f"sec17_11_km_ui{g}_s_at"] = at_times(ema[sel], "spell", eu.surv[sel], STIMES, "min")
    globals()[f"sec17_11_km_ui{g}_na_at"] = at_times(ema[sel], "spell", eu.cumhaz[sel], STIMES, "max")
print(pd.DataFrame({"S(t)": sec17_11_km_s_at.params.values, "H(t)": sec17_11_km_na_at.params.values,
                    "S(t), UI": sec17_11_km_ui1_s_at.params.values,
                    "S(t), no UI": sec17_11_km_ui0_s_at.params.values}, index=STIMES).round(4))

# %% [markdown]
# ## 17.11 Table 17.6 — exponential, Weibull, Gompertz and Cox regressions
#
# Stata: `streg $xlist, nohr robust dist(...)` and `stcox $xlist, nohr
# robust`. `sp.survreg` fits the accelerated-failure-time form
# $\log T = x'\gamma + \sigma W$. For the exponential the hazard
# coefficients are $\beta = -\gamma$; for the Weibull $\beta = -\gamma/\sigma$
# with shape $p = 1/\sigma$, so the coefficients and the robust covariance
# are transformed by the delta method (exact for the sandwich at the MLE).
# StatsPAI has no Gompertz model, so its likelihood
# $\sum_i d_i(x_i'\beta + \gamma t_i) - e^{x_i'\beta}(e^{\gamma t_i} - 1)/\gamma$
# is maximized with scipy and given the same robust sandwich (with Stata's
# $N/(N-1)$). Stata's `stcox` handles ties by Breslow's method.

# %%
ema = ema.rename(columns={"reprate": "RR", "disrate": "DR", "ui": "UI", "logwage": "LOGWAGE"})
ema["RRUI"], ema["DRUI"] = ema.RR * ema.UI, ema.DR * ema.UI
XLIST = ("RR DR UI RRUI DRUI LOGWAGE tenure slack abolpos explose stateur houshead married female child "
         "ychild nonwhite age schlt12 schgt12 smsa bluecoll mining constr transp trade fire services pubadmin "
         "year85 year87 year89 midatl encen wncen southatl escen wscen mountain pacific").split()
n = len(ema)


exp_aft = sp.survreg(data=ema, duration="spell", event="censor1", x=XLIST, dist="exponential", robust="robust")
ex17_11_exponential, _ = hazard_form(exp_aft, XLIST, n, weibull=False)
ex17_11_exponential_ll = exp_aft.model_info["ll_log_time"]
wei_aft = sp.survreg(data=ema, duration="spell", event="censor1", x=XLIST, dist="weibull", robust="robust")
ex17_11_weibull, (lnp, lnp_se) = hazard_form(wei_aft, XLIST, n, weibull=True)
ex17_11_weibull_aux = scalars(ln_p=lnp, se_ln_p=lnp_se)
ex17_11_weibull_ll = wei_aft.model_info["ll_log_time"]

# %%
Xg = np.column_stack([ema[XLIST].to_numpy(float), np.ones(n)])
tg, dg = ema.spell.to_numpy(float), ema.censor1.to_numpy(float)


def gompertz_parts(theta):
    b, gm = theta[:-1], theta[-1]
    mu = np.exp(Xg @ b)
    e = np.exp(gm * tg)
    G = (e - 1) / gm
    G1 = tg * e / gm - (e - 1) / gm ** 2
    G2 = tg ** 2 * e / gm - 2 * tg * e / gm ** 2 + 2 * (e - 1) / gm ** 3
    return mu, G, G1, G2


def gompertz_negll(theta):
    mu, G, _, _ = gompertz_parts(theta)
    return -np.sum(dg * (Xg @ theta[:-1] + theta[-1] * tg) - mu * G)


def gompertz_scores(theta):
    mu, G, G1, _ = gompertz_parts(theta)
    return np.column_stack([Xg * (dg - mu * G)[:, None], dg * tg - mu * G1])


def gompertz_hessian(theta):
    mu, G, G1, G2 = gompertz_parts(theta)
    k = Xg.shape[1]
    H = np.zeros((k + 1, k + 1))
    H[:k, :k] = -(Xg * (mu * G)[:, None]).T @ Xg
    H[:k, k] = H[k, :k] = -(Xg * (mu * G1)[:, None]).sum(axis=0)
    H[k, k] = -np.sum(mu * G2)
    return H


start = np.append(ex17_11_exponential.params[XLIST + ["_cons"]].to_numpy(), -0.01)
# Newton-Raphson with step halving, as Stata's ml
th = start.copy()
for it in range(100):
    g = gompertz_scores(th).sum(axis=0)
    step = np.linalg.solve(-gompertz_hessian(th), g)
    f0, lam = gompertz_negll(th), 1.0
    while gompertz_negll(th + lam * step) > f0 and lam > 1e-8:
        lam /= 2
    th = th + lam * step
    if abs(g @ step) < 1e-14:
        break
Hinv = np.linalg.inv(-gompertz_hessian(th))
S = gompertz_scores(th)
Vg = n / (n - 1) * Hinv @ (S.T @ S) @ Hinv
names = XLIST + ["_cons"]
ex17_11_gompertz = Fit(pd.Series(th[:-1], index=names), pd.Series(np.sqrt(np.diag(Vg))[:-1], index=names), n)
ex17_11_gompertz_aux = scalars(gamma=th[-1], se_gamma=np.sqrt(Vg[-1, -1]))
# the log likelihood of log t, as streg reports it: plus sum(d * log t)
ex17_11_gompertz_ll = -gompertz_negll(th) + np.sum(dg * np.log(tg))
print(f"Gompertz: {it} Newton steps, gamma = {th[-1]:.4f}")

# %%
cox = sp.cox(data=ema, duration="spell", event="censor1", x=XLIST, ties="breslow", robust="robust",
             ssc="stata", hazard_ratio=False)
ex17_11_cox = Fit(cox.params[XLIST], cox.std_errors[XLIST], n)
ex17_11_cox_ll = cox.diagnostics["Log-likelihood"]

KEY = ["RR", "DR", "UI", "RRUI", "DRUI", "LOGWAGE"]
print(pd.DataFrame({m: globals()[f"ex17_11_{m}"].params[KEY] for m in
                    ["exponential", "weibull", "gompertz", "cox"]}).round(3))
print("log L:", {m: round(float(globals()[f"ex17_11_{m}_ll"]), 2) for m in
                 ["exponential", "weibull", "gompertz", "cox"]})
