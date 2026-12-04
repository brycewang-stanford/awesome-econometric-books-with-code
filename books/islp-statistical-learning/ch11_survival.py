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
# # Chapter 11 — Survival analysis and censored data (lab 11.8)
#
# ISLP, lab of Chapter 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# The lab uses `lifelines`; here `sp.kaplan_meier`, `sp.survival.logrank_test`
# and `sp.cox` (Efron's treatment of ties, lifelines' default). Stata:
# `sts`, `sts test` and `stcox, efron`.
#
# Original code for this chapter:
# [`Ch11-surv-lab.ipynb`](original/Ch11-surv-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.optimize import root
from isl_data import data, save_csv
from islfit import scalars


def coxph(frame, duration, event):
    """sp.cox on every other column of frame (coefficients, not hazard ratios)."""
    x = [c for c in frame.columns if c not in (duration, event)]
    clean = frame.rename(columns=lambda c: c.replace("[", "_").replace("]", "").replace(".", ""))
    res = sp.cox(data=clean, duration=duration, event=event,
                 x=[c.replace("[", "_").replace("]", "").replace(".", "") for c in x],
                 ties="efron", hazard_ratio=False)
    d = res.diagnostics
    res.lr = {"statistic": d["LR chi2"], "p_value": d["LR chi2 p-value"]}
    return res


def logrank(frame, duration, event, group):
    out = sp.survival.logrank_test(frame, duration, event, group)
    return {"statistic": out["test_statistic"], "df": out["df"], "p_value": out["p_value"]}


def dummies(df, cols):
    """The lab's ModelSpec without intercept: each factor loses its first level."""
    out = {}
    for c in cols:
        s = df[c]
        if isinstance(s.dtype, pd.CategoricalDtype):
            for lev in s.cat.categories[1:]:
                out[f"{c}[{lev}]"] = (s == lev).astype(float)
        else:
            out[c] = s.astype(float)
    return pd.DataFrame(out, index=df.index)


def km_at(km, times):
    """Kaplan–Meier survival and its (Greenwood) standard error just after each time."""
    out = {}
    for t in times:
        row = km[km.time <= t].iloc[-1]
        out[f"S_{t}"], out[f"se_{t}"] = row.survival, row.std_err
    return out


# %% [markdown]
# ## 11.8.1 Brain cancer data
#
# Kaplan–Meier survival curve (compared at 10, 20, 40 and 60 months) and
# the log-rank test of men against women. Stata: `sts generate`, `sts test sex`.

# %%
BrainCancer = data("BrainCancer")
km = sp.kaplan_meier(BrainCancer, "time", "status").survival_table
sec11_8_1_km = scalars(**km_at(km, [10, 20, 40, 60]))
sec11_8_1_logrank = logrank(BrainCancer, "time", "status", "sex")
print(sec11_8_1_km.params, sec11_8_1_logrank, sep="\n")

# %% [markdown]
# Cox regression on `sex`, with the likelihood-ratio test, then on all
# predictors after dropping the row with a missing diagnosis.
# Stata: `stcox i.sex, efron` and `stcox i.sex i.diagnosis i.loc ki gtv i.stereo, efron`.

# %%
sec11_8_1_cox_sex = coxph(dummies(BrainCancer, ["sex"]).assign(time=BrainCancer.time, status=BrainCancer.status),
                          "time", "status")
sec11_8_1_cox_sex_lr = sec11_8_1_cox_sex.lr
print(sec11_8_1_cox_sex.summary(), sec11_8_1_cox_sex_lr, sep="\n")
cleaned = BrainCancer.dropna()
X = dummies(cleaned, ["sex", "diagnosis", "loc", "ki", "gtv", "stereo"])
sec11_8_1_cox_all = coxph(X.assign(time=cleaned.time, status=cleaned.status), "time", "status")
print(pd.DataFrame({"coef": sec11_8_1_cox_all.params, "se": sec11_8_1_cox_all.std_errors}))

# %% [markdown]
# ## 11.8.2 Publication data
#
# Time to publication: Cox regression on `posres` alone, then on all
# predictors but `mech`.

# %%
Publication = data("Publication")
sec11_8_2_logrank = logrank(Publication, "time", "status", "posres")
sec11_8_2_cox_posres = coxph(Publication[["posres", "time", "status"]], "time", "status")
cols = [c for c in Publication.columns if c not in ("mech", "time", "status")]
sec11_8_2_cox_all = coxph(Publication[cols + ["time", "status"]], "time", "status")
print(sec11_8_2_logrank, pd.DataFrame({"coef": sec11_8_2_cox_all.params, "se": sec11_8_2_cox_all.std_errors}), sep="\n")

# %% [markdown]
# ## 11.8.3 Call center data
#
# The lab simulates 2,000 calls (`default_rng(10)`): operators, center and
# time of day, wait times from a proportional hazards model with
# cumulative baseline hazard 10⁻⁵ t²/2 (ISLP's `sim_time`), censored at
# 1,000 seconds, and 10% of calls censored at random. The simulated data
# are saved for Stata.

# %%
def sim_time(linpred, cum_hazard, rng):
    """ISLP.survival.sim_time: invert the cumulative hazard at -log(U)/exp(linpred)."""
    U = rng.uniform()
    B = -np.log(U) / np.exp(linpred)
    lower, upper = 1, 2
    while True:
        if cum_hazard(lower) > B:
            lower /= 2
        elif cum_hazard(upper) < B:
            upper *= 2
        else:
            break
    return root(lambda t: cum_hazard(t) - B, lower).x.item()


rng = np.random.default_rng(10)
N = 2000
Operators = rng.choice(np.arange(5, 16), N, replace=True)
Center = rng.choice(["A", "B", "C"], N, replace=True)
Time = rng.choice(["Morn.", "After.", "Even."], N, replace=True)
D = pd.DataFrame({"Operators": Operators, "Center": pd.Categorical(Center), "Time": pd.Categorical(Time)})
X = dummies(D, ["Operators", "Center", "Time"])
true_beta = np.array([0.04, -0.3, 0, 0.2, -0.2])
true_linpred = X.dot(true_beta)
cum_hazard = lambda t: 1e-5 * t ** 2 / 2
W = np.array([sim_time(l, cum_hazard, rng) for l in true_linpred])
D["Wait time"] = np.clip(W, 0, 1000)
D["Failed"] = rng.choice([1, 0], N, p=[0.9, 0.1])
print(D.head(), D.Failed.mean(), sep="\n")
save_csv("callcenter", {"operators": D.Operators, "center": D.Center.cat.codes + 1,
                        "time_of_day": D.Time.cat.codes + 1, "wait": D["Wait time"], "failed": D.Failed})

# %% [markdown]
# Log-rank tests across centers and across times of day; Cox regressions on
# `Center` and on `Time` with their likelihood-ratio tests; the Cox
# regression on all three predictors. Stata: `sts test`, `stcox ..., efron`.

# %%
Dw = D.rename(columns={"Wait time": "wait"})
sec11_8_3_logrank_center = logrank(Dw, "wait", "Failed", "Center")
sec11_8_3_logrank_time = logrank(Dw, "wait", "Failed", "Time")
outcome = {"wait": D["Wait time"], "failed": D.Failed}
sec11_8_3_cox_center_lr = coxph(dummies(D, ["Center"]).assign(**outcome), "wait", "failed").lr
sec11_8_3_cox_time_lr = coxph(dummies(D, ["Time"]).assign(**outcome), "wait", "failed").lr
sec11_8_3_cox_all = coxph(X.assign(**outcome), "wait", "failed")
print(sec11_8_3_logrank_center, sec11_8_3_logrank_time, sec11_8_3_cox_center_lr, sec11_8_3_cox_time_lr, sep="\n")
print(pd.DataFrame({"coef": sec11_8_3_cox_all.params, "se": sec11_8_3_cox_all.std_errors}))
