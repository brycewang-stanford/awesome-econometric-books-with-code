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
# # Chapter 20 — Designing and Analyzing Experiments
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 20, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Working from home and employee performance* (the Ctrip
# experiment of Bloom et al.) and *Fine tuning social media advertising*
# (an A/B test). The authors' code:
# [`ch20-wfh.do`](original/ch20-working-from-home/ch20-wfh.do),
# [`ch20-ab-test-powercalc-pvalues.do`](original/ch20-ab-test-social-media/ch20-ab-test-powercalc-pvalues.do).
# Stata reference: [`stata/ch20.do`](stata/ch20.do).
#
# `power twoproportions` is `sp.power_two_proportions` (Pearson chi-squared
# test, as Stata's default).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import Fit, bystats, scalars, stats

# %% [markdown]
# ## Case study 20.1 — Working from home and employee performance
#
# Balance of the pre-treatment variables between the treated (working from
# home) and the control group, then the effect on quitting and on the number
# of phone calls (order takers).

# %%
wfh = read("wfh_tidy_person.dta")
wfh.loc[wfh["children"] == 0, "ageyoungestchild"] = np.nan
covars = ["perform10", "age", "male", "second_technical", "high_school", "tertiary_technical", "university",
          "prior_experience", "tenure", "married", "children", "ageyoungestchild", "rental", "costofcommute",
          "bedroom", "internet", "basewage", "bonus", "grosswage", "ordertaker"]
ex20_1_mean_t = scalars(**{v: wfh.loc[wfh.treatment == 1, v].mean() for v in covars})
ex20_1_mean_c = scalars(**{v: wfh.loc[wfh.treatment == 0, v].mean() for v in covars})
ex20_1_sd = scalars(**{v: wfh[v].std() for v in covars})
# regress treatment z, robust: one balance regression per variable
for v in covars:
    globals()[f"ex20_1_bal_{v}"] = sp.regress(f"treatment ~ {v}", data=wfh, robust="hc1")
# internet: few employees without it, and Stata reports no robust SE for the
# constant (leverage one); only the slope and its SE are compared
_r = ex20_1_bal_internet
ex20_1_bal_internet = scalars(b=_r.params["internet"], se=_r.std_errors["internet"])
bal = pd.DataFrame({"treated": ex20_1_mean_t.params, "control": ex20_1_mean_c.params, "sd": ex20_1_sd.params,
                    "p-value": [(_r if v == "internet" else globals()[f"ex20_1_bal_{v}"]).pvalues[v] for v in covars]}, index=covars)
print(bal.round(2))

# %%
ex20_1_quit = bystats(wfh, "quitjob", "treatment", "mean", "sd", "N")
ex20_1_calls = bystats(wfh[wfh["ordertaker"] == 1], "phonecalls1", "treatment", "mean", "sd", "N")
ex20_1_reg_quit = sp.regress("quitjob ~ treatment", data=wfh, robust="hc1")
ex20_1_reg_calls = sp.regress("phonecalls1 ~ treatment", data=wfh[wfh["ordertaker"] == 1], robust="hc1")
ex20_1_reg_quit_x = sp.regress("quitjob ~ treatment + married + children + internet", data=wfh, robust="hc1")
ex20_1_reg_calls_x = sp.regress("phonecalls1 ~ treatment + married + children", data=wfh[wfh["ordertaker"] == 1],
                                robust="hc1")
print(sp.esttab(ex20_1_reg_quit, ex20_1_reg_calls, ex20_1_reg_quit_x, ex20_1_reg_calls_x))

fig, ax = plt.subplots(figsize=(5, 3.5))
q = wfh.groupby("treatment")["quitjob"].mean() * 100
ax.bar(["Working from office", "Working from home"], q.to_numpy(), color=["C0", "C2"])
ax.set(ylabel="Percent of employees who quit")
plt.show()

# %% [markdown]
# ## Case study 20.2 — Fine tuning social media advertising
#
# Sample size for 80% power to detect a 20% higher proportion of actions,
# under two sets of assumptions about the click-through and conversion
# rates; then the A/B test itself, rebuilt as one row per impression.

# %%
power = {}
for name, (click, conv) in {"planned": (0.01, 0.05), "actual_rates": (0.0032, 0.0082)}.items():
    pA = click * conv
    r = sp.power_two_proportions(None, p1=pA, p2=pA * 1.2, power_target=0.8)
    power[f"{name}_N"] = r.n
ex20_2_power = scalars(**power)
print(power)

# %%
ab = read("ab-test-summary.xlsx").set_index("action_type")
s = {k: ab.loc[f"Action {k}"] for k in "AB"}
n = int(s["A"]["show"] + s["B"]["show"])
i = np.arange(1, n + 1)
# the do-file's construction: type_b = _n>show_A; clicks and actions put on the first rows of each arm
imp = pd.DataFrame({"type_b": (i > s["A"]["show"]).astype(int)})
imp["clicks"] = ((i <= s["A"]["clicks"]) | ((i > s["B"]["show"]) & (i <= s["B"]["show"] + s["B"]["clicks"]))).astype(int)
imp["action"] = ((i <= s["A"]["action"]) | ((i > s["B"]["show"]) & (i <= s["B"]["show"] + s["B"]["action"]))).astype(int)
ex20_2_counts = scalars(clicks_A=imp.loc[imp.type_b == 0, "clicks"].sum(), clicks_B=imp.loc[imp.type_b == 1, "clicks"].sum(),
                        action_A=imp.loc[imp.type_b == 0, "action"].sum(), action_B=imp.loc[imp.type_b == 1, "action"].sum())
ex20_2_clicks = sp.regress("clicks ~ type_b", data=imp, robust="hc1")
ex20_2_action = sp.regress("action ~ type_b", data=imp, robust="hc1")
print(sp.esttab(ex20_2_clicks, ex20_2_action))

# %%
PARITY_NOTES = {}
