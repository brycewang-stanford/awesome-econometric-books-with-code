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
# # Chapter 16 — Sensitivity analysis
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 16
# (a draft chapter), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# How robust is the effect of Extra Magic Mornings to the choices behind it?
# Other adjustment sets, a negative-control exposure (Extra Magic Mornings 63
# days earlier) and negative-control outcomes (a simulated wait at another
# park), a DAG with weekends and holidays, and tipping-point analyses for an
# unmeasured confounder (`tipr`). The book's conditional-independence tests
# (`dagitty`, loess with 200 bootstrap draws) and equivalence classes are DAG
# tools without a StatsPAI or Stata counterpart and are not ported.
#
# Original code for this chapter:
# [`16-sensitivity.qmd`](original/chapters/16-sensitivity.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path
from cirfit import scalars, seven_dwarfs

warnings.filterwarnings("ignore")
PARITY_NOTES = {}
d9 = seven_dwarfs(9)


def fit_ipw_effect(ps_rhs, data=d9, trt="park_extra_magic_morning",
                   outcome="wait_minutes_posted_avg ~ park_extra_magic_morning"):
    """The book's fit_ipw_effect: ATE weights from a logistic propensity
    model, then the weighted outcome regression; the exposure's coefficient."""
    ps = sp.logit(f"{trt} ~ {ps_rhs}", data=data)
    w = np.asarray(sp.ps_weights(np.asarray(ps.predict(data), float), data[trt], "ATE"))
    return sp.regress(outcome, data=data.assign(w_ate=w), weights="w_ate").params[trt]


# %% [markdown]
# ## Other adjustment sets
#
# If the DAG were wrong (season alone causing Extra Magic Mornings), other
# sets would close the backdoor paths; their estimates.
#
# ```stata
# logit park_extra_magic_morning <set>
# regress wait_minutes_posted_avg park_extra_magic_morning [aweight = w_ate]
# ```

# %%
sets = ["regular + value", "park_close + regular + value", "park_temperature_high + regular + value",
        "park_temperature_high + park_close + regular + value"]
ex16_1 = scalars(**{f"set{j}": fit_ipw_effect(s) for j, s in enumerate(sets, 1)})
print(ex16_1.params.to_dict())

# %% [markdown]
# ## A negative-control exposure
#
# Extra Magic Mornings 63 days earlier cannot change today's wait; with the
# lagged confounders in the propensity model and today's exposure in the
# outcome model its effect should be about 0. Then every lag from 1 to 63.
#
# ```stata
# gen prev_emm = park_extra_magic_morning[_n - `L']   // and the lagged confounders
# logit prev_emm prev_temp prev_close prev_regular prev_value
# regress wait_minutes_posted_avg prev_emm park_extra_magic_morning [aweight = w_ate]
# ```

# %%
def calculate_coef(lag):
    df = d9.copy()
    for c in ("park_extra_magic_morning", "park_temperature_high", "park_close", "regular", "value"):
        df[f"prev_{c}"] = df[c].shift(lag)
    df = df.dropna(subset=["prev_park_extra_magic_morning"]).reset_index(drop=True)
    return fit_ipw_effect("prev_park_temperature_high + prev_park_close + prev_regular + prev_value", data=df,
                          trt="prev_park_extra_magic_morning",
                          outcome="wait_minutes_posted_avg ~ prev_park_extra_magic_morning + park_extra_magic_morning")


lags = {f"lag{k}": calculate_coef(k) for k in range(1, 64)}
ex16_2 = scalars(**lags)
print("lag 63:", round(lags["lag63"], 2))

# %% [markdown]
# ## Negative-control outcomes
#
# A simulated wait at another park ("Universal"), caused by the confounders
# but not by Extra Magic Mornings: its estimated effect is about 0. Then an
# unmeasured `u` that raises both the Disney wait and the Universal wait and
# sets Extra Magic Mornings (to a single Bernoulli draw, as the book's
# `rbinom(1, 1, 0.1)` does) on days with `u > 10`: the Universal estimate
# reveals the bias. All days and hours of 2018, as in the book; NumPy draws
# shared with the do-file.

# %%
sd = seven_dwarfs(None)
rng = np.random.default_rng(16)
n = len(sd)
draws = pd.DataFrame({"e1": rng.normal(5, 5, n), "u": rng.normal(10, 3, n), "e2": rng.normal(5, 5, n),
                      "b": rng.binomial(1, 0.1)})
draws.to_csv(sim_path("ch16_universal"), index=False, float_format="%.17g")
season_code = sd["park_ticket_season"].map({"peak": 1, "regular": 2, "value": 3})
base = sd["park_temperature_high"] / 150 + sd["park_close"] / 1500 + season_code / 1000
ps_rhs = "park_temperature_high + park_close + regular + value"
sim1 = sd.assign(wait_time_universal=base + draws["e1"])
universal1 = fit_ipw_effect(ps_rhs, data=sim1, outcome="wait_time_universal ~ park_extra_magic_morning")
sim2 = sd.assign(wait_minutes_posted_avg=sd["wait_minutes_posted_avg"] + draws["u"],
                 park_extra_magic_morning=np.where(draws["u"] > 10, draws["b"], sd["park_extra_magic_morning"]),
                 wait_time_universal=base + draws["u"] + draws["e2"])
disney = fit_ipw_effect(ps_rhs, data=sim2)
universal2 = fit_ipw_effect(ps_rhs, data=sim2, outcome="wait_time_universal ~ park_extra_magic_morning")
ex16_3 = scalars(universal=universal1, disney=disney, universal_u=universal2)
print(ex16_3.params.round(2).to_dict())

# %% [markdown]
# ## Weekends and holidays
#
# The 2018 US holidays of `timeDate` (New Year's Day, Martin Luther King's,
# Lincoln's and Washington's birthdays, Presidents' Day, Memorial Day,
# Independence Day, Labor Day, Columbus Day, Veterans Day, Thanksgiving,
# Christmas) and weekends; their summary, and the estimate with both added to
# the propensity model.
#
# ```stata
# gen is_weekend = inlist(dow(date(park_date, "YMD")), 0, 6)
# ```

# %%
holidays = ["2018-01-01", "2018-01-15", "2018-02-12", "2018-02-19", "2018-02-22", "2018-05-28", "2018-07-04",
            "2018-09-03", "2018-10-08", "2018-11-11", "2018-11-22", "2018-12-25"]
dd = d9.assign(is_holiday=d9["park_date"].isin(holidays).astype(float),
               is_weekend=(pd.to_datetime(d9["park_date"]).dt.dayofweek >= 5).astype(float))
summ = {}
for v in ("is_weekend", "is_holiday"):
    for k in (0, 1):
        g = dd[dd[v] == k]
        summ.update({f"{v}{k}_n": len(g), f"{v}{k}_wait": g["wait_minutes_posted_avg"].median(),
                     f"{v}{k}_emm": g["park_extra_magic_morning"].mean()})
ex16_4 = scalars(**summ)
ex16_5 = scalars(estimate=fit_ipw_effect(ps_rhs + " + is_weekend + is_holiday", data=dd))
print(ex16_5.params.round(2).to_dict())

# %% [markdown]
# ## Tipping-point analysis
#
# `tipr::adjust_coef`: the estimate 6.58 adjusted for a normally distributed
# unmeasured confounder whose standardized mean differs by −0.17 between the
# exposed and unexposed days and which lowers the wait by 2.3 minutes per
# unit; over a grid of both; and `tip_coef`: the mean difference that would
# move 6.58 to 0 when the confounder's effect is −7 or −2.3.
#
# ```stata
# * adjusted = 6.58 - delta*gamma;  tipping delta = 6.58/gamma
# ```

# %%
ex16_6 = scalars(effect_adjusted=sp.confounder_adjust(6.58, exposure_confounder_effect=-0.17,
                                                       confounder_outcome_effect=-2.3)["effect_adjusted"].iloc[0])
grid = np.round(np.arange(0, -1.0001, -0.05), 2)
adj = sp.confounder_adjust(6.58, exposure_confounder_effect=grid, confounder_outcome_effect=-2.3)
ex16_7 = scalars(**{f"a{j}": v for j, v in enumerate(adj["effect_adjusted"], 1)})
adj2 = sp.confounder_adjust(6.58, exposure_confounder_effect=np.repeat(grid, 7),
                            confounder_outcome_effect=np.tile(np.arange(-1, -8, -1), 21))
ex16_8 = scalars(**{f"g{j}": v for j, v in enumerate(adj2["effect_adjusted"], 1)})
tips = sp.confounder_tip(6.58, confounder_outcome_effect=np.array([-7.0, -2.3]))
ex16_9 = scalars(tip7=tips["exposure_confounder_effect"].iloc[0], tip23=tips["exposure_confounder_effect"].iloc[1])
print(ex16_6.params.to_dict(), ex16_9.params.round(2).to_dict())
