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
# # Chapter 8 — Building propensity score models
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 8,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# The propensity of an Extra Magic Morning given ticket season, closing time
# and historic high temperature; its overlap; matching on it (MatchIt) and
# weighting by it (propensity, WeightIt); trimming and truncation.
#
# Original code for this chapter:
# [`08-propensity-scores.qmd`](original/chapters/08-propensity-scores.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cirfit import q7, scalars, seven_dwarfs

warnings.filterwarnings("ignore")
PARITY_NOTES = {
    "ex8_5": "MatchIt with ratio = 4 matches in rounds: every treated day takes its first control, then every "
    "treated day its second, and so on (the do-file's nnround.ado, which reproduces R's 43.2365); "
    "sp.match(n_matches=4, replace=False) gives each treated day its four controls before moving on, so "
    "later treated days get other controls (StatsPAI-problems report)",
    "ex8_6": "same cause as ex8_5 with ratio = 2 and a caliper: R and the do-file match 118 controls with "
    "propensity sum 23.6448, sp.match 118 controls with sum 23.5770",
}
d = seven_dwarfs(9)
cov = ["regular", "value", "park_close", "park_temperature_high"]
emm = d["park_extra_magic_morning"].to_numpy()

# %% [markdown]
# ## The propensity score model
#
# `glm(park_extra_magic_morning ~ park_ticket_season + park_close +
# park_temperature_high, family = binomial())`, then its area under the ROC
# curve (`halfmoon::check_model_auc`).
#
# ```stata
# logit park_extra_magic_morning regular value park_close park_temperature_high
# lroc, nograph
# ```

# %%
ex8_1 = sp.logit("park_extra_magic_morning ~ regular + value + park_close + park_temperature_high", data=d)
print(ex8_1.summary())
ps = np.asarray(ex8_1.predict(d), float)
d["ps"] = ps
# AUC: the probability that a random exposed day has the higher score (ties count half)
r = pd.Series(ps).rank().to_numpy()
n1, n0 = emm.sum(), (1 - emm).sum()
auc = (r[emm == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
ex8_2 = scalars(auc=auc)
print("AUC", auc)

# %% [markdown]
# ## Overlap
#
# The range of the scores in each group, the days outside the other group's
# range, and the days with a score of at most 0.1.

# %%
lo1, hi0 = ps[emm == 1].min(), ps[emm == 0].max()
ex8_3 = scalars(min0=ps[emm == 0].min(), max0=hi0, min1=lo1, max1=ps[emm == 1].max(),
                unexp_below=((emm == 0) & (ps < lo1)).sum(), exp_above=((emm == 1) & (ps > hi0)).sum(),
                low0=((emm == 0) & (ps <= 0.1)).sum(), low1=((emm == 1) & (ps <= 0.1)).sum())
print(ex8_3.params)

# %% [markdown]
# ## Matching on the logit of the score
#
# `matchit(..., distance = ps_logit_scale)`: greedy 1:1 nearest-neighbour
# matching without replacement, the treated days taken from the highest score
# down; then 1:4, and 1:2 within a caliper of 0.2 standard deviations of the
# logit. The results: the matched days and the summed propensity of the
# matched controls.
#
# ```stata
# nnround park_extra_magic_morning lps, ratio(1) generate(m1)
# nnround park_extra_magic_morning lps, ratio(4) generate(m4)
# nnround park_extra_magic_morning lps, ratio(2) caliper(`=0.2*r(sd)') generate(m2)
# ```

# %%
d["lps"] = np.log(ps / (1 - ps))


def matched(k, caliper=None):
    kw = {} if caliper is None else {"caliper": caliper}
    res = sp.match(d, y="wait_minutes_posted_avg", treat="park_extra_magic_morning", covariates=cov,
                   pscore="lps", replace=False, m_order="largest", n_matches=k, estimand="ATT", **kw)
    md = res.matched_data
    on = md["_weight"].fillna(0) > 0
    c = md[on & (md["park_extra_magic_morning"] == 0)]
    return scalars(treated=(on & (md["park_extra_magic_morning"] == 1)).sum(), controls=len(c),
                   ps_sum=c["ps"].sum())


ex8_4 = matched(1)
ex8_5 = matched(4)
ex8_6 = matched(2, caliper=0.2 * d["lps"].std())
for e in (ex8_4, ex8_5, ex8_6):
    print(e.params.to_dict())

# %% [markdown]
# ## Weights
#
# ATE weights `propensity::wt_ate` (the first six are WeightIt's), then
# stabilized.
#
# ```stata
# gen double w_ate = cond(emm, 1/ps, 1/(1 - ps))
# ```

# %%
w = np.asarray(sp.ps_weights(ps, emm, "ATE"))
ex8_7 = scalars(mean=w.mean(), min=w.min(), max=w.max(), sum=w.sum(), over10=(w > 10).sum(),
                **{f"w{j}": w[j - 1] for j in range(1, 7)})
sw = np.asarray(sp.ps_weights(ps, emm, "ATE", stabilize=True))
ex8_8 = scalars(mean=sw.mean(), min=sw.min(), max=sw.max(), n=len(sw), sum=sw.sum())
print(ex8_7.params.round(4).to_dict(), ex8_8.params.round(4).to_dict())

# %% [markdown]
# ## Trimming and truncation
#
# `ps_trim(method = "adaptive")` drops the days outside Crump et al.'s
# optimal interval and `ps_refit()` refits the model on the rest;
# `ps_trunc(method = "pctl", lower = 0.01, upper = 1)` raises the scores below
# their first percentile to it, and the stabilized ATE weights are recomputed.
#
# ```stata
# crump ps                       // crump.ado: exact root of gamma = 2 E[g | g <= gamma]
# logit ... if min(ps, 1 - ps) >= r(alpha)
# ```

# %%
kept = sp.trimming(d, "park_extra_magic_morning", cov, method="crump", ps=d["ps"])
ex8_9 = scalars(trimmed=len(d) - len(kept))
ex8_10 = sp.logit("park_extra_magic_morning ~ regular + value + park_close + park_temperature_high", data=kept)
print("trimmed", len(d) - len(kept))
lower = q7(ps, 0.01)
tw = np.asarray(sp.ps_weights(ps, emm, "ATE", stabilize=True, truncate=(0.01, 1.0), truncate_scale="quantile"))
ex8_11 = scalars(lower=lower, truncated=(ps < lower).sum(), mean=tw.mean(), min=tw.min(), max=tw.max(),
                 sum=tw.sum())
print(ex8_11.params.to_dict())
