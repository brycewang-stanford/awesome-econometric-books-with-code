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
# # Chapter 11 — Fitting the outcome model
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 11,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# The effect of Extra Magic Mornings on the 9 AM posted wait among the days
# that had them (ATT), from matched data and from ATT weights, and five ways
# to get a standard error that accounts for the design: the bootstrap, robust
# (sandwich) variances, a survey design, M-estimation that includes the
# propensity model, and cluster-robust variances for matched pairs. Then
# non-collapsibility: odds ratios that change when a covariate that is not a
# confounder enters the model.
#
# Original code for this chapter:
# [`11-outcome-model.qmd`](original/chapters/11-outcome-model.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path
from cirfit import boot_draws, int_t, scalars, seven_dwarfs

warnings.filterwarnings("ignore")
_TIE = ("two control days (2018-02-12 and 2018-11-12) have the same covariates and so the same score; MatchIt "
        "gives the treated day the later of them (R: estimate 7.871, cluster se 2.729, as the do-file's nnround.ado), "
        "sp.match the earlier one, so one matched control and its outcome differ (StatsPAI-problems report)")
PARITY_NOTES = {
    "ex11_1": _TIE,
    "ex11_9": _TIE,
    "ex11_10": _TIE,
    "ex11_11": "the matched pairs differ by one control (see ex11_1), so the resampled pairs differ too",
}
d = seven_dwarfs(9)
cov = ["regular", "value", "park_close", "park_temperature_high"]
y, t = "wait_minutes_posted_avg", "park_extra_magic_morning"
fit = sp.logit("park_extra_magic_morning ~ regular + value + park_close + park_temperature_high", data=d)
d["ps"] = np.asarray(fit.predict(d), float)
d["w_att"] = np.asarray(sp.ps_weights(d["ps"], d[t], "ATT"))

# %% [markdown]
# ## Matched and weighted outcome models
#
# `matchit()` with its defaults (1:1 nearest neighbour on a logistic
# propensity score, without replacement, ATT), then `lm()` on the matched
# pairs; and `lm(..., weights = w_att)` on all days.
#
# ```stata
# nnround park_extra_magic_morning ps, ratio(1) generate(m) subclass(subclass)
# regress wait_minutes_posted_avg park_extra_magic_morning if m
# regress wait_minutes_posted_avg park_extra_magic_morning [aweight = w_att]
# ```

# %%
mr = sp.match(d, y=y, treat=t, covariates=cov, pscore="ps", replace=False, m_order="largest", n_matches=1,
              estimand="ATT")
md = mr.matched_data
md = md[md["_weight"].fillna(0) > 0].copy()
pair = md.loc[md[t] == 1].set_index("_n1")["_id"]
md["subclass"] = np.where(md[t] == 1, md["_id"], md["_id"].map(pair))
md = md.reset_index(drop=True)
ex11_1 = sp.regress(f"{y} ~ {t}", data=md)
ex11_2 = sp.regress(f"{y} ~ {t}", data=d, weights="w_att")
print(ex11_1.params[t], ex11_2.params[t])
wm = d.groupby(t).apply(lambda g: np.average(g[y], weights=g["w_att"]))
ex11_3 = scalars(no_emm=wm[0], emm=wm[1])
print(wm)

# %% [markdown]
# ## The bootstrap
#
# The book's `fit_ipw()` predicts the scores of each resample from the model
# fitted on all the days, so only the weighted regression is refitted; 1,000
# resamples (drawn here with NumPy and shared with the do-file), and the
# bootstrap-t interval `rsample::int_t`.

# %%
idx = boot_draws(len(d), 1000, 20251211, "ch11_boot")
bs = []
for i in idx:
    m = sp.regress(f"{y} ~ {t}", data=d.iloc[i], weights="w_att")
    bs.append((m.params[t], m.std_errors[t]))
bs = np.array(bs)
ex11_4 = scalars(**int_t(ex11_2.params[t], ex11_2.std_errors[t], bs[:, 0], bs[:, 1]))
print(ex11_4.params.to_dict())

# %% [markdown]
# ## Sandwich variances, the survey design, M-estimation
#
# `sandwich::sandwich()` (HC0) with a normal interval;
# `avg_comparisons(vcov = "HC3")`; `survey::svyglm()`; and
# `propensity::ipw()`, whose ATT standard error also accounts for the
# estimation of the propensity score.
#
# ```stata
# regress wait_minutes_posted_avg park_extra_magic_morning [aweight = w_att], vce(robust)  // x sqrt((N-2)/N)
# regress wait_minutes_posted_avg park_extra_magic_morning [aweight = w_att], vce(hc3)
# svyset [pweight = w_att]
# svy: regress wait_minutes_posted_avg park_extra_magic_morning
# teffects ipw (wait_minutes_posted_avg) (park_extra_magic_morning regular value park_close park_temperature_high), atet
# ```

# %%
hc0 = sp.regress(f"{y} ~ {t}", data=d, weights="w_att", robust="hc0")
b, s = hc0.params[t], hc0.std_errors[t]
ex11_5 = scalars(estimate=b, robust_se=s, lower=b - 1.96 * s, upper=b + 1.96 * s)
hc3 = sp.regress(f"{y} ~ {t}", data=d, weights="w_att", robust="hc3")
ex11_6 = sp.avg_comparisons(hc3, variables=t)
print(ex11_6)
ex11_6 = scalars(estimate=ex11_6["estimate"].iloc[0], std_error=ex11_6["std_error"].iloc[0])
ex11_7 = sp.regress(f"{y} ~ {t}", data=d, design=sp.svydesign(data=d, weights="w_att"))
ipw = sp.ipw(d, y, t, cov, estimand="ATT", se_method="sandwich")
ex11_8 = scalars(estimate=ipw.estimate, se=ipw.se)
print(ex11_5.params.to_dict(), ex11_7.std_errors[t], ex11_8.params.to_dict())

# %% [markdown]
# ## Matched pairs: cluster-robust variance and the cluster bootstrap
#
# `sandwich::vcovCL(cluster = ~subclass)` and the same through
# `avg_comparisons(vcov = ~subclass, newdata = <the treated>)`; then 1,000
# bootstrap resamples of the matched pairs (`rsample::group_bootstraps`).
#
# ```stata
# regress wait_minutes_posted_avg park_extra_magic_morning if m, vce(cluster subclass)
# margins if park_extra_magic_morning == 1, dydx(park_extra_magic_morning)
# ```

# %%
ex11_9 = sp.regress(f"{y} ~ {t}", data=md, cluster="subclass")
ac = sp.avg_comparisons(ex11_9, variables={t: [0, 1]}, newdata=md[md[t] == 1])
ex11_10 = scalars(estimate=ac["estimate"].iloc[0], std_error=ac["std_error"].iloc[0])
groups = np.sort(md["subclass"].unique())
gidx = boot_draws(len(groups), 1000, 20251212, "ch11_gboot")
rows = {g: md.index[md["subclass"] == g].to_numpy() for g in groups}
gb = []
for i in gidx:
    m = sp.regress(f"{y} ~ {t}", data=md.loc[np.concatenate([rows[groups[j]] for j in i])])
    gb.append((m.params[t], m.std_errors[t]))
gb = np.array(gb)
ex11_11 = scalars(**int_t(ex11_1.params[t], ex11_1.std_errors[t], gb[:, 0], gb[:, 1]))
print(ex11_9.std_errors[t], ex11_10.params.to_dict(), ex11_11.params.to_dict())

# %% [markdown]
# ## Non-collapsibility
#
# Simulated data (10,000; NumPy draws, the book's design) where a covariate
# affects the outcome but not the exposure: the risk ratio barely changes
# when it is conditioned on, the odds ratio does. Odds and risk ratios from
# the 2×2 tables, logistic regressions with and without the covariate, and
# the linear probability model.
#
# ```stata
# logit outcome exposure
# logit outcome exposure covariate
# regress outcome exposure
# ```

# %%
rng = np.random.default_rng(123)
n = 10_000
exposure = rng.binomial(1, 0.5, n)
covariate = rng.binomial(1, 0.5, n)
outcome = rng.binomial(1, 1 / (1 + np.exp(-(-0.5 + exposure + 2 * covariate))))
sim = pd.DataFrame({"exposure": exposure, "covariate": covariate, "outcome": outcome})
sim.to_csv(sim_path("ch11_or"), index=False)


def ratios(f):
    tab = pd.crosstab(f["exposure"], f["outcome"])
    odds = tab.loc[1, 1] * tab.loc[0, 0] / (tab.loc[0, 1] * tab.loc[1, 0])
    risk = (tab.loc[1, 1] / tab.loc[1].sum()) / (tab.loc[0, 1] / tab.loc[0].sum())
    return odds, risk


mo, mrr = ratios(sim)
c0, c1 = ratios(sim[sim["covariate"] == 0]), ratios(sim[sim["covariate"] == 1])
ex11_12 = scalars(marginal_or=mo, marginal_rr=mrr, or0=c0[0], or1=c1[0], rr0=c0[1], rr1=c1[1])
ex11_13 = sp.logit("outcome ~ exposure", data=sim)
ex11_14 = sp.logit("outcome ~ exposure + covariate", data=sim)
ex11_15 = sp.regress("outcome ~ exposure", data=sim)
print(ex11_12.params.round(3).to_dict())
print(np.exp(ex11_13.params), np.exp(ex11_14.params))

# %% [markdown]
# ## A binary outcome in the Magic Kingdom
#
# Was the average posted wait over 60 minutes? A weighted quasibinomial
# model (odds ratio) and a weighted linear probability model (risk
# difference).
#
# ```stata
# glm wait_over_60 park_extra_magic_morning [iweight = w_att], family(binomial) scale(x2)
# regress wait_over_60 park_extra_magic_morning [aweight = w_att]
# ```

# %%
d["wait_over_60"] = (d[y] > 60).astype(float)
ex11_16 = sp.glm("wait_over_60 ~ park_extra_magic_morning", data=d, family="quasibinomial", weights="w_att")
ex11_17 = sp.regress("wait_over_60 ~ park_extra_magic_morning", data=d, weights="w_att")
print("OR", np.exp(ex11_16.params[t]), "RD", ex11_17.params[t])
