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
# # Chapter 14 — Matching
#
# Huntington-Klein, *The Effect*, Chapter 14, in StatsPAI: Broockman's
# experiment on whether Black legislators answer e-mails from Black citizens
# outside their district more often. [`stata/ch14.do`](stata/ch14.do) runs the
# chapter's Stata code; [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Not compared: the bootstrap of the hand-written estimator (random) and the
# balance graph.
#
# Original code for this chapter: [`Matching.do`](original/Matching.do),
# [`Matching.py`](original/Matching.py) and
# [`Matching.R`](original/Matching.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import Fit

d = read_data("black_politicians")
X = ["medianhhincom", "blackpercent", "leg_democrat"]


def ate(r):
    return Fit(pd.Series({"ATE": r.estimate}), pd.Series({"ATE": r.se}), nobs=len(d))


# %% [markdown]
# ## 14.4 — Mahalanobis nearest-neighbour matching
#
# ```stata
# teffects nnmatch (responded medianhhincom blackpercent leg_democrat) (leg_black), ///
#     nneighbor(1) metric(mahalanobis)
# ```

# %%
nn = sp.match(d, "responded", "leg_black", X, method="nnmatch", metric="mahalanobis", estimand="ATE")
print(nn.summary())
ex14_1_nnmatch = ate(nn)

# %% [markdown]
# ## Coarsened exact matching
#
# ```stata
# cem medianhhincom blackpercent leg_democrat(#2), tr(leg_black)
# reg responded leg_black [iweight = cem_weights]
# ```
# `cem` counts cut points, so `leg_democrat(#2)` does not split the variable
# at all, despite the code comment; `n_bins={"leg_democrat": 1}` is the same
# choice. `cem_weights` is 1 for matched treated units and, for matched
# controls, the stratum ratio of treated to controls rescaled so that the
# weights add up to the number of matched controls.

# %%
cem = sp.match(d, "responded", "leg_black", X, method="cem", n_bins={"leg_democrat": 1})
m = cem.model_info["matched_data"]
n_t, n_c = cem.model_info["n_matched_treated"], cem.model_info["n_matched_control"]
w = m["_weight"].to_numpy(float)
w = np.where(m.leg_black == 1, w, w * n_c / n_t)
d_cem = m.assign(cem_weights=np.nan_to_num(w))
d_cem = d_cem[d_cem.cem_weights > 0]
ex14_2_cem_ctrl_n = float((d_cem.leg_black == 0).sum())
ex14_2_cem_ctrl_sum = float(d_cem.cem_weights[d_cem.leg_black == 0].sum())
ex14_3_cem_reg = sp.regress("responded ~ leg_black", data=d_cem, weights="cem_weights")
print(cem.summary())
print(ex14_3_cem_reg.summary())

# %% [markdown]
# ## Entropy balancing
#
# ```stata
# ebalance leg_black medianhhincom blackpercent leg_democrat, targets(2 2 1) g(wt)
# reg responded leg_black [pw = wt]
# ```
# Stata's `ebalance` matches the (n − 1) sample variance; `dof_adjust=True`
# does the same (the default matches E[x²]). The do-file tightens Stata's
# convergence tolerance to 1e-10 so that the two solve the same problem to the
# same precision.

# %%
eb = sp.ebalance(d, "responded", "leg_black", X, moments=[2, 2, 1], dof_adjust=True)
wt = np.asarray(eb.model_info["weights_full"], float)
treated = (d.leg_black == 1).to_numpy()
wt = np.where(treated, 1.0, wt * treated.sum() / wt[~treated].sum())
ex14_4_eb_max = float(wt[~treated].max() / wt[~treated].sum())
ex14_5_eb_reg = sp.regress("responded ~ leg_black", data=d.assign(wt=wt), weights="wt", weights_as="sampling")
print(eb.summary())

# %% [markdown]
# ## 14.5 — Inverse probability weighting
#
# ```stata
# logit leg_black medianhhincom blackpercent leg_democrat
# predict ps, pr
# ... trim controls outside the treated range, g ipw = 1/ps or 1/(1-ps)
# reg responded leg_black [pw = ipw]
# teffects ipw (responded) (leg_black medianhhincom blackpercent leg_democrat, logit)
# ```

# %%
logit = sp.logit("leg_black ~ medianhhincom + blackpercent + leg_democrat", data=d)
ex14_6_logit = logit


def trimmed_ipw(data, fit):
    ps = np.asarray(fit.predict(data), float)
    t = (data.leg_black == 1).to_numpy()
    keep = (ps >= ps[t].min()) & (ps <= ps[t].max())
    ps = np.where(keep, ps, np.nan)
    return data.assign(ps=ps, ipw=np.where(t, 1 / ps, 1 / (1 - ps)))


d_ipw = trimmed_ipw(d, logit)
ex14_7_ipw_trim = sp.regress("responded ~ leg_black", data=d_ipw.dropna(subset=["ipw"]), weights="ipw",
                             weights_as="sampling")
ex14_8_teffects_ipw = ate(sp.ipw(d, "responded", "leg_black", X, estimand="ATE", se_method="sandwich"))
print(ex14_8_teffects_ipw.params, ex14_8_teffects_ipw.std_errors)

# %% [markdown]
# ## 14.7 — Matching weights with regression, and IPW regression adjustment

# %%
ex14_9_cem_interact = sp.regress(
    "responded ~ C(treat_out) + C(leg_black) + C(treat_out):C(leg_black) + nonblacknonwhite + leg_democrat"
    " + leg_senator + south + blackpercent + black_medianhh + white_medianhh + statessquireindex + totalpop"
    " + urbanpercent", data=d_cem, weights="cem_weights")

# by hand: weighted outcome regressions in each arm, averaged over everybody
fits = {}
for arm in (0, 1):
    sub = d_ipw[(d_ipw.leg_black == arm) & d_ipw.ipw.notna()]
    fits[arm] = sp.regress("responded ~ medianhhincom + blackpercent + leg_democrat", data=sub, weights="ipw",
                           weights_as="sampling")
pred = {a: np.asarray(f.predict(d), float) for a, f in fits.items()}
ex14_10_ipwra_hand = float(pred[1].mean() - pred[0].mean())

# %% [markdown]
# `teffects ipwra` is `sp.g_computation(by_arm=True, ps_covariates=...)`
# (this is what `sp.from_stata` translates it into).
# ```stata
# teffects ipwra (responded medianhhincom blackpercent leg_democrat) ///
#     (leg_black medianhhincom blackpercent leg_democrat, logit)
# ```

# %%
ra = sp.g_computation(data=d, y="responded", treat="leg_black", covariates=X, estimand="ATE", by_arm=True,
                      ps_covariates=X, se_method="analytic")
ex14_11_teffects_ipwra = ate(ra)
print(ra.summary())

# %%
PARITY_REF = {"ex14_3_cem_reg": "r"}  # r/ch14.R
PARITY_NOTES = {
    "ex14_3_cem_reg": "Stata's iweights report N as the sum of the weights cut to an integer, 5,125, although "
                      "5,126 rows are used; R's lm counts the rows. Stata's coefficients and standard errors are "
                      "the same numbers",
}
