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
# # Chapter 7 — Models with limited dependent variables
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# **Data.** `benefits` (4,877 US blue-collar workers who lost their job,
# 1982–91), `wtp` (312 answers to a double-bounded willingness-to-pay
# survey, Portugal 1997), `patents` (181 firms, 1991) and `tobacco` (2,724
# Belgian households, 1995/96); the same files in the 2nd and the 5th
# edition.
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `glm(..., family=binomial)` | `sp.logit(...)` | `logit` |
# | `glm(..., family=binomial(link="probit"))` | `sp.probit(...)` | `probit` |
# | `polr(..., method="probit")` | `sp.oprobit(...)` | `oprobit` |
# | `glm(..., family=poisson)` | `sp.poisson(...)` | `poisson` |
# | `coeftest(quasipoisson, vcovHC(type="HC0"))` | `sp.poisson(..., robust="robust")` | `poisson ..., vce(robust)` |
# | `glm.nb(...)` (NegBin II) | `sp.nbreg(...)` | `nbreg` |
# | `nbreg ..., dispersion(constant)` (NegBin I, Negash) | `sp.nbreg(..., dispersion="constant")` | `nbreg ..., dispersion(constant)` |
# | `censReg(...)` | `sp.tobit(..., ll=0)` | `tobit ..., ll(0)` |
# | `selection(..., method="2step")` | `sp.heckman(..., method="twostep")` | `heckman ..., twostep` |
#
# **How the numbers compare with the book's.** R's HC0 sandwich for the
# quasi-Poisson model has no n/(n−1) factor; Stata's `vce(robust)` and
# StatsPAI's `robust="robust"` do, so those standard errors are larger by
# √(181/180) than R's.
#
# Table numbers are those of Negash's code where it gives them (7.2, 7.9–7.12);
# the other ids number the examples in order.
#
# **Not covered.** The credit-rating models (the 5th edition's `credit`
# data with no open copy). The intercept-only ordered probit of the
# willingness-to-pay data: `sp.oprobit` refuses a model with no regressors
# (see the notes on StatsPAI); its cut points are shown in closed form
# below, not compared.
#
# Original code for this chapter:
# [`negash-r/chapter07.R`](original/negash-r/chapter07.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as st
import statspai as sp
from vb_data import read
from vbfit import Fit, scalars

# %% [markdown]
# ## Table 7.2 — Binary choice models for applying for unemployment benefits
#
# The linear probability model, logit and probit.
# Stata: `regress y rr rrsq age agesq ...`, `logit y ...`, `probit y ...`

# %%
ben = read("benefits")
ben["agesq"] = ben["age"] ** 2 / 10
ben["rrsq"] = ben["rr"] ** 2
xb = ("rr + rrsq + age + agesq + tenure + slack + abol + seasonal + head + married + dkids + dykids"
      " + smsa + nwhite + yrdispl + school12 + male + statemb + stateur")
ex7_2_lpm = sp.regress("y ~ " + xb, data=ben)
ex7_2_logit = sp.logit("y ~ " + xb, data=ben)
ex7_2_probit = sp.probit("y ~ " + xb, data=ben)
print(ex7_2_logit.summary())

# %% [markdown]
# ## Goodness of fit of the logit model (after Table 7.2)
#
# Log likelihoods (model and constant only), McFadden's pseudo R², and the
# cross-tabulation of actual and predicted outcomes (predicted 1 when the
# fitted probability exceeds 0.5). Stata: `e(ll)`, `e(ll_0)`, `e(r2_p)`
# after `logit`; `predict p` and the four counts.

# %%
p_hat = np.asarray(ex7_2_logit.predict(ben))
y = ben["y"].to_numpy()
yhat = (p_hat > 0.5).astype(int)
d = ex7_2_logit.model_info
ex7_3 = scalars(ll=d["ll"], ll_0=d["ll_null"], r2_p=d["pseudo_r2"],
                n00=np.sum((y == 0) & (yhat == 0)), n01=np.sum((y == 0) & (yhat == 1)),
                n10=np.sum((y == 1) & (yhat == 0)), n11=np.sum((y == 1) & (yhat == 1)))
ex7_3

# %% [markdown]
# ## Ordered probit for willingness to pay
#
# The outcome codes the answers to the two bids: 1 (no, no), 2 (no, yes),
# 3 (yes, no), 4 (yes, yes). Stata: `oprobit depvar age female income`

# %%
wtp = read("wtp")
ex7_5 = sp.oprobit("depvar ~ age + female + income", data=wtp)
print(ex7_5.summary())

# %% [markdown]
# Without regressors (R: `polr(wtp ~ 1, method="probit")`, Stata
# `oprobit depvar`) the cut points are the normal quantiles of the
# cumulative shares; `sp.oprobit("depvar ~ 1")` raises an error, so they
# are computed here in closed form and not compared.

# %%
shares = wtp["depvar"].value_counts(normalize=True).sort_index().cumsum().iloc[:-1]
wtp_cuts_closed_form = pd.Series(st.norm.ppf(shares), index=[f"cut{k}" for k in range(1, 4)])
wtp_cuts_closed_form

# %% [markdown]
# ## Poisson and negative binomial models for patents
#
# Stata: `poisson p91 lr91 aerosp chemist computer machines vehicles japan
# us`, the same with `vce(robust)`, `nbreg ...` (NegBin II) and
# `nbreg ..., dispersion(constant)` (NegBin I). The overdispersion
# parameter is compared on Stata's scale, ln α (NegBin II) and ln δ
# (NegBin I).

# %%
pat = read("patents")
fp = "p91 ~ lr91 + aerosp + chemist + computer + machines + vehicles + japan + us"
ex7_6_poisson = sp.poisson(fp, data=pat)
ex7_6_poisson_rob = sp.poisson(fp, data=pat, robust="robust")
ex7_6_nb2 = sp.nbreg(fp, data=pat)
ex7_6_nb1 = sp.nbreg(fp, data=pat, dispersion="constant")
print(ex7_6_nb2.summary())
print(ex7_6_nb1.summary())
ex7_6_nb2_lnalpha = Fit(pd.Series({"ln_alpha_nb2": np.log(ex7_6_nb2.model_info["dispersion"])}),
                        pd.Series({"ln_alpha_nb2": ex7_6_nb2.model_info["se_lnalpha"]}))
ex7_6_nb1_lndelta = Fit(pd.Series({"lndelta": np.log(ex7_6_nb1.model_info["dispersion"])}),
                        pd.Series({"lndelta": ex7_6_nb1.model_info["se_lndelta"]}))
ex7_6_nb1_lndelta

# %% [markdown]
# ## Table 7.9 — Tobit models for budget shares of alcohol and tobacco
#
# Stata: `tobit share1 age nadults nkids nkids2 lnx agelnx nadlnx, ll(0)`
# and the same for `share2`.

# %%
tob = read("tobacco")
X = ["age", "nadults", "nkids", "nkids2", "lnx", "agelnx", "nadlnx"]
tob["agelnx"] = tob["age"] * tob["lnx"]
tob["nadlnx"] = tob["nadults"] * tob["lnx"]
ex7_9_alc = sp.tobit(tob, y="share1", x=X, ll=0)
ex7_9_tob = sp.tobit(tob, y="share2", x=X, ll=0)
print(ex7_9_alc.summary())

# %% [markdown]
# ## Tables 7.10–7.12 — OLS on the positive shares, probit models for
# positive shares, and the two-step (Heckman) estimates
#
# Stata: `regress share1 ... if share1 > 0`; `probit d1 ... bluecol
# whitecol`; `heckman share1 ..., select(d1 = ... bluecol whitecol) twostep`

# %%
Z = X + ["bluecol", "whitecol"]
ex7_10_alc_ols = sp.regress("share1 ~ " + " + ".join(X), data=tob[tob.share1 > 0])
ex7_10_tob_ols = sp.regress("share2 ~ " + " + ".join(X), data=tob[tob.share2 > 0])
ex7_11_alc_probit = sp.probit("d1 ~ " + " + ".join(Z), data=tob)
ex7_11_tob_probit = sp.probit("d2 ~ " + " + ".join(Z), data=tob)
ex7_12_alc = sp.heckman(tob, y="share1", x=X, select="d1", z=Z, method="twostep")
ex7_12_tob = sp.heckman(tob, y="share2", x=X, select="d2", z=Z, method="twostep")
print(ex7_12_alc.summary())
