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
# # Chapter 19 — Limited dependent variables: truncation, censoring, sample selection, durations
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 19, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch19.do`](stata/ch19.do).
#
# Greene publishes no code for this chapter. The examples use Fair's
# affairs data (Table F18.1: Y = number of affairs in the past year,
# Z2 age, Z3 years married, Z5 religiousness, Z7 occupation, Z8
# self-rated happiness of the marriage), the Mroz data (F5.1), the Swiss
# railroads (F19.1), Kennan's strike durations (F19.2) and LaLonde's
# training data (F19.3); the ids number the examples of this port, not
# Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `tobit y x, ll(0)` | `sp.tobit(df, y, x, ll=0)` |
# | `truncreg y x, ll(0)` | `sp.truncreg(df, y, x, ll=0)` |
# | `heckman y x, select(s = z) twostep` / ML | `sp.heckman(df, y, x, select=s, z=z, method="twostep"/"mle")` |
# | `xtfrontier y x, ti cost` | `sp.xtfrontier(df, y, x, id=..., time=..., model="ti", cost=True)` |
# | `streg x, dist(weibull) time` | `sp.survreg(data=df, duration=..., event=..., x=[...], dist="weibull")` |
# | `teffects psmatch (y) (t x, logit), atet` | `sp.psmatch2(df, treat=..., covariates=..., outcome=...)` |
#
# **Parameterisations.** `sp.survreg` reports log σ of the accelerated
# failure time model; Stata's `streg, time` reports ln p = −log σ for the
# Weibull and ln σ for the log-normal. `sp.tobit` and `sp.truncreg` report
# σ; Stata reports σ (`/sigma`) too. `sp.xtfrontier` reports
# ln σ_u and ln σ_v; Stata reports ln σ² = 2 ln σ for both, or with its
# own transformations, compared below as 2 ln σ.
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from gr_data import read
from grfit import named, scalars, table

PARITY_NOTES = {
    "sec19_3_ml": "estimates and log likelihood match to 1e-7; the standard errors differ by up to "
                  "0.2% (LFP_WA2 6.692e-4 vs 6.680e-4). An independent finite-difference Hessian of the "
                  "same likelihood reproduces Stata's, so sp.heckman(method='mle')'s information matrix is off",
    "sec19_4": "estimates and log likelihood (524.79109) match; the standard errors are 0.73-1.14 times "
               "Stata's. An independent finite-difference Hessian of the Pitt-Lee likelihood reproduces "
               "Stata's (0.021435 for LNQP), so sp.xtfrontier's Richardson Hessian is off",
}

# %% [markdown]
# ## 19.1 — Fair's extramarital affairs: Tobit (Table F18.1)
#
# The number of affairs, censored at zero, on age, years married,
# religiousness, occupation and the rating of the marriage. Stata:
# `tobit Y Z2 Z3 Z5 Z7 Z8, ll(0)`.

# %%
fair = read("F18.1")
zx = ["Z2", "Z3", "Z5", "Z7", "Z8"]
tb = sp.tobit(fair, "Y", zx, ll=0)
print(tb.params, tb.std_errors)


def tobit_fit(r, y):
    """sp.tobit as pall exports Stata's tobit: y_x, y__cons and the variance
    /var(e.y) = sigma^2 (standard error 2 sigma se(sigma))."""
    b = {(f"{y}__cons" if k == "const" else f"{y}_{k}"): v for k, v in r.params.items() if k != "sigma"}
    se = {(f"{y}__cons" if k == "const" else f"{y}_{k}"): v for k, v in r.std_errors.items() if k != "sigma"}
    sig, ssig = float(r.params["sigma"]), float(r.std_errors["sigma"])
    b[f"/_var(e.{y})"], se[f"/_var(e.{y})"] = sig ** 2, 2 * sig * ssig
    return table(b, se, int(r.n_obs) if hasattr(r, "n_obs") else None)


sec19_1 = tobit_fit(tb, "Y")

# %% [markdown]
# ## 19.2 — Hours of work of married women: Tobit and truncated regression (Mroz)
#
# Annual hours on children under 6, children 6–18, age, education and
# non-wife income ($1,000s): Tobit for all 753 women, and the truncated
# regression for the 428 who work. Stata: `tobit WHRS KL6 K618 WA WE NWINC, ll(0)`,
# `truncreg WHRS KL6 K618 WA WE NWINC if WHRS > 0, ll(0)`.

# %%
mroz = read("F5.1")
mroz["NWINC"] = (mroz["FAMINC"] - mroz["WHRS"] * mroz["WW"]) / 1000
hx = ["KL6", "K618", "WA", "WE", "NWINC"]
tw = sp.tobit(mroz, "WHRS", hx, ll=0)
sec19_2_tobit = tobit_fit(tw, "WHRS")
tr = sp.truncreg(mroz[mroz["WHRS"] > 0], "WHRS", hx, ll=0)
# Stata's truncreg reports sigma; sp.truncreg ln sigma (sigma's SE by the delta method)
sig = float(np.exp(tr.params["ln_sigma"]))
b = {("eq1__cons" if k == "_cons" else f"eq1_{k}"): v for k, v in tr.params.items() if k != "ln_sigma"}
se = {("eq1__cons" if k == "_cons" else f"eq1_{k}"): v for k, v in tr.std_errors.items() if k != "ln_sigma"}
b["/_sigma"], se["/_sigma"] = sig, sig * float(tr.std_errors["ln_sigma"])
sec19_2_trunc = table(b, se, int(tr.nobs))
print(sec19_2_tobit, sec19_2_trunc, sep="\n\n")

# %% [markdown]
# ## 19.3 — Wages of married women with sample selection: Heckman (Mroz)
#
# ln wage on experience, its square, education and living in a city;
# participation on age, age², family income ($10,000s), education and
# children at home. Two-step and maximum likelihood. Stata:
# `heckman lnw AX AX2 WE CIT, select(LFP = WA WA2 FAMINC10 WE KIDS) twostep` and ML.

# %%
mroz["lnw"] = np.log(mroz["WW"].where(mroz["LFP"] == 1))
mroz["AX2"] = mroz["AX"] ** 2
mroz["WA2"] = mroz["WA"] ** 2
mroz["FAMINC10"] = mroz["FAMINC"] / 10000
mroz["KIDS"] = ((mroz["KL6"] + mroz["K618"]) > 0).astype(float)
wx = ["AX", "AX2", "WE", "CIT"]
sz = ["WA", "WA2", "FAMINC10", "WE", "KIDS"]
h2 = sp.heckman(mroz, "lnw", wx, select="LFP", z=sz, method="twostep")
hm = sp.heckman(mroz, "lnw", wx, select="LFP", z=sz, method="mle")
print(h2.params, h2.std_errors, hm.params, hm.std_errors, sep="\n\n")
# two-step: the wage equation and the coefficient of the inverse Mills ratio
# (sp.heckman's two-step result does not report the first-step probit)
m2 = {"const": "lnw__cons", **{x: f"lnw_{x}" for x in wx}, "lambda (IMR)": "/mills_lambda"}
sec19_3_twostep = named(h2, m2)
mml = {"const": "lnw__cons", **{x: f"lnw_{x}" for x in wx}, "select:const": "LFP__cons",
       **{f"select:{z}": f"LFP_{z}" for z in sz}, "athrho": "/_athrho", "lnsigma": "/_lnsigma"}
sec19_3_ml = named(hm, mml)

# %% [markdown]
# ## 19.4 — Swiss railroads: a panel stochastic cost frontier (Table F19.1)
#
# ln cost on ln passenger and ln freight output and the ln prices of
# labour and capital (relative to energy), with time-invariant
# half-normal inefficiency (Pitt and Lee). Stata's `ti` model is
# truncated normal; with μ constrained to zero it is Pitt and Lee's. The
# frontier coefficients are compared with their standard errors, σ_u and
# σ_v as numbers. Stata: `constraint 2 [mu]_cons = 0`,
# `xtfrontier LNCT LNQP LNQF LNPL LNPK, ti cost constraints(2)`.

# %%
rail = read("F19.1")
fr = sp.xtfrontier(rail, "LNCT", ["LNQP", "LNQF", "LNPL", "LNPK"], id="RAILROAD", time="YEAR",
                   model="ti", cost=True)
print(fr.params, fr.std_errors)
sec19_4 = named(fr, {k: k for k in ["LNQP", "LNQF", "LNPL", "LNPK", "_cons"]})
sec19_4_sigma = scalars(sigma_u=np.exp(fr.params["ln_sigma_u"]), sigma_v=np.exp(fr.params["ln_sigma_v"]))

# %% [markdown]
# ## 19.5 — Strike durations and the business cycle (Table F19.2)
#
# Kennan's 62 strikes, duration in days on an index of unanticipated
# industrial production, all completed: Weibull, exponential and
# log-normal accelerated failure time models. Stata:
# `stset T`, `streg PROD, dist(weibull) time` and so on.

# %%
strk = read("F19.2")
strk["d"] = 1
wb = sp.survreg(data=strk, duration="T", event="d", x=["PROD"], dist="weibull")
ex = sp.survreg(data=strk, duration="T", event="d", x=["PROD"], dist="exponential")
ln = sp.survreg(data=strk, duration="T", event="d", x=["PROD"], dist="lognormal")


def streg_fit(r, aux):
    """sp.survreg as pall exports streg, time: _t_PROD, _t__cons and the
    ancillary parameter (ln p = -log sigma for the Weibull, ln sigma for the log-normal)."""
    b = {"_t_PROD": r.params["PROD"], "_t__cons": r.params["_cons"]}
    se = {"_t_PROD": r.std_errors["PROD"], "_t__cons": r.std_errors["_cons"]}
    if aux == "ln_p":
        b["/_ln_p"], se["/_ln_p"] = -r.params["log(sigma)"], r.std_errors["log(sigma)"]
    elif aux == "lnsigma":
        b["/_lnsigma"], se["/_lnsigma"] = r.params["log(sigma)"], r.std_errors["log(sigma)"]
    return table(b, se, len(strk))


sec19_5_weibull = streg_fit(wb, "ln_p")
sec19_5_exponential = streg_fit(ex, None)
sec19_5_lognormal = streg_fit(ln, "lnsigma")
print(sec19_5_weibull, sec19_5_lognormal, sep="\n\n")

# %% [markdown]
# ## 19.6 — LaLonde's training program: propensity score matching (Table F19.3)
#
# The 185 trainees against the 2,490 PSID controls: a logit propensity
# score on age, education (and their squares), married, black, Hispanic,
# earnings in 1974 and 1975 (and their squares) and black × unemployed in
# 1974; then the effect on 1978 earnings for the treated by one nearest
# neighbour on the score, with replacement. Stata:
# `logit T ...`, `teffects psmatch (RE78) (T ..., logit), atet`.

# %%
lal = read("F19.3")
px = ["AGE", "AGE2", "EDUC", "EDUC2", "MARR", "BLACK", "HISP", "RE74", "RE75", "RE742", "RE752", "BLACKU74"]
sec19_6_pscore = sp.logit("T ~ " + " + ".join(px), data=lal)
pm = sp.psmatch2(lal, treat="T", covariates=px, outcome="RE78", neighbor=1)
sec19_6_att = float(pm.att)
print(sec19_6_pscore.params, pm.att, sep="\n\n")
