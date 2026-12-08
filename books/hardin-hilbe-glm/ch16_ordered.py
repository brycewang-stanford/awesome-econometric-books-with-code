# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 16 — The ordered-response family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 16, with StatsPAI. Stata reference run:
# [`stata/ch16.do`](stata/ch16.do) (needs `gologit2` from SSC).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `ologit y x1 x2` | `sp.ologit("y ~ x1 + x2", data=d)` |
# | `oprobit y x1 x2` | `sp.oprobit("y ~ x1 + x2", data=d)` |
# | `gologit2 y x1 x2` | `sp.gologit(d, formula="y ~ x1 + x2")` |
# | `gologit2 ..., link(probit)` | `sp.gologit(..., link="probit")` |
# | `gologit2 ..., npl(foreign)` (partial proportional odds) | `sp.gologit(..., npl="foreign")` |
# | `test [1=2]` after `gologit2` | `sp.test(fit, ["1:x1 = 2:x1", "1:x2 = 2:x2"])` |
# | `estat ic` | `fit.model_info["log_likelihood"]`, `["aic"]`, `["bic"]` |
#
# `test [1=2]` tests that the coefficients of the two equations are equal,
# the constants excepted; `sp.test` takes the equalities one by one.
#
# The synthetic ordered data of Section 16.5 are drawn in Python
# ([`hhsim.py`](hhsim.py)) and read by the Stata run from CSV.
#
# **Not covered:** the ordered models with the log-log, complementary
# log-log and cauchit links (`oglm`; `sp.gologit` and `sp.ologit` have the
# logit and probit links only); the continuation-ratio model (`ocratio`);
# the Brant test (`brant`, user-written); the plots of predicted
# probabilities.
#
# Original code for this chapter: [`ordered.do`](original/ordered.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

PARITY_NOTES = {
    "ex16_7_gologit": "coefficients match; StatsPAI 1.47.0's standard errors are up to 0.2% off (the Hessian of a model with price, in dollars, among the regressors); an analytic-gradient Hessian gives Stata's values, and so does StatsPAI main",
    "ex16_7_ppo": "as ex16_7_gologit (standard errors up to 0.03% off in 1.47.0; StatsPAI main matches Stata)",
}

from glm4_data import read
from hhfit import allp, scalars
from hhsim import data


def eqs(fit, outcomes, xs):
    """The coefficients of ``sp.gologit``'s equations in Stata's order."""
    return [f"{k}:{v}" for k in outcomes for v in list(xs) + ["_cons"]]


# %% [markdown]
# ## 16.5 Synthetic data
#
# 100 observations of a four-category outcome: the ordered logit, the
# ordered probit and the generalized ordered logit models, and the Wald
# test that the generalized model's equations have equal coefficients
# (proportional odds).

# %%
sim = data("ordered")
xs = ["x1", "x2"]
cuts = ["/cut1", "/cut2", "/cut3"]
ex16_5_ologit = allp(sp.ologit("ys ~ x1 + x2", data=sim), xs + cuts)
ex16_5_oprobit = allp(sp.oprobit("ys ~ x1 + x2", data=sim), xs + cuts)
go = sp.gologit(sim, formula="ys ~ x1 + x2")
ex16_5_gologit = allp(go, eqs(go, (1, 2, 3), xs))
t = sp.test(go, [f"1:{v} = {k}:{v}" for k in (2, 3) for v in xs])
ex16_5_gologit_test = scalars(chi2=t["chi2"], df=t["df"][0])
go.summary()

# %% [markdown]
# ## 16.6 Automobile data
#
# Repair record (rep78, with the categories 1–3 merged) on foreign,
# length and displacement.

# %%
auto = read("auto")
auto.loc[auto["rep78"] <= 3, "rep78"] = 3
auto = auto.dropna(subset=["rep78"])
xs = ["foreign", "length", "displacement"]
f = "rep78 ~ " + " + ".join(xs)
ex16_6_ologit = allp(sp.ologit(f, data=auto), xs + ["/cut1", "/cut2"])
ex16_6_oprobit = allp(sp.oprobit(f, data=auto), xs + ["/cut1", "/cut2"])
go = sp.gologit(auto, formula=f)
ex16_6_gologit = allp(go, eqs(go, (3, 4), xs))
t = sp.test(go, [f"3:{v} = 4:{v}" for v in xs])
ex16_6_gologit_test = scalars(chi2=t["chi2"], df=t["df"][0])
gp = sp.gologit(auto, formula=f, link="probit")
ex16_6_goprobit = allp(gp, eqs(gp, (3, 4), xs))
go.summary()

# %% [markdown]
# ## 16.7 Partial proportional-odds models
#
# Head room rounded to four categories: the ordered logit, the
# generalized ordered logit and the partial proportional-odds model in
# which only `foreign` differs between the equations.

# %%
auto = read("auto")
auto["headsize"] = (auto["headroom"] + 0.5).astype(int)
auto.loc[auto["headsize"] == 5, "headsize"] = 4
xs = ["foreign", "mpg", "price", "displacement"]
f = "headsize ~ " + " + ".join(xs)
ex16_7_ologit = allp(sp.ologit(f, data=auto), xs + ["/cut1", "/cut2"])
go = sp.gologit(auto, formula=f)
ex16_7_gologit = allp(go, eqs(go, (2, 3), xs))
ppo = sp.gologit(auto, formula=f, npl="foreign")
ex16_7_ppo = allp(ppo, eqs(ppo, (2, 3), xs))
ppo.summary()

# %% [markdown]
# ## 16.8 Education and religiosity
#
# The ordered logit of the education level and its information criteria.

# %%
edr = read("edreligion")
xs = ["religious", "kids", "age", "male"]
ol = sp.ologit("educlevel ~ " + " + ".join(xs), data=edr)
ex16_8_ologit = allp(ol, xs + ["/cut1", "/cut2"])
mi = ol.model_info
ex16_8_ic = scalars(ll=mi["log_likelihood"], aic=mi["aic"], bic=mi["bic"])
ol.summary()
