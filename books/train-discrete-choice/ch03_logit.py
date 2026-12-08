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
# # Chapter 3 — Logit (Exercise 1: choice of heating system)
#
# Kenneth Train, *Discrete Choice Methods with Simulation* (2nd ed., 2009),
# Chapter 3, through Train's Exercise 1 as written up in R by Train and
# Croissant (package mlogit), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (mlogit) | StatsPAI | Stata |
# |---|---|---|
# | `mlogit(depvar ~ ic + oc \| 0, H)` | `sp.clogit("chosen ~ ic + oc", group="idcase")` | `clogit chosen ic oc, group(idcase)` |
# | `mlogit(depvar ~ ic + oc, H, reflevel = "hp")` | `sp.clogit` with a dummy for each alternative but `hp` | `clogit` with the same dummies (= `cmclogit ..., basealternative(hp)`) |
# | `mlogit(depvar ~ oc + ic \| income, ...)` | `sp.clogit` with income × alternative dummies | `clogit` with the same terms (= `cmclogit ..., casevars(income)`) |
# | `lrtest`, `waldtest` | `sp.lrtest`, `sp.test` | `lrtest`, `test` |
# | `coef(m)["oc"]/coef(m)["ic"]` | `sp.nlcom(m, "oc/ic")` | `nlcom _b[oc]/_b[ic]` |
# | `fitted(m, outcome = FALSE)`, `predict(m, newdata)` | `m.predicted_probs`; `m.predict(newdata)`, the probability within each household (StatsPAI 1.48.0; before, the index `xb`) | `predict p, pc1` |
#
# The data are `Heating` (900 households in California choosing among
# five heating systems: gas central `gc`, gas room `gr`, electric central
# `ec`, electric room `er`, heat pump `hp`), in long form with the
# alternatives in alphabetical order, as R's `dfidx` sorts them. The
# alternative-specific constants are built by hand: `asc_<alt>` is 1 for
# that alternative. Every estimate below is the book's to the printed
# digits (`ic` −0.00623, `oc` −0.00458 in the first model).
#
# **Not covered:** the score test of `scoretest(mc, mi2)` (no StatsPAI
# function and no Stata command).
#
# Original code for this chapter: [`e1.mlogit.R`](original/mlogit/inst/doc/e1.mlogit.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dcm_data import read
from dcfit import lc, logit_probs, scalars, shares, to_long

heat = read("Heating")
heat["idcase"] = heat["idcase"].astype(int)
H = to_long(heat, ["ic", "oc", "pb"], case="idcase", choice="depvar")
ALTS = ["ec", "er", "gc", "gr", "hp"]
for a in ALTS:
    H[f"asc_{a}"] = (H["alt"] == a).astype(float)
    H[f"inc_{a}"] = H["income"] * H[f"asc_{a}"]
print(H.shape)


def asc(base):
    return [f"asc_{a}" for a in ALTS if a != base]


# %% [markdown]
# ## Exercise 1(a) — installation and operating cost, no constants
#
# `clogit chosen ic oc, group(idcase)`. Both coefficients are negative and
# significant; the mean predicted shares, though, are far from the observed
# ones (gas central is chosen by 63.7% of households).

# %%
ex3_1 = sp.clogit("chosen ~ ic + oc", data=H, group="idcase")
print(ex3_1.params, ex3_1.std_errors, sep="\n")
ex3_1_share = shares(ex3_1.predicted_probs, H["alt"])
print(ex3_1_share.params)

# %% [markdown]
# The ratio of the coefficients is the willingness to pay for a $1 lower
# operating cost a year in higher installation cost: 0.73.
# `nlcom _b[oc]/_b[ic]`.

# %%
ex3_1_wtp = lc(sp.nlcom(ex3_1, "oc/ic"))
print(ex3_1_wtp.params, ex3_1_wtp.std_errors)

# %% [markdown]
# ## Exercise 1(b) — lifecycle cost with a 12% discount rate
#
# `lcc = ic + oc/0.12`, then the likelihood-ratio test of this
# restriction against model (a): `lrtest`.

# %%
H["lcc"] = H["ic"] + H["oc"] / 0.12
ex3_2 = sp.clogit("chosen ~ lcc", data=H, group="idcase")
print(ex3_2.params)
ex3_2_lr = sp.lrtest(ex3_2, ex3_1).chi2
print(ex3_2_lr)

# %% [markdown]
# ## Exercise 1(c) — alternative-specific constants, heat pump as the base
#
# `clogit chosen ic oc asc_ec asc_er asc_gc asc_gr, group(idcase)`, the same
# model as `cmclogit chosen ic oc, basealternative(hp)`. With constants the
# mean predicted shares equal the observed shares (a property of the logit
# with constants).

# %%
ex3_3 = sp.clogit("chosen ~ ic + oc + " + " + ".join(asc("hp")), data=H, group="idcase")
print(ex3_3.params, ex3_3.std_errors, sep="\n")
ex3_3_share = shares(ex3_3.predicted_probs, H["alt"])
print(ex3_3_share.params)

# %% [markdown]
# The willingness to pay `oc/ic` is now 4.56: a $1 lower operating cost a
# year is worth $4.56 more at installation. Its inverse is the discount
# rate that makes the two consistent, 0.22.

# %%
ex3_3_wtp = lc(sp.nlcom(ex3_3, "oc/ic"))
ex3_3_r = lc(sp.nlcom(ex3_3, "ic/oc"))
print(ex3_3_wtp.params, ex3_3_r.params)

# %% [markdown]
# ## Exercise 1(d) — gas room as the base
#
# `update(mc, reflevel = "gr")`: the same model, so the cost coefficients do
# not move and the constants shift by the constant of `gr`.

# %%
ex3_4 = sp.clogit("chosen ~ ic + oc + " + " + ".join(asc("gr")), data=H, group="idcase")
print(ex3_4.params)

# %% [markdown]
# ## Exercise 1(e) — installation cost divided by income
#
# `mlogit(depvar ~ oc + I(ic / income), H)`: the base is the first
# alternative in R's order, `ec`.

# %%
H["icinc"] = H["ic"] / H["income"]
ex3_5 = sp.clogit("chosen ~ oc + icinc + " + " + ".join(asc("ec")), data=H, group="idcase")
print(ex3_5.params, ex3_5.std_errors, sep="\n")

# %% [markdown]
# ## Exercise 1(f) — income with alternative-specific coefficients
#
# `mlogit(depvar ~ oc + ic | income, H, reflevel = "hp")`: income enters
# with one coefficient per alternative but the base. Likelihood-ratio and
# Wald tests of model (c) against this one: the income terms are not
# significant.

# %%
inc = [f"inc_{a}" for a in ALTS if a != "hp"]
ex3_6 = sp.clogit("chosen ~ oc + ic + " + " + ".join(asc("hp") + inc), data=H, group="idcase")
print(ex3_6.params, ex3_6.std_errors, sep="\n")
ex3_6_lr = sp.lrtest(ex3_3, ex3_6).chi2
ex3_6_wald = sp.test(ex3_6, [f"{v}=0" for v in inc])["chi2"]
print(ex3_6_lr, ex3_6_wald)

# %% [markdown]
# ## Exercise 1(g) — probabilities computed by hand
#
# `X b`, `exp`, and the sum within each household, as the R code does with
# `model.matrix`: the mean of each column equals the shares of model (c).

# %%
X = H[["ic", "oc"] + asc("hp")].to_numpy()
p = logit_probs(X @ ex3_3.params[["ic", "oc"] + asc("hp")].to_numpy(), H["idcase"])
ex3_7_share = shares(p, H["alt"])
print(ex3_7_share.params)

# %% [markdown]
# ## Exercise 1(h) — a 10% rebate on the installation cost of heat pumps
#
# `predict(mc, newdata = Hn)`: the heat pump's share rises from 5.6% to
# 6.5%. `ex3_3.predict(newdata)` returns the choice probabilities within
# each household (Stata's `predict, pc1`; StatsPAI 1.47.0 returned the index).

# %%
Hn = H.copy()
Hn.loc[Hn["alt"] == "hp", "ic"] *= 0.9
ex3_8_share = shares(ex3_3.predict(Hn), Hn["alt"])
print(ex3_8_share.params)

# %% [markdown]
# ## Exercise 1(i) — a new alternative
#
# A sixth system, like electric central but with installation cost $200
# higher and operating cost 25% lower (and the constant of `ec`). Its
# mean probability, and the shares taken from the other five.

# %%
b = ex3_3.params
xb = H[["ic", "oc"] + asc("hp")].to_numpy() @ b[["ic", "oc"] + asc("hp")].to_numpy()
new = H[H["alt"] == "ec"].copy()
new["alt"] = "new"
xb_new = b["ic"] * (new["ic"] + 200) + b["oc"] * new["oc"] * 0.75 + b["asc_ec"]
xb_all = np.concatenate([xb, xb_new.to_numpy()])
case_all = np.concatenate([H["idcase"].to_numpy(), new["idcase"].to_numpy()])
alt_all = np.concatenate([H["alt"].to_numpy(), new["alt"].to_numpy()])
ex3_9_share = shares(logit_probs(xb_all, case_all), alt_all)
print(ex3_9_share.params)
