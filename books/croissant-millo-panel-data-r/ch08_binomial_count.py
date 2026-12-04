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
# # Chapter 8 — Panel models for limited dependent variables
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 8, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch08.do`](stata/ch08.do). Code from `?Reelection`,
# `?MagazinePrices`, `?Donors` and `?GiantsShoulders`.
#
# | R (`stats`, `survival`, `plm`, `pglm`) | StatsPAI | Stata |
# |---|---|---|
# | `glm(family = binomial)` (logit, probit) | `sp.logit`, `sp.probit` | `logit`, `probit` |
# | `pglm(family = binomial, model = "random")` (20-point Gauss–Hermite) | `sp.panel_logit/probit(method="re", n_quadrature=20)` | `xtlogit/xtprobit, re intmethod(ghermite) intpoints(20)` |
# | `survival::clogit(... + strata(id))` | `sp.clogit(group="id")` | `clogit, group(id)` |
# | `plm(...)` (within) | `sp.panel(method="fe")` | `xtreg, fe` |
# | `pldv(model = "random")` (random-effects tobit, censored at 0) | `sp.xttobit(ll=0)` | `xttobit, ll(0)` |
# | `pglm(family = negbin, model = "within")` | `sp.xtnbreg(model="fe")` | `xtnbreg, fe` |
#
# Not compared: Example 8-4, `pldv(model = "fd")`, Honoré's trimmed
# estimator of the fixed-effects tobit (no StatsPAI or official Stata
# command). Where a model has many factor dummies, the slopes the book
# reports are compared.
#
# Original code for this chapter: [`Ch8.R`](original/Codes/Ch8.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import scalars, subset

# %% [markdown]
# ## Example 8-1 — Re-election of governments and fiscal deficits
#
# Pooled logit and probit on the "narrow" sample, then random-effects logit
# and probit (countries).

# %%
re_ = read_data("Reelection")
re_["cid"] = re_.country.astype("category").cat.codes + 1
nar = re_[re_.narrow == 1].copy()
X = ["ddefterm", "ddefey", "gdppc", "dev", "nd", "maj"]
F = "reelect ~ " + " + ".join(X)
ex8_1_logit = sp.logit(F, data=nar)
ex8_1_probit = sp.probit(F, data=nar)
ex8_1_relogit = sp.panel_logit(nar, "reelect", X, id="cid", time="year", method="re", n_quadrature=20)
ex8_1_reprobit = sp.panel_probit(nar, "reelect", X, id="cid", time="year", method="re", n_quadrature=20)
print(pd.DataFrame({"logit": ex8_1_logit.params, "re logit": ex8_1_relogit.params}))

# %% [markdown]
# ## Example 8-3 — Magazine price changes
#
# Logit, logit with magazine dummies, and the conditional logit.

# %%
mp = read_data("MagazinePrices")
inc = mp[mp.included == 1].copy()
ex8_3_logit = sp.logit("change ~ length + cuminf + cumsales", data=inc)
ex8_3_logit_fe = subset(sp.logit("change ~ C(magazine) + length + cuminf + cumsales", data=inc),
                        ["length", "cuminf", "cumsales"])
ex8_3_clogit = sp.clogit(data=inc, y="change", x=["length", "cuminf", "cumsales"], group="id")
# `sp.clogit` keeps only the strata with exactly one change, as in a
# choice model; `survival::clogit` and Stata's `clogit` also use the 32
# magazines with two price changes in three spells (see PARITY_NOTES).
print(pd.DataFrame({"logit": ex8_3_logit.params, "FE logit": ex8_3_logit_fe.params,
                    "cond. logit": ex8_3_clogit.params}))

# %% [markdown]
# ## Example 8-5 — Donations in a laboratory experiment
#
# The within estimator by donor, and the random-effects tobit (donations
# censored at zero). `treatment * prcontr - prcontr` is the treatment
# dummies and an interaction of every treatment with `prcontr`.

# %%
dn = read_data("Donors")
dn["sgift"] = (dn.treatment == "sgift").astype(float)
dn["lgift"] = (dn.treatment == "lgift").astype(float)
dn["vcm"] = (dn.treatment == "vcm").astype(float)
dn["prc"] = (dn.prcontr == "yes").astype(float)
for t in ("vcm", "sgift", "lgift"):
    dn[t + "_prc"] = dn[t] * dn.prc
dn["obs"] = dn.groupby("id").cumcount() + 1
X1 = ["sgift", "lgift", "prc"]
X2 = ["sgift", "lgift", "vcm_prc", "sgift_prc", "lgift_prc"]
ex8_5_t31 = sp.panel(dn, "donation ~ " + " + ".join(X1), entity="id", time="obs", method="fe")
ex8_5_t32 = sp.panel(dn, "donation ~ " + " + ".join(X2), entity="id", time="obs", method="fe")
tob_a = sp.xttobit(dn, "donation", X1, id="id", ll=0)
tob_b = sp.xttobit(dn, "donation", X2, id="id", ll=0)
ex8_5_t5a = subset(tob_a, X1 + ["_cons"])
ex8_5_t5b = subset(tob_b, X2 + ["_cons"])
ex8_5_t5a_sigma = scalars(sigma_u=tob_a.params["sigma_u"], sigma_e=tob_a.params["sigma_e"])
ex8_5_t5b_sigma = scalars(sigma_u=tob_b.params["sigma_u"], sigma_e=tob_b.params["sigma_e"])
print(pd.DataFrame({"within": ex8_5_t31.params, "RE tobit": tob_a.params}))

# %% [markdown]
# ## Example 8-6 — Standing on the shoulders of giants: citations
#
# Articles whose cited materials moved into a biological resource centre
# (BRC), and matched controls. OLS on log(1 + citations) with age dummies,
# then with pair and year dummies; negative binomial models with pair fixed
# effects and with article fixed effects (conditional likelihood).

# %%
gs = read_data("GiantsShoulders")
gs["age"] = gs.year - gs.pubyear
gs["brcd"] = (gs.brc == "yes").astype(float)
gs["window"] = ((gs.brc == "yes") & ((gs.brcyear - gs.year).abs() <= 1)).astype(float)
gs["post_brc"] = ((gs.brc == "yes") & (gs.year - gs.brcyear > 1)).astype(float)
gs.loc[gs.age == 31, "age"] = 0
gs.loc[gs.year < 1975, "year"] = 1970
gs.loc[(gs.year >= 1975) & (gs.year < 1980), "year"] = 1975
gs["lcit"] = np.log1p(gs.citations)
K = ["brcd", "window", "post_brc"]
ex8_6_t3c1 = subset(sp.regress("lcit ~ C(age) + brcd + window + post_brc", data=gs), K)
ex8_6_t3c2 = subset(sp.regress("lcit ~ C(age) + C(pair) + C(year) + brcd + window + post_brc", data=gs), K)
D = pd.get_dummies(gs[["age", "year"]].astype(str), drop_first=True, dtype=float)
D.columns = [c.replace("_", "") for c in D.columns]
gs = pd.concat([gs, D], axis=1)
nb_pair = sp.xtnbreg(data=gs, y="citations", x=K + list(D.columns), entity="pair", model="fe")
ex8_6_t3c3 = subset(nb_pair, K)
nb_art = sp.xtnbreg(data=gs, y="citations", x=["window", "post_brc"] + list(D.columns), entity="article",
                    model="fe")
ex8_6_t3c4 = subset(nb_art, ["window", "post_brc"])
print(pd.DataFrame({"ols": ex8_6_t3c2.params, "nb pair": ex8_6_t3c3.params}))

# %%
PARITY_NOTES = {
    "ex8_3_clogit": "sp.clogit keeps only the choice sets with exactly one positive outcome "
    "(149 of the 181 informative magazines; 32 changed price twice): length 5.692 vs 1.0177 in "
    "Stata and survival::clogit (the book), which use every stratum with a mix of 0s and 1s; "
    "a StatsPAI problem (see the problem file)",
}
