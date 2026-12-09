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
# # Chapter 6 — Endogeneity
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 6, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch06.do`](stata/ch06.do). Code from `?SeatBelt`,
# `?ForeignTrade` and `?TradeEU`.
#
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `plm(effect = "time")`, `effect = "twoways"` | `sp.feols("y ~ x \| year")`, `"\| state + year"` | `areg ..., absorb(year)`, `xtreg ... i.year, fe` |
# | `plm(y ~ x \| . - x1 + z, effect = "twoways")` | `sp.feols("y ~ w \| state + year \| x1 ~ z")` | `ivregress 2sls ... i.state i.year, small` |
# | `plm(y ~ x \| z, model = "within")` | `sp.xtivreg(method="fe")` | `xtivreg, fe` |
# | `plm(..., model = "random", inst.method = "baltagi")` | `sp.xtivreg(method="re", ec2sls=True)` | `xtivreg, ec2sls` |
# | `phtest(a, b)` | `sp.hausman` | `hausman` |
# | `plm(..., random.method = "ht")`, `inst.method = "am"` | `sp.xthtaylor(method="ht"/"amacurdy")` | `xthtaylor`, `amacurdy` |
#
# Not compared: in Example 6-2, `r1b` (EC2SLS with the instruments split
# into those uncorrelated and those correlated with the effects) and, in
# Example 6-4, `r12` (EC3SLS, a two-equation system): neither StatsPAI
# 1.48.0 nor Stata estimates them. The book's random-effects 2SLS uses
# Nerlove's variance components (`random.method = "nerlove"`); `sp.xtivreg`
# and Stata use Swamy–Arora's, so their EC2SLS numbers are not the book's.
#
# Original code for this chapter: [`Ch6.R`](original/Codes/Ch6.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import Fit, scalars, lc, subset

# %% [markdown]
# ## Example 6-1 — Seat belts and traffic fatalities
#
# The occupant fatality rate on seat-belt usage and controls, with year
# effects, with state and year effects, and with usage instrumented by the
# seat-belt laws (`ds`, `dp`, `dsp`); then the same IV model for
# non-occupants. 209 state-years have no usage rate.

# %%
sb = read_data("SeatBelt")
sb["occfat"] = np.log(sb.farsocc / (sb.vmtrural + sb.vmturban))
sb["noccfat"] = np.log(sb.farsnocc / (sb.vmtrural + sb.vmturban))
LOGS = ["usage", "percapin", "unemp", "meanage", "precentb", "precenth", "densrur", "densurb",
        "viopcap", "proppcap", "vmtrural", "vmturban", "fueltax"]
for v in LOGS:
    sb["l" + v] = np.log(sb[v])
W = " + ".join("l" + v for v in LOGS[1:]) + " + lim65 + lim70p + mlda21 + bac08"
ex6_1_ols = sp.feols(f"occfat ~ lusage + {W} | year", data=sb)
ex6_1_fe = sp.feols(f"occfat ~ lusage + {W} | state + year", data=sb)
ex6_1_ivfe = sp.feols(f"occfat ~ {W} | state + year | lusage ~ ds + dp + dsp", data=sb)
ex6_1_nivfe = sp.feols(f"noccfat ~ {W} | state + year | lusage ~ ds + dp + dsp", data=sb)
print(pd.DataFrame({m: [f.params["lusage"], f.std_errors["lusage"]] for m, f in
                    {"ols": ex6_1_ols, "fe": ex6_1_fe, "w2sls": ex6_1_ivfe, "nocc": ex6_1_nivfe}.items()},
                   index=["b", "se"]))

# %% [markdown]
# ## Example 6-2 — Import demand: within 2SLS and EC2SLS
#
# 31 countries, 1963–1986. Imports on the relative import price, GNP,
# lagged imports and lagged reserves, all four endogenous, with fourteen
# instruments (lags of macro aggregates and world variables). `lag()` is the
# previous year of the same country.

# %%
ft = read_data("ForeignTrade").sort_values(["country", "year"]).reset_index(drop=True)
for v in ("imports", "resimp", "consump", "cpi", "income", "gnp", "invest", "money", "reserves",
          "exports", "px"):
    ft["L" + v] = ft.groupby("country")[v].shift(1)
ft["cid"] = ft.country.astype("category").cat.codes + 1
ENDOG = ["pmcpi", "gnp", "Limports", "Lresimp"]
INST = ["Lconsump", "Lcpi", "Lincome", "Lgnp", "pm", "Linvest", "Lmoney", "gnpw", "pw",
        "Lreserves", "Lexports", "trend", "pgnp", "Lpx"]
ex6_2_w1 = sp.xtivreg(ft, "imports", endog=ENDOG, instruments=INST, id="cid", time="year", method="fe")
ex6_2_r1 = sp.xtivreg(ft, "imports", endog=ENDOG, instruments=INST, id="cid", time="year",
                      method="re", ec2sls=True)
ex6_2_hausman = scalars(chi2=sp.hausman(ex6_2_w1, ex6_2_r1)["statistic"])
print(pd.DataFrame({"within": ex6_2_w1.params, "ec2sls": ex6_2_r1.params}))

# %% [markdown]
# Short- and long-run price elasticities, β_pmcpi and β_pmcpi / (1 − β_lag(imports)).

# %%
ex6_2_lr_w1 = lc(sp.nlcom(ex6_2_w1, "_b[pmcpi] / (1 - _b[Limports])"))
ex6_2_lr_r1 = lc(sp.nlcom(ex6_2_r1, "_b[pmcpi] / (1 - _b[Limports])"))
print(ex6_2_lr_w1.params["est"], ex6_2_lr_r1.params["est"])

# %% [markdown]
# ## Example 6-3 — Gravity model of EU trade: Hausman–Taylor
#
# 91 country pairs, 1960–2001. Pooled OLS, within, random effects and the
# Hausman test; then Hausman–Taylor with `gdp`, `rlf`, `sim`, `cee`, `emu`
# and the common language `lan` correlated with the pair effect (`ht1`),
# with only `sim`, `cee`, `emu` and `lan` (`ht2`), and `ht2` with the
# Amemiya–MaCurdy instruments.

# %%
te = read_data("TradeEU")
GRAV = "trade ~ gdp + dist + rer + rlf + sim + cee + emu + bor + lan"
ex6_3_ols = sp.panel(te, GRAV, entity="pair", time="year", method="pooled")
ex6_3_fe = sp.panel(te, GRAV, entity="pair", time="year", method="fe")
ex6_3_re = sp.panel(te, GRAV, entity="pair", time="year", method="re")
ex6_3_hausman = scalars(chi2=sp.hausman(ex6_3_fe, ex6_3_re)["statistic"])
ex6_3_ht1 = sp.xthtaylor(GRAV, te, id="pair", time="year",
                         endog=["gdp", "rlf", "sim", "cee", "emu", "lan"])
ex6_3_ht2 = sp.xthtaylor(GRAV, te, id="pair", time="year", endog=["sim", "cee", "emu", "lan"])
ex6_3_ht2am = sp.xthtaylor(GRAV, te, id="pair", time="year", endog=["sim", "cee", "emu", "lan"],
                           method="amacurdy")
print(pd.DataFrame({"ht1": ex6_3_ht1.params, "ht2": ex6_3_ht2.params, "ht2am": ex6_3_ht2am.params}))

# %% [markdown]
# StatsPAI's Amemiya–MaCurdy fit is the book's (`plm`, `inst.method = "am"`)
# to every digit — for example the constant −13.9953 (se 1.13291) and `lan`
# 0.42952 (0.23859) — while Stata's `xthtaylor, amacurdy` gives −13.9862
# (1.13929) and 0.42311 (0.25114).

# %%
PARITY_NOTES = {
    "ex6_3_ht2am": "Stata's xthtaylor, amacurdy differs from plm's inst.method='am': StatsPAI "
    "reproduces the book (plm 2.6) to all digits (_cons -13.99526, se 1.132913; lan 0.429520, "
    "se 0.238585), Stata gives -13.98622 (1.139292) and 0.423113 (0.251144); not a StatsPAI problem",
}
