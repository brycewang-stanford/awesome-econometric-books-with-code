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
# # Chapter 18 — Multinomial choices and event counts
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 18, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch18.do`](stata/ch18.do).
#
# Greene publishes no code for this chapter. The examples use the travel
# mode data (Table F18.2: 210 travellers × 4 modes, air, train, bus, car,
# in that order), the ship accidents (F18.3) and the German health care
# data (F7.1); the ids number the examples of this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `clogit MODE AASC TASC BASC GC TTME AIRHINC, group(chid)` | `sp.clogit("MODE ~ ...", data=df, group="chid")` |
# | `nlogit MODE GC TTME AIRHINC \|\| type:, base(ground) \|\| alt:, base(4) case(chid)` | `sp.nlogit(df, "MODE", x=[...], chid=..., alt=..., nests={...}, base=4)` |
# | `mlogit mode HINC PSIZE, baseoutcome(4)` | `sp.mlogit("mode ~ HINC + PSIZE", data=df, base=...)` |
# | `oprobit y x` | `sp.oprobit("y ~ x", data=df)` |
# | `poisson y x, exposure(m)`, `nbreg` | `sp.poisson(..., exposure="m")`, `sp.nbreg(...)` |
# | `zinb y x, inflate(x)` | `sp.zinb("y ~ x", data=df, inflate=[...])` |
# | `xtpoisson y x, fe` | `sp.fepois("y ~ x \| id", data=df)` |
#
# **Not covered.** The mixed logit of the California utilities stated
# choice data (Table F18.4): both `sp.mixlogit` and Stata's `cmmixlogit`
# maximise a simulated likelihood with their own quasi-random draws, so
# the two cannot be compared number for number.
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from gr_data import read
from grfit import named, table

PARITY_NOTES = {
    "sec18_6_zinb": "same log likelihood (-9576.2249); estimates agree to 3e-5 and standard errors to 3e-4, "
                    "the largest gaps on the income terms (HHNINC in marks, coefficients of order 1e-4); "
                    "sp.zinb reports model_info['converged'] = False",
}

# %% [markdown]
# ## 18.1 — Travel mode choice: conditional logit (Table F18.2)
#
# Alternative-specific constants for air, train and bus (car is the
# base), generalized cost, terminal waiting time and household income
# interacted with air. Stata: `clogit MODE AASC TASC BASC GC TTME AIRHINC, group(chid)`.

# %%
tm = read("F18.2")
tm["chid"] = np.repeat(np.arange(1, len(tm) // 4 + 1), 4)
tm["alt"] = np.tile([1, 2, 3, 4], len(tm) // 4)
for a, n in [(1, "AASC"), (2, "TASC"), (3, "BASC")]:
    tm[n] = (tm["alt"] == a).astype(float)
tm["AIRHINC"] = tm["AASC"] * tm["HINC"]
sec18_1 = sp.clogit("MODE ~ AASC + TASC + BASC + GC + TTME + AIRHINC", data=tm, group="chid")
print(sec18_1.summary())

# %% [markdown]
# ## 18.2 — Travel mode choice: nested logit
#
# Two nests, FLY (air) and GROUND (train, bus, car). The FLY nest has one
# alternative, so only the GROUND dissimilarity parameter is estimated.
# Stata: `nlogitgen type = alt(fly: 1, ground: 2 | 3 | 4)`,
# `nlogit MODE GC TTME AIRHINC || type:, base(ground) || alt:, base(4) case(chid)`.

# %%
nl = sp.nlogit(tm, "MODE", x=["GC", "TTME", "AIRHINC"], chid="chid", alt="alt",
               nests={"fly": [1], "ground": [2, 3, 4]}, base=4)
print(nl.summary())
sec18_2 = named(nl, {"GC": "alt_GC", "TTME": "alt_TTME", "AIRHINC": "alt_AIRHINC",
                     "_cons:1": "1__cons", "_cons:2": "2__cons", "_cons:3": "3__cons",
                     "lambda:ground": "/type_ground_tau"},
           nobs=len(tm))   # Stata's N counts rows (210 travellers x 4 modes); sp.nlogit's nobs counts travellers
sec18_2_ll = nl.model_info["ll"]

# %% [markdown]
# ## 18.3 — Multinomial logit of the chosen mode on income and party size
#
# One row per traveller, the chosen mode as outcome, car the base. Stata:
# `mlogit mode HINC PSIZE, baseoutcome(4)`.

# %%
one = tm[tm["MODE"] == 1][["chid", "alt", "HINC", "PSIZE"]].rename(columns={"alt": "mode"})
ml = sp.mlogit("mode ~ HINC + PSIZE", data=one, base=3)   # base is a position: the 4th outcome, car
print(ml.params, ml.std_errors)
sec18_3 = named(ml, {k: k.replace("[", "").replace("]", "_") for k in ml.params.index})   # [1]HINC -> 1_HINC

# %% [markdown]
# ## 18.4 — Ordered probit of health satisfaction (Table F7.1, 1988)
#
# Greene's recoded health satisfaction, 0 to 10, on age, education,
# income, children and female, in the 1988 wave. Stata:
# `oprobit NEWHSAT AGE EDUC HHNINC HHKIDS FEMALE if YEAR == 1988`.

# %%
gh = read("F7.1")
g88 = gh[gh["YEAR"] == 1988]
xs = ["AGE", "EDUC", "HHNINC", "HHKIDS", "FEMALE"]
op = sp.oprobit("NEWHSAT ~ " + " + ".join(xs), data=g88)
sec18_4 = named(op, {k: (f"NEWHSAT_{k}" if not k.startswith("/") else k.replace("/", "/_")) for k in op.params.index})
print(op.params)

# %% [markdown]
# ## 18.5 — Ship accidents: Poisson and negative binomial with exposure (Table F18.3)
#
# Accidents on ship type (B–E, A the base), period of construction
# (1965–69, 1970–74, 1975–79) and period of operation (1975–79), with the
# aggregate months of service as exposure. Stata:
# `poisson ACC TB TC TD TE T6569 T7074 T7579 O7579, exposure(MONTHS)`, `nbreg ...`.

# %%
ships = read("F18.3")
fs = "ACC ~ TB + TC + TD + TE + T6569 + T7074 + T7579 + O7579"
sec18_5_poisson = sp.poisson(fs, data=ships, exposure="MONTHS")
nb = sp.nbreg(fs, data=ships, exposure="MONTHS")
sec18_5_nb = nb
print(sec18_5_poisson.params, nb.params, sep="\n\n")

# %% [markdown]
# ## 18.6 — Doctor visits: negative binomial, zero-inflated and fixed effects Poisson (Table F7.1)
#
# DOCVIS on age, education, income, children and female: NB2 for all
# 27,326 person-years; the zero-inflated negative binomial for the 1988
# wave (inflation on age and income only: with education, children or
# female in the inflation equation one of its coefficients runs off
# towards ±∞, in Stata and in StatsPAI alike, at different points);
# and the conditional (fixed effects) Poisson for the panel, without the
# time-invariant female and education, with the usual (not clustered)
# standard errors. `sp.fepois(vcov="iid")` multiplies the variance by
# fixest's small-sample factor (n − 1)/(n − G − k), G the 5,179 persons
# left after dropping singletons and all-zero persons; `xtpoisson, fe`
# uses none (and `ssc=` needs pyfixest), so the factor is taken out below.
# Stata: `nbreg`, `zinb ..., inflate(...)`, `xtpoisson ..., fe`.

# %%
fdv = "DOCVIS ~ " + " + ".join(xs)
sec18_6_nb2 = sp.nbreg(fdv, data=gh)
zx = ["AGE", "HHNINC"]
zinb = sp.zinb(fdv, data=g88, inflate=zx)
zmap = {"const": "DOCVIS__cons", **{x: f"DOCVIS_{x}" for x in xs},
        "inflate_const": "inflate__cons", **{f"inflate_{x}": f"inflate_{x}" for x in zx}, "ln_alpha": "/_lnalpha"}
sec18_6_zinb = named(zinb, zmap)
fe = sp.fepois("DOCVIS ~ AGE + HHNINC + HHKIDS | ID", data=gh, vcov="iid")
df_fe = fe.data_info["df_resid"]   # n - G - k = 23,653 - 5,179 - 3
sec18_6_fe = table(fe.params.to_dict(), (fe.std_errors * np.sqrt(df_fe / (fe.nobs - 1))).to_dict(), nobs=fe.nobs)
print(sec18_6_nb2.params, zinb.params, fe.params, sep="\n\n")
