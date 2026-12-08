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
# # Chapter 17 — Binary outcomes and discrete choices
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 17, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch17.do`](stata/ch17.do).
#
# Greene publishes no code for this chapter. The examples use the Mroz
# data (F5.1), the German health care panel (F7.1; DOCTOR = 1 if the
# person saw a doctor) and Burnett's data on gender economics courses
# (F17.1); the ids number the examples of this port, not Greene's, and
# the specifications are not checked against the printed book.
#
# | Stata | StatsPAI |
# |---|---|
# | `probit y x`, `logit y x` | `sp.probit("y ~ x", data=df)`, `sp.logit(...)` |
# | `margins, dydx(*)` | `sp.margins(r)` |
# | `xtprobit y x, re intpoints(12)` | `sp.panel_probit(df, y, x, id=..., method="re", n_quadrature=12)` |
# | `xtlogit y x, fe` | `sp.panel_logit(df, y, x, id=..., method="fe")` |
# | `biprobit (y1 = x1) (y2 = x2)` | `sp.biprobit(df, y1, y2, x1, x2)` |
# | `ivprobit y x (w = z)` | `sp.ivprobit(df, y, x, endog=w, instruments=z)` |
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from gr_data import read
from grfit import margins_fit, named, table

PARITY_NOTES = {
    "sec17_3_reprobit": "estimates agree to 3e-6 and standard errors to 1.1e-4 (12-point Gauss-Hermite "
                        "quadrature on both sides); an earlier run of the same script agreed to 1e-8, so the "
                        "optimizer's stopping point varies slightly from run to run",
    "sec17_3_felogit": "estimates match to 2e-10; standard errors to 4e-5 except income (HHNINC, in marks, "
                       "coefficient -5e-6), whose standard error is 2.9e-4 larger than xtlogit's",
}

# %% [markdown]
# ## 17.1 — Labour force participation of married women (Mroz, Table F5.1)
#
# LFP on age, age², family income (in $10,000s), education and children
# at home: probit, logit and the probit's average marginal effects.
# Stata: `probit LFP WA WA2 FAMINC10 WE KIDS`, `margins, dydx(*)`, `logit`.

# %%
mroz = read("F5.1")
mroz["WA2"] = mroz["WA"] ** 2
mroz["FAMINC10"] = mroz["FAMINC"] / 10000
mroz["KIDS"] = ((mroz["KL6"] + mroz["K618"]) > 0).astype(float)
fl = "LFP ~ WA + WA2 + FAMINC10 + WE + KIDS"
sec17_1_probit = sp.probit(fl, data=mroz)
sec17_1_logit = sp.logit(fl, data=mroz)
sec17_1_ame = margins_fit(sp.margins(sec17_1_probit))
print(sec17_1_probit.summary(), sec17_1_ame, sep="\n\n")

# %% [markdown]
# ## 17.2 — Doctor visits: pooled probit and logit (Table F7.1)
#
# DOCTOR on age, education, income, children in the household and
# married, all 27,326 person-years, with standard errors clustered on the
# person. Stata: `probit DOCTOR AGE EDUC HHNINC HHKIDS MARRIED, vce(cluster ID)`.

# %%
gh = read("F7.1")
gh["DOCTOR"] = (gh["DOCVIS"] > 0).astype(float)
xs = ["AGE", "EDUC", "HHNINC", "HHKIDS", "MARRIED"]
fd = "DOCTOR ~ " + " + ".join(xs)
sec17_2_probit = sp.probit(fd, data=gh, cluster="ID")
sec17_2_logit = sp.logit(fd, data=gh, cluster="ID")
print(sec17_2_probit.params)

# %% [markdown]
# ## 17.3 — Doctor visits: random effects probit and fixed effects logit
#
# The random effects probit by Gauss–Hermite quadrature (12 points), and
# Chamberlain's conditional (fixed effects) logit, which uses only the
# people whose DOCTOR changes over the years. Stata:
# `xtprobit DOCTOR ..., re intmethod(ghermite) intpoints(12)`, `xtlogit DOCTOR ..., fe`.

# %%
re = sp.panel_probit(gh, "DOCTOR", xs, id="ID", time="YEAR", method="re", n_quadrature=12)
print(re.params, re.std_errors)
sec17_3_reprobit = re
fe = sp.panel_logit(gh, "DOCTOR", xs, id="ID", time="YEAR", method="fe")
sec17_3_felogit = fe
print(re.params, fe.params, sep="\n\n")

# %% [markdown]
# ## 17.4 — Gender economics courses: bivariate probit (Table F17.1)
#
# Burnett's 132 liberal arts colleges: whether the college offers a
# gender economics course and whether it has a women's studies program,
# as a bivariate probit with the women's studies dummy also in the first
# equation (a recursive model). Stata:
# `biprobit (GNDRECON = ACREP WOMSTUD ECONFAC PCTWECN RELIG) (WOMSTUD = ACREP PCTWFAC RELIG SOU WEST)`.

# %%
bur = read("F17.1")
x1 = ["ACREP", "WOMSTUD", "ECONFAC", "PCTWECN", "RELIG"]
x2 = ["ACREP", "PCTWFAC", "RELIG", "SOU", "WEST"]
bp = sp.biprobit(bur, "GNDRECON", "WOMSTUD", x1, x2)
print(bp.params, bp.std_errors)
# Stata reports atanh(rho); sp.biprobit reports rho: compare atanh(rho), with
# its standard error by the delta method, se(rho) / (1 - rho^2)
b = {k.replace("eq1.", "GNDRECON_").replace("eq2.", "WOMSTUD_"): v for k, v in bp.params.items() if k != "rho"}
se = {k.replace("eq1.", "GNDRECON_").replace("eq2.", "WOMSTUD_"): v for k, v in bp.std_errors.items() if k != "rho"}
rho, se_rho = float(bp.params["rho"]), float(bp.std_errors["rho"])
b["/_athrho"], se["/_athrho"] = np.arctanh(rho), se_rho / (1 - rho ** 2)
sec17_4 = table(b, se, int(bp.nobs))

# %% [markdown]
# ## 17.5 — Participation with non-wife income endogenous: IV probit
#
# LFP on age, age², education and children, with family income other
# than the wife's earnings (NWINC, $1,000s) endogenous and the husband's
# education as instrument; maximum likelihood. Stata:
# `ivprobit LFP WA WA2 WE KIDS (NWINC = HE)`.

# %%
mroz["NWINC"] = (mroz["FAMINC"] - mroz["WHRS"] * mroz["WW"]) / 1000
ivp = sp.ivprobit(mroz, "LFP", ["WA", "WA2", "WE", "KIDS"], endog="NWINC", instruments="HE")
print(ivp.params, ivp.std_errors)
sec17_5 = named(ivp, {k: k.replace(":", "_").replace("/", "/_") for k in ivp.params.index})
