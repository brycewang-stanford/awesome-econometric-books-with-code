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
# # Chapter 8 — Endogeneity and instrumental variable estimation
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# Greene publishes no code for this chapter. The examples use the
# Cornwell–Rupert panel (Table F8.1, 595 people × 7 years; the file has
# no id or year column, its rows run person by person), the Mroz data
# (F5.1) and the Koop–Tobias panel (F3.2), with the standard IV models for
# them; the ids number the examples of this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `ivregress 2sls y x (w = z1 z2)` | `sp.ivreg("y ~ x + (w ~ z1 + z2)", data=df)` |
# | `ivregress liml ...` | `sp.liml("y ~ x + (w ~ z1 + z2)", data=df)` |
# | `estat endogenous` | `sp.estat(r, "endogenous")` |
# | `estat overid` | `sp.estat(r, "overid")` |
# | `estat firststage` | `sp.estat(r, "firststage")` |
#
# **Standard errors.** `sp.ivreg` and `sp.liml` divide the residual sum
# of squares by n − K, as Stata does with the `small` option; Stata's
# default divides by n. The do-file uses `small`. (`sp.iv(..., small=False)`
# gives Stata's default; the option is not in its signature or docstring.)
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import scalars

# %% [markdown]
# ## 8.1 — A labour supply equation, Cornwell–Rupert, 1982 (Table F8.1)
#
# Weeks worked on ln wage, education, union and female, for the last year
# of the panel; ln wage is endogenous, with industry and SMSA as
# instruments. OLS, then 2SLS. Stata: `regress WKS LWAGE ED UNION FEM`,
# `ivregress 2sls WKS ED UNION FEM (LWAGE = IND SMSA)`.

# %%
cr = read("F8.1")
cr["id"] = np.repeat(np.arange(1, len(cr) // 7 + 1), 7)
cr["t"] = np.tile(np.arange(1, 8), len(cr) // 7)
c82 = cr[cr["t"] == 7]
sec8_1_ols = sp.regress("WKS ~ LWAGE + ED + UNION + FEM", data=c82)
sec8_1_iv = sp.ivreg("WKS ~ ED + UNION + FEM + (LWAGE ~ IND + SMSA)", data=c82)
print(sec8_1_iv.summary())

# %% [markdown]
# ## 8.2 — Is ln wage endogenous? Are the instruments valid and strong?
#
# The Durbin and Wu–Hausman tests, Sargan's test of the one
# overidentifying restriction and the first-stage F. Stata:
# `estat endogenous`, `estat overid`, `estat firststage`.

# %%
endo = sp.estat(sec8_1_iv, "endogenous", print_results=False)
over = sp.estat(sec8_1_iv, "overid", print_results=False)
first = sp.estat(sec8_1_iv, "firststage", print_results=False)
sec8_2 = scalars(durbin=endo["durbin"], wu_hausman=endo["statistic"],
                 sargan=over["iid_errors"]["sargan"], basmann=over["iid_errors"]["basmann"],
                 first_F=first["statistic"])
print(sec8_2)

# %% [markdown]
# ## 8.3 — LIML
#
# Stata: `ivregress liml WKS ED UNION FEM (LWAGE = IND SMSA)`.

# %%
sec8_3 = sp.liml("WKS ~ ED + UNION + FEM + (LWAGE ~ IND + SMSA)", data=c82)
print(sec8_3.params, sec8_3.std_errors)

# %% [markdown]
# ## 8.4 — Returns to schooling for married women (Mroz, Table F5.1)
#
# ln wage of the 428 working women on education, experience and its
# square, with the parents' education as instruments for her education.
# Stata: `ivregress 2sls lnw AX AX2 (WE = WMED WFED)`.

# %%
mroz = read("F5.1")
work = mroz[mroz["LFP"] == 1].copy()
work["lnw"] = np.log(work["WW"])
work["AX2"] = work["AX"] ** 2
sec8_4_ols = sp.regress("lnw ~ WE + AX + AX2", data=work)
sec8_4_iv = sp.ivreg("lnw ~ AX + AX2 + (WE ~ WMED + WFED)", data=work)
e = sp.estat(sec8_4_iv, "endogenous", print_results=False)
sec8_4_tests = scalars(durbin=e["durbin"], wu_hausman=e["statistic"],
                       sargan=sp.estat(sec8_4_iv, "overid", print_results=False)["iid_errors"]["sargan"])
print(sec8_4_iv.summary(), sec8_4_tests, sep="\n")

# %% [markdown]
# ## 8.5 — Koop and Tobias: schooling and wages (Table F3.2)
#
# ln wage on education, potential experience and the time trend, all
# 17,919 person-years pooled, with the parents' education and the number
# of siblings as instruments for education. Stata:
# `ivregress 2sls LOGWAGE POTEXPER TIMETRND (EDUC = MOTHERED FATHERED SIBLINGS)`.

# %%
kt = read("F3.2")
sec8_5_ols = sp.regress("LOGWAGE ~ EDUC + POTEXPER + TIMETRND", data=kt)
sec8_5_iv = sp.ivreg("LOGWAGE ~ POTEXPER + TIMETRND + (EDUC ~ MOTHERED + FATHERED + SIBLINGS)", data=kt)
print(sec8_5_iv.params)
