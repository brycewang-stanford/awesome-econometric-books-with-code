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
# # Chapter 7 — Simultaneous equations with error components
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 7,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch07.do`](stata/ch07.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtivreg y x (w = z), fe` / `be` | `sp.xtivreg(d, y=, x=, endog=, instruments=, id=, method="fe")` / `"be"` |
# | `xtivreg y x (w = z), ec2sls` | `sp.xtivreg(..., method="re", ec2sls=True)` |
# | `xtivreg y x (w = z), re` (G2SLS) | `sp.xtivreg(..., method="re")` |
# | `xtreg y x, re` / `fe` | `sp.panel(..., method="re")` / `"fe"` |
# | `xthtaylor y x, endog(...)` | `sp.xthtaylor("y ~ x", d, id=, time=, endog=[...])` |
# | `xthtaylor ..., amacurdy` | `sp.xthtaylor(..., method="amacurdy")` |
#
# **Data.** The crime data are Cornwell and Trumbull's North Carolina
# panel as Wooldridge ships it (`crime4`, Negash's `cornwell.raw`); the
# wage data are Cornwell and Rupert's PSID panel from the book's files.
#
# **Not covered.** Table 7.4 (fixed effects 3SLS of growth and foreign aid,
# `reg3`): Brückner's data are not among the book's files.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 1461–1906](original/negash-stata/baltagi_panel_data_stata.txt#L1461-L1906)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd

xtiv_note = ("StatsPAI 1.47.0 problem: sp.xtivreg(method='re') refuses the model (\"fewer independent "
             "instruments than regressors (21 < 27)\"): the year dummies d82-d87 have the same panel means "
             "in every county of the balanced panel, so the between-2SLS step that estimates sigma_mu loses "
             "them, and StatsPAI stops where Stata drops the collinear columns; fixed on StatsPAI main (unreleased)")
PARITY_NOTES = {"ex7_2": xtiv_note, "ex7_3": xtiv_note,
                "ex7_1_be2sls": "StatsPAI 1.47.0 problem: sp.xtivreg(method='be') refuses the model for the same "
                                "reason: the panel means of d82-d87 are constant, and StatsPAI stops where Stata "
                                "omits them; fixed on StatsPAI main (unreleased)"}

# %% [markdown]
# ## Tables 7.1–7.3 — Cornwell and Trumbull's crime equation
#
# The log crime rate on deterrence variables, wages by sector and county
# characteristics; the probability of arrest and police per capita are
# endogenous, instrumented by the tax revenue per capita and the "offense
# mix".
#
# ```stata
# xtivreg lcrmrte `x' (lprbarr lpolpc = ltaxpc lmix), fe      // be, ec2sls, re
# ```

# %%
crime = bd.crime()
x = ("lprbconv lprbpris lavgsen ldensity lwcon lwtuc lwtrd lwfir lwser lwmfg lwfed lwsta lwloc "
     "lpctymle lpctmin west central urban d82 d83 d84 d85 d86 d87").split()
iv = dict(y="lcrmrte", x=x, endog=["lprbarr", "lpolpc"], instruments=["ltaxpc", "lmix"],
          id="county", time="year")
ex7_1_fe2sls = sp.xtivreg(crime, method="fe", **iv)
print(ex7_1_fe2sls.summary())
try:
    ex7_1_be2sls = sp.xtivreg(crime, method="be", **iv)
    print(ex7_1_be2sls.summary())
except Exception as e:
    print("sp.xtivreg(method='be') fails:", e)

# %%
try:
    ex7_2 = sp.xtivreg(crime, method="re", ec2sls=True, **iv)      # Table 7.2, EC2SLS
    print(ex7_2.summary())
except Exception as e:
    print("sp.xtivreg(ec2sls=True) fails:", e)

try:
    ex7_3 = sp.xtivreg(crime, method="re", **iv)                   # Table 7.3, G2SLS
    print(ex7_3.summary())
except Exception as e:
    print("sp.xtivreg(method='re') fails:", e)

# %% [markdown]
# ## Tables 7.5–7.7 — Mincer wage equation (Cornwell and Rupert)
#
# Random effects (GLS), within, Hausman–Taylor and Amemiya–MaCurdy
# estimates. Experience, its square, weeks worked, marital status, union
# membership and education are correlated with the individual effect.
#
# ```stata
# xtreg lwage `w', re
# xtreg lwage `w', fe
# xthtaylor lwage `w', endog(exper exp2 wks ms union ed)
# xthtaylor lwage `w', endog(exper exp2 wks ms union ed) amacurdy
# ```

# %%
wages = bd.wages()
fw = "lwage ~ occ + south + smsa + ind + exper + exp2 + wks + ms + union + fem + blk + ed"
endog = ["exper", "exp2", "wks", "ms", "union", "ed"]
ex7_5_gls = sp.panel(wages, fw, entity="id", time="year", method="re")
ex7_5_within = sp.panel(wages, fw, entity="id", time="year", method="fe")
ex7_6 = sp.xthtaylor(fw, wages, id="id", time="year", endog=endog)
ex7_7 = sp.xthtaylor(fw, wages, id="id", time="year", endog=endog, method="amacurdy")
print(ex7_6.summary())
print(ex7_7.summary())
