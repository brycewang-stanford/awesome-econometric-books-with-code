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
# # Chapter 8 — Health and wages: panel data estimators
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# BHPS waves 1992–1996, men only: the log hourly wage on human capital, job
# characteristics, psychological health (`hlghq1`, the GHQ score) and
# self-assessed health (`sahex`, `sahgd`). The chapter compares pooled OLS,
# random effects and fixed effects, Hausman tests, and the Hausman–Taylor and
# Amemiya–MaCurdy instrumental-variable estimators that treat health,
# occupation and education as correlated with the individual effect. The Stata
# reference run is [`stata/ch08.do`](stata/ch08.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress y $xvars` | `sp.regress(f, d)` |
# | `xtreg y $xvars, re` / `xtreg y $xvars_fe, fe` | `sp.panel(d, f, entity="pid", time="wavenum", method="re"` / `"fe")` |
# | `hausman fixeff raneff` | `sp.hausman(fe, re)` |
# | `hausman_alt.do` (means and deviations, `test M = D`) | `sp.panel(..., method="re")`, `sp.test(r, ["M1 = D1", ...])` |
# | `xthtaylor y $xvars, endog(...)` (`amacurdy`) | `sp.xthtaylor(f, d, id="pid", time="wavenum", endog=[...], method="ht"` / `"amacurdy")` |
#
# Every number agrees with Stata 18 except two: the auxiliary random-effects
# regression of `hausman_alt.do` (standard errors 1.3% off) and the Amemiya–MaCurdy
# estimator (see the notes below). The book's do-file runs `hausman_alt.do`
# with `xtreg ..., re i(pid)`; the auxiliary regression is reproduced
# here in the script.
#
# Original code for this chapter: [`AHE_2ed_Ch_8.do`](original/AHE_2ed_Ch_8.do) and
# [`hausman_alt.do`](original/hausman_alt.do) ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from ahefit import summ
from ahe_data import read

d = read("ch8")
d = d[d["male"] == 1].sort_values(["pid", "wavenum"]).reset_index(drop=True)
d["y"] = d["lnwage"]

xvars = ("age agesqrd exp expsqrd jbsize covmem covnon jobpriv ljtrain widow divsep nvrmar kids04 "
         "hlghq1 sahex sahgd prof manag skllnm skllm white deg SouthW London Midland NorthW NorthE "
         "Scot Wales yr9293 yr9394 yr9495 yr9596").split()
xvars_fe = [v for v in xvars if v not in ("age", "agesqrd", "white", "deg")]
PARITY_NOTES = {
    "sec8_3_aux": "StatsPAI problem: coefficients match (2e-10); standard errors 1.3% off because sigma_u "
                  "differs (0.39478 vs Stata 0.39353). In the between regression the deviations D have unit "
                  "means of zero and Stata drops them; sp.panel(method='re') still counts them in the degrees "
                  "of freedom of the between residual variance",
    "sec8_3_hausman_alt": "inherits the sigma_u difference of sec8_3_aux (582.80 in Stata)",
    "sec8_4_am": "StatsPAI difference: same variance components as Stata (sigma_u 0.86751), coefficients "
                 "differ by up to 15% on small terms (age 0.050228 vs 0.050191): sp.xthtaylor(method="
                 "'amacurdy') uses each period's value of the exogenous time-varying regressors as "
                 "instruments; Stata's xthtaylor, amacurdy gives another answer with the same data, also "
                 "without the year dummies. The difference was not resolved",
    "sec8_4_am_hausman": "inherits the difference of sec8_4_am (Stata 6.5437)",
}

endog = "hlghq1 sahex sahgd prof manag skllnm skllm deg".split()


def f(y, xs):
    return f"{y} ~ " + " + ".join(xs)


# %% [markdown]
# ## Section 8.2 — Descriptive statistics (men)
# Stata: `summarize wage lnwage age exp jbsize hlghq1 sahex sahgd`

# %%
sec8_1_summ = summ(d, ["wage", "lnwage", "age", "exp", "jbsize", "hlghq1", "sahex", "sahgd"])
print(sec8_1_summ.params.round(4).to_string())

# %% [markdown]
# ## Section 8.3 — Pooled OLS, random effects and fixed effects
# Stata: `regress y $xvars`; `xtreg y $xvars, re`; `xtreg y $xvars_fe, fe`; `hausman fixeff raneff`

# %%
sec8_3_ols = sp.regress(f("y", xvars), d)
sec8_3_re = sp.panel(d, f("y", xvars), entity="pid", time="wavenum", method="re")
sec8_3_fe = sp.panel(d, f("y", xvars_fe), entity="pid", time="wavenum", method="fe")
sec8_3_hausman = sp.hausman(sec8_3_fe, sec8_3_re)
print(sec8_3_re.summary())
print(sec8_3_hausman["interpretation"])

# %% [markdown]
# ## Section 8.3 — An alternative to the Hausman test (`hausman_alt.do`)
# Each time-varying regressor is split into its individual mean `M` and the deviation `D`;
# random effects on the means and deviations, then a Wald test that every pair has the same
# coefficient. Stata: `xtreg y M1 D1 ... , re i(pid)`; `test M1 = D1, accum ...`

# %%
alt_vars = [v for v in xvars_fe if not v.startswith("yr")]
alt_vars = ["agesqrd"] + alt_vars
aux_terms = []
for i, v in enumerate(alt_vars, start=1):
    d[f"M{i}"] = d.groupby("pid")[v].transform("mean")
    d[f"D{i}"] = d[v] - d[f"M{i}"]
    aux_terms += [f"M{i}", f"D{i}"]
sec8_3_aux = sp.panel(d, f("y", aux_terms), entity="pid", time="wavenum", method="re")
b = sec8_3_aux.params
pairs = [f"M{i} = D{i}" for i in range(1, len(alt_vars) + 1)
         if i == 1 or (b.get(f"M{i}", 0) != 0 and b.get(f"D{i}", 0) != 0)]
sec8_3_hausman_alt = sp.test(sec8_3_aux, pairs)
print(len(pairs), "restrictions:", round(sec8_3_hausman_alt["statistic"], 4))

# %% [markdown]
# ## Section 8.4 — Hausman–Taylor and Amemiya–MaCurdy
# Stata: `xthtaylor y $xvars, endog(hlghq1 sahex sahgd prof manag skllnm skllm deg)` (and `amacurdy`);
# `hausman fixeff htest`

# %%
sec8_4_ht = sp.xthtaylor(f("y", xvars), d, id="pid", time="wavenum", endog=endog)
sec8_4_ht_hausman = sp.hausman(sec8_3_fe, sec8_4_ht)
sec8_4_am = sp.xthtaylor(f("y", xvars), d, id="pid", time="wavenum", endog=endog, method="amacurdy")
sec8_4_am_hausman = sp.hausman(sec8_3_fe, sec8_4_am)
print(sec8_4_ht.summary())
print(round(sec8_4_ht_hausman["statistic"], 4), round(sec8_4_am_hausman["statistic"], 4))
