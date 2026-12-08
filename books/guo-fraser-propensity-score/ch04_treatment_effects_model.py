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
# # Chapter 4 — Sample selection and the treatment-effects model
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 4.4,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `treatreg y x, treat(d = z)` | `sp.etregress(df, "y", x, "d", z, method="mle")` | `etregress y x, treat(d = z)` |
# | `treatreg …, robust cluster(school)` | `sp.etregress(..., cluster="school")` | `etregress …, vce(cluster school)` |
# | `treatreg …, hazard(h1)` | the nonselection hazard from the fitted treatment equation | `etregress …, hazard(h1)` |
# | `ttest y, by(d)` | `sp.ttest(df, "y", by="d")` | `ttest y, by(d)` |
# | `regress y d x z` | `sp.regress` | `regress` |
# | `tab x d, row col chi2` | `sp.tab(df, x, d)` (Pearson χ²) | `tab x d, chi2` |
# | `mimstack` + `mim, cat(fit): treatreg …` | `sp.mi_estimate` over the 50 imputed files | `mi import flong` + `mi estimate: etregress …` |
#
# `treatreg` was renamed `etregress` in Stata 13; the results are the same.
# The user-written `mim` (Royston) is replaced by Stata's own `mi`, which
# applies the same Rubin's rules.
#
# **Not covered.** `ereturn list` only lists the saved results.
#
# Original code for this chapter:
# [`Section-4-4-1`](original/stata/PSA-Chapter4-text-Section-4-4-1.docx),
# [`4-4-2`](original/stata/PSA-Chapter4-text-Section-4-4-2.docx),
# [`4-4-3`](original/stata/PSA-Chapter4-text-Section-4-4-3.docx), and the R
# versions [`01_Section4.4.1.Rmd`](original/r/01_Section4.4.1.Rmd) …
# [`03_Section4.4.3.Rmd`](original/r/03_Section4.4.3.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from psa_data import read
from gffit import Fit, scalars, merge, ttest_fit, chi2_fit, et_fit, mi_pool

# %% [markdown]
# ## 4.4.1 — Caregivers' substance-abuse services and child behaviour (NSCAW)
#
# ```stata
# use chpt4_1
# rename bc3_ept external3
# rename bc3_ipt internal3
# treatreg external3 black hispanic natam chdage2 chdage3 ra, ///
#     treat(aodserv=cgrage1 cgrage2 cgrage3 high bahigh employ open sexual ///
#           provide supervis other cra47a mental arrest psh17a cidi cgneed)
# ```

# %%
d1 = read("ch4/chpt4_1").rename(columns={"bc3_ept": "external3", "bc3_ipt": "internal3"})
X1 = ["black", "hispanic", "natam", "chdage2", "chdage3", "ra"]
Z1 = ("cgrage1 cgrage2 cgrage3 high bahigh employ open sexual provide supervis other "
      "cra47a mental arrest psh17a cidi cgneed").split()
fit_ext = sp.etregress(d1, "external3", X1, "aodserv", Z1, method="mle")
fit_int = sp.etregress(d1, "internal3", X1, "aodserv", Z1, method="mle")
sec4_4_1_etreg_ext = et_fit(fit_ext, "external3")
sec4_4_1_etreg_int = et_fit(fit_int, "internal3")
print(fit_ext.summary())

# %% [markdown]
# The nonselection hazard (`hazard(h1)`) is the inverse Mills ratio of the
# treatment equation: φ(zγ)/Φ(zγ) for the treated and −φ(zγ)/(1 − Φ(zγ)) for
# the others. Stata computes it from the **first-step probit** of the
# treatment equation, not from the γ of the maximum-likelihood fit (checked:
# with the ML γ the numbers differ by up to 6%; with the probit γ the mean of
# h1 is zero, as the probit score equations imply). The same is done here.
# `summarize h1` and two listed values:

# %%
pr = sp.probit(f"aodserv ~ {' + '.join(Z1)}", data=d1)
zg = pr.params["Intercept"] + d1[Z1].to_numpy() @ pr.params[Z1].to_numpy()
h1 = np.where(d1["aodserv"] == 1, stats.norm.pdf(zg) / stats.norm.cdf(zg), -stats.norm.pdf(zg) / stats.norm.sf(zg))
sec4_4_1_hazard = scalars(sd=h1.std(ddof=1), min=h1.min(), max=h1.max(), h1_1=h1[0], h1_10=h1[9])
print(sec4_4_1_hazard)

# %% [markdown]
# Bivariate t tests and regression control:
#
# ```stata
# ttest external3, by(aodserv)
# regress external3 aodserv black hispanic natam chdage2 chdage3 ra cgrage1 ... cgneed
# ```

# %%
sec4_4_1_ttest = merge(ttest_fit(sp.ttest(d1, "external3", by="aodserv"), "_ext"),
                       ttest_fit(sp.ttest(d1, "internal3", by="aodserv"), "_int"))
rhs = " + ".join(["aodserv"] + X1 + Z1)
sec4_4_1_ols_ext = sp.regress(f"external3 ~ {rhs}", data=d1)
sec4_4_1_ols_int = sp.regress(f"internal3 ~ {rhs}", data=d1)
print(sec4_4_1_ttest, sec4_4_1_ols_ext.params["aodserv"], sec4_4_1_ols_int.params["aodserv"], sep="\n")

# %% [markdown]
# Sample description (Table 4.2): the categorical variables are rebuilt from
# the dummies as in the book, then `tab x aodserv, row col chi2`.

# %%
t = d1.copy()
t["race"] = 1; t.loc[t.black == 1, "race"] = 2; t.loc[t.hispanic == 1, "race"] = 3; t.loc[t.natam == 1, "race"] = 4
t["age"] = 3; t.loc[t.chdage2 == 1, "age"] = 1; t.loc[t.chdage3 == 1, "age"] = 2
t["cgedu"] = 1; t.loc[t.high == 1, "cgedu"] = 2; t.loc[t.bahigh == 1, "cgedu"] = 3
t["mtype"] = 1
for v, k in (("sexual", 2), ("provide", 3), ("supervis", 4), ("other", 5)):
    t.loc[t[v] == 1, "mtype"] = k
t["cgage"] = 4
for v, k in (("cgrage1", 1), ("cgrage2", 2), ("cgrage3", 3)):
    t.loc[t[v] == 1, "cgage"] = k
TAB = "race age ra cgage cgedu employ open mtype cra47a mental arrest psh17a cidi cgneed".split()
sec4_4_1_tab = chi2_fit(t, TAB, "aodserv")
print(sec4_4_1_tab)

# %% [markdown]
# The R version (`01_Section4.4.1.Rmd`) also prints the probit of the
# treatment equation on its own:

# %%
sec4_4_1_probit_r = sp.probit(f"aodserv ~ {' + '.join(Z1)}", data=d1)
print(sec4_4_1_probit_r.params.round(4).to_string())

# %% [markdown]
# ## 4.4.2 — A school-based intervention: change scores, clustered by school
#
# ```stata
# use chpt4_2
# gen icstsc_=icstsc9-icstsc8
# gen cccpros_=cccpros9-cccpros8
# treatreg icstsc_ age Femalei Black White Hisp PCEDU IncPovL PCempF Father, ///
#     treat(INTSCH=AYP05Cs pmin05 freel puptch05 age Femalei Black White Hisp ///
#           PCEDU IncPovL PCempF Father icstagg icstaca icstint cccccon cccstact cccragg) ///
#     robust cluster(school)
# ```

# %%
d2 = read("ch4/chpt4_2")
d2["icstsc_"] = d2.icstsc9 - d2.icstsc8
d2["cccpros_"] = d2.cccpros9 - d2.cccpros8
X2 = "age Femalei Black White Hisp PCEDU IncPovL PCempF Father".split()
Z2 = ("AYP05Cs pmin05 freel puptch05 age Femalei Black White Hisp PCEDU IncPovL PCempF Father "
      "icstagg icstaca icstint cccccon cccstact cccragg").split()
sec4_4_2_etreg_cl_icst = et_fit(sp.etregress(d2, "icstsc_", X2, "INTSCH", Z2, cluster="school"), "icstsc_")
sec4_4_2_etreg_cl_ccc = et_fit(sp.etregress(d2, "cccpros_", X2, "INTSCH", Z2, cluster="school"), "cccpros_")
sec4_4_2_ttest = merge(ttest_fit(sp.ttest(d2, "icstsc_", by="INTSCH"), "_icst"),
                       ttest_fit(sp.ttest(d2, "cccpros_", by="INTSCH"), "_ccc"))
sec4_4_2_etreg_icst = et_fit(sp.etregress(d2, "icstsc_", X2, "INTSCH", Z2), "icstsc_")
sec4_4_2_etreg_ccc = et_fit(sp.etregress(d2, "cccpros_", X2, "INTSCH", Z2), "cccpros_")
print(sec4_4_2_etreg_cl_icst.params[["icstsc_:INTSCH", "athrho", "lnsig"]], sec4_4_2_ttest, sep="\n")

# %% [markdown]
# ## 4.4.3 — The treatment-effects model after multiple imputation
#
# The authors imputed the missing data 50 times (`g3ragg1` … `g3ragg50`)
# and combined the 50 fits with `mim` (Rubin's rules).
#
# ```stata
# mimstack, m(50) sortorder("id") istub(g3ragg) clear nomj0
# mim, cat(fit): treatreg raggrch ageyc fmale blck whit hisp pcedu ipovl pcemft fthr, ///
#     treat(intbl=ageyc fmale blck whit hisp pcedu ipovl pcemft fthr dicsaca2 dicsint2) ///
#     robust cluster(schbl)
# ```

# %%
X3 = "ageyc fmale blck whit hisp pcedu ipovl pcemft fthr".split()
Z3 = X3 + ["dicsaca2", "dicsint2"]
imps = [read(f"ch4/g3ragg{m}") for m in range(1, 51)]
mi = mi_pool(imps, sp.etregress, y="raggrch", x=X3, treatment="intbl", z=Z3, cluster="schbl")
n_used = sp.etregress(imps[0], "raggrch", X3, "intbl", Z3, cluster="schbl").nobs   # complete cases
sec4_4_3_mi = et_fit(Fit(mi.params, mi.std_errors, int(n_used)), "raggrch")
print(sec4_4_3_mi)
