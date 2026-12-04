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
# # Chapter 1 — Randomized Trials
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mastering 'Metrics* (2014),
# Chapter 1, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# from the book's official Stata code. The do-file
# [`stata/ch01.do`](stata/ch01.do) runs that code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Tables 1.5 and 1.6 (the Oregon Health Insurance Experiment) are not here:
# their data sit behind an NBER login, as the book's ReadMe explains.
#
# Original code for this chapter:
# [`table11_v2.do`](original/Chapter-1-Table-1-1/table11_v2.do) and
# [`Chapter-1-Tables-1-3-1-4/`](original/Chapter-1-Tables-1-3-1-4/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mm_data import read_data

# %% [markdown]
# ## Table 1.1 — Health and demographic characteristics of insured and uninsured couples (NHIS 2009)
#
# Stata (`table11_v2.do`):
# ```stata
# keep if marradult==1 & perweight!=0
# by serial: egen hi_hsb = mean(hi_hsb1)
# keep if hi_hsb!=. & hi!=.
# by serial: egen numfem = total(fml)
# keep if numfem==1
# gen angrist = ( age>=26 & age<=59 & marradult==1 & adltempl>=1 )
# keep if angrist==1
# by serial: gen n = _N
# keep if n>1
# * for husbands (fml==0) and wives (fml==1):
# sum hlth if hi==1 [aw=perweight]
# sum hlth if hi==0 [aw=perweight]
# reg hlth hi [aw=perweight], robust
# ```
# Stata's `egen mean()` and `total()` skip missing values; `groupby().transform`
# does the same. The sample keeps married couples aged 26–59 with at least one
# employed adult.

# %%
nhis = read_data("NHIS2009_clean.dta")
nhis = nhis[(nhis.marradult == 1) & (nhis.perweight != 0)].copy()
nhis["hi_hsb"] = nhis.groupby("serial")["hi_hsb1"].transform("mean")
nhis = nhis[nhis.hi_hsb.notna() & nhis.hi.notna()].copy()
nhis["numfem"] = nhis.groupby("serial")["fml"].transform("sum")
nhis = nhis[nhis.numfem == 1]
nhis = nhis[(nhis.age >= 26) & (nhis.age <= 59) & (nhis.marradult == 1) & (nhis.adltempl >= 1)].copy()
nhis["n"] = nhis.groupby("serial")["serial"].transform("size")
nhis = nhis[nhis.n > 1]

outcomes = ["hlth", "nwhite", "age", "yedu", "famsize", "empl", "inc"]
table11 = {}
for group, fml in [("husbands", 0), ("wives", 1)]:
    df = nhis[nhis.fml == fml]
    # weighted means and SDs by insurance status, as -sum [aw=perweight]-
    means = sp.collapse(df, "(mean) " + " ".join(outcomes) + " (sd) sd_hlth=hlth",
                        by="hi", weights="perweight").set_index("hi")
    for var in outcomes:
        diff = sp.regress(f"{var} ~ hi", data=df, weights="perweight", robust="hc1")
        globals()[f"ex1_1_{group}_{var}"] = diff
        globals()[f"ex1_1_{group}_{var}_hi"] = means.loc[1, var]
        globals()[f"ex1_1_{group}_{var}_nohi"] = means.loc[0, var]
        table11[(group, var)] = [means.loc[1, var], means.loc[0, var],
                                 diff.params["hi"], diff.std_errors["hi"]]
    globals()[f"ex1_1_{group}_hlth_hi_sd"] = means.loc[1, "sd_hlth"]
    globals()[f"ex1_1_{group}_hlth_nohi_sd"] = means.loc[0, "sd_hlth"]
    globals()[f"ex1_1_{group}_n_hi"] = int((df.hi == 1).sum())
    globals()[f"ex1_1_{group}_n_nohi"] = int((df.hi == 0).sum())

table11 = pd.DataFrame(table11, index=["Some HI", "No HI", "Difference", "(SE)"]).T
print(table11.round(2))
print(f"husbands: {ex1_1_husbands_n_hi} insured, {ex1_1_husbands_n_nohi} uninsured; "
      f"wives: {ex1_1_wives_n_hi} insured, {ex1_1_wives_n_nohi} uninsured")

# %% [markdown]
# Insured husbands report better health (an index of 4.01 against 3.70), but
# they also have more schooling, higher incomes and are more often employed:
# the comparison is not ceteris paribus.
#
# ## Table 1.3 — Demographic characteristics and baseline health in the RAND HIE
#
# Stata (`table13_rev.do`):
# ```stata
# gen any_ins=(plantype==1|plantype==2|plantype==3)
# gen famid=substr(fam_identifier,3,.)
# destring famid, ignore("A") replace
# replace plantype_1=. if plantype==.
# summarize `var' if plantype == 4
# reg `var' plantype_1 plantype_2 plantype_3, cl(famid)
# reg `var' any_ins, cl(famid)
# ```
# Standard errors are clustered by family. `destring, ignore("A")` drops the
# letter A from the identifier and turns an empty one into a missing value;
# Stata's `regress` then leaves those participants out, and so does StatsPAI.

# %%
def rand_famid(df):
    ident = df["fam_identifier"].str[2:].str.replace("A", "", regex=False)
    return pd.to_numeric(ident.replace("", np.nan))


def rand_table(df, prefix, variables):
    """Catastrophic-plan mean and SD, then each plan against catastrophic."""
    rows = {}
    for var in variables:
        cata = df.loc[df.plantype == 4, var].dropna()
        globals()[f"{prefix}_{var}_cata"] = cata.mean()
        globals()[f"{prefix}_{var}_cata_sd"] = cata.std()
        plans = sp.regress(f"{var} ~ plantype_1 + plantype_2 + plantype_3", data=df, cluster="famid")
        anyins = sp.regress(f"{var} ~ any_ins", data=df, cluster="famid")
        globals()[f"{prefix}_{var}"] = plans
        globals()[f"{prefix}_{var}_any"] = anyins
        rows[var] = [cata.mean(), plans.params["plantype_2"], plans.params["plantype_3"],
                     plans.params["plantype_1"], anyins.params["any_ins"]]
    return pd.DataFrame(rows, index=["Catastrophic mean", "Deductible − cata.",
                                     "Coinsurance − cata.", "Free − cata.", "Any − cata."]).T


rand = read_data("rand_initial_sample_2.dta")
rand["any_ins"] = rand.plantype.isin([1, 2, 3]).astype(int)
rand["famid"] = rand_famid(rand)
rand.loc[rand.plantype.isna(), "plantype_1"] = np.nan

table13 = rand_table(rand, "ex1_3", ["female", "blackhisp", "age", "educper", "income1cpi",
                                    "hosp", "ghindx", "cholest", "systol", "mhi"])
for p in range(1, 5):
    globals()[f"ex1_3_n_plan{p}"] = int((rand[f"plantype_{p}"] == 1).sum())
print(table13.round(3))
print("enrolled:", {p: globals()[f"ex1_3_n_plan{p}"] for p in range(1, 5)})

# %% [markdown]
# The differences between plans are small and mostly insignificant: random
# assignment balanced the groups before treatment.
#
# ## Table 1.4, Panel A — Health-care use in the RAND HIE
#
# Stata (`table14a_rev.do`) merges person-years with annual spending, groups
# the 14 plans into four types and puts spending in 1991 dollars:
# ```stata
# merge 1:1 person year using annual_spend.dta
# keep if _m==3
# replace plantype = 1 if plan==24
# ...
# gen expyear=indv_start_year+year-1
# replace out_inf=outsum*3.07 if expyear==1973
# ...
# gen tot_inf=inpdol_inf+out_inf
# reg `var' plantype_1 plantype_2 plantype_3, cl(famid)
# ```
# `gen` makes single-precision variables, so the inflated amounts are rounded
# to float; `.astype("float32")` does the same.

# %%
py = read_data("person_years.dta")
spend = read_data("annual_spend.dta")
py["year"] = py["year"].astype(int)
spend["year"] = spend["year"].astype(int)
use = py.merge(spend.drop(columns="site"), on=["person", "year"], how="inner", validate="1:1")

plan = use["plan"]
use["plantype"] = np.select(
    [plan == 24, plan.isin([1, 5]), plan.between(2, 4) | plan.between(6, 8), plan.between(9, 23)],
    [1, 2, 4, 3], default=np.nan)
for p in range(1, 5):
    use[f"plantype_{p}"] = (use.plantype == p).astype(int)
use["expyear"] = use.indv_start_year + use.year - 1
cpi = dict(zip(range(1973, 1986), [3.07, 2.76, 2.53, 2.39, 2.24, 2.09, 1.88, 1.65, 1.5, 1.41, 1.37, 1.31, 1.27]))
factor = use.expyear.map(cpi)
use["out_inf"] = (use.outsum.astype(float) * factor).astype("float32").astype(float)
use["inpdol_inf"] = (use.inpdol * factor).astype("float32").astype(float)
use["tot_inf"] = (use.inpdol_inf + use.out_inf).astype("float32").astype(float)
use["famid"] = rand_famid(use)
use["any_ins"] = use.plantype.isin([1, 2, 3]).astype(int)

table14a = rand_table(use, "ex1_4a", ["ftf", "out_inf", "totadm", "inpdol_inf", "tot_inf"])
print(table14a.round(2))

# %% [markdown]
# Free care raised spending: the free plan's participants cost about \$285 a
# year more than those on the catastrophic plan.
#
# ## Table 1.4, Panel B — Health outcomes in the RAND HIE
#
# Stata (`table14b_rev.do`): the same regressions on health measured at exit.

# %%
table14b = rand_table(rand, "ex1_4b", ["ghindxx", "cholestx", "systolx", "mhix"])
print(table14b.round(3))

# %% [markdown]
# Despite the extra spending, health at exit is about the same on every plan.
