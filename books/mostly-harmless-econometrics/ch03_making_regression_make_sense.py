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
# # Chapter 3 — Making Regression Make Sense
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics*
# (2009), Chapter 3, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch03.do`](stata/ch03.do) runs the same analysis in
# Stata; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Data: the 1980 census extract of Angrist and Krueger (1991), men born
# 1930–39 (`asciiqob.txt`, Angrist Data Archive), and the Dehejia–Wahba
# NSW/CPS files with the authors' `Dehejia-Wahba.do` (MHE Data Archive).
# Tables 3.2.1 (NLSY) and 3.3.1 (Angrist 1998, SAS-only data) are not covered.
#
# Original code for this chapter:
# [`Dehejia-Wahba.do`](original/Dehejia-Wahba.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from mhe_data import read_data

# %% [markdown]
# ## Figure 3.1.2 — The CEF of log weekly wages given schooling
#
# Stata:
# ```stata
# infile double(lwklywge educ yob qob pob) using asciiqob.txt, clear
# reg lwklywge educ
# collapse (mean) lwklywge, by(educ)
# ```

# %%
ak = read_data("asciiqob.txt")
ex3_1_2_ols = sp.regress("lwklywge ~ educ", data=ak)
cef = ak.groupby("educ")["lwklywge"].agg(["mean", "size"])
ex3_1_2_ncells = len(cef)
for e, m in cef["mean"].items():
    globals()[f"ex3_1_2_cef_{int(e)}"] = m

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(cef.index, cef["mean"], "o-", color="black", label="CEF")
ax.plot(cef.index, ex3_1_2_ols.params["Intercept"] + ex3_1_2_ols.params["educ"] * cef.index,
        "--", color="gray", label="Regression line")
ax.set_xlabel("Years of completed education")
ax.set_ylabel("Log weekly earnings")
ax.legend()
plt.show()

# %% [markdown]
# ## Figure 3.1.3 — Regression threads the CEF
#
# Regressing the cell means on schooling, weighted by the number of people
# in each cell, gives exactly the micro-data slope (Section 3.1.2). Only the
# standard errors change. Stata (the code behind the figure):
# ```stata
# reg lwklywge educ
# reg lwklywge educ, robust
# gen count = 1 if e(sample)
# collapse (sum) count (mean) lwklywge, by(educ)
# reg lwklywge educ [aweight = count]
# reg lwklywge educ [aweight = count], robust
# ```

# %%
ex3_1_3_micro = sp.regress("lwklywge ~ educ", data=ak)
ex3_1_3_micro_rob = sp.regress("lwklywge ~ educ", data=ak, robust="hc1")
cells = ak.groupby("educ").agg(count=("lwklywge", "size"), lwklywge=("lwklywge", "mean")).reset_index()
ex3_1_3_grouped = sp.regress("lwklywge ~ educ", data=cells, weights="count")
ex3_1_3_grouped_rob = sp.regress("lwklywge ~ educ", data=cells, weights="count", robust="hc1")
print(sp.regtable([ex3_1_3_micro, ex3_1_3_micro_rob, ex3_1_3_grouped, ex3_1_3_grouped_rob]))

# %% [markdown]
# The slope is 0.0709 in all four columns. The grouped standard errors are
# about ten times the micro ones, because 21 cells carry no information on
# the residual variation within cells.
#
# ## Table 3.3.2 — Covariate means in the NSW and observational control samples
#
# The CPS columns are screened on an estimated propensity score: a probit of
# treatment on the covariates, keeping people with 0.1 < p < 0.9. Stata:
# ```stata
# use cps1re74, clear
# estpost summarize `summary_var' if treat == 0
# probit treat age age2 ed black hisp married nodeg re74 re75
# predict p_score, pr
# keep if p_score > 0.1 & p_score < 0.9
# estpost summarize `summary_var' if treat == 0
# ```

# %%
summary_var = ["age", "ed", "black", "hisp", "nodeg", "married", "re74", "re75"]
pscore_var = "age + age2 + ed + black + hisp + married + nodeg + re74 + re75"

nsw = read_data("nswre74.dta")
cols = {"NSW treated": nsw[nsw.treat == 1], "NSW control": nsw[nsw.treat == 0]}
for v in summary_var:
    globals()[f"ex3_3_2_nswt_{v}"] = cols["NSW treated"][v].mean()
    globals()[f"ex3_3_2_nswc_{v}"] = cols["NSW control"][v].mean()
for s in ["cps1", "cps3"]:
    d = read_data(f"{s}re74.dta")
    cols[f"Full {s.upper()}"] = d[d.treat == 0]
    for v in summary_var:
        globals()[f"ex3_3_2_{s}_{v}"] = d.loc[d.treat == 0, v].mean()
    pr = sp.probit(f"treat ~ {pscore_var}", data=d)
    globals()[f"ex3_3_2_{s}_probit"] = pr
    d = d[(pr.predict(d) > 0.1) & (pr.predict(d) < 0.9)]
    cols[f"P-score {s.upper()}"] = d[d.treat == 0]
    globals()[f"ex3_3_2_{s}ps_n"] = int((d.treat == 0).sum())
    for v in summary_var:
        globals()[f"ex3_3_2_{s}ps_{v}"] = d.loc[d.treat == 0, v].mean()

table = pd.DataFrame({c: df[summary_var].mean() for c, df in cols.items()})
table.loc["N"] = [len(df) for df in cols.values()]
print(table.round(2))

# %% [markdown]
# The full CPS samples are older, more educated, less often Black and earn
# far more than the NSW trainees; screening on the propensity score makes
# them look much more like the experimental controls.
#
# ## Table 3.3.3 — Regression estimates of NSW training effects using alternate controls
#
# Earnings in 1978 on treatment and five sets of controls (the "a" rows add
# a marriage dummy). The right-hand panel re-estimates on the
# propensity-score screened samples, with the probit specification equal to
# the regression specification. Stata (`Dehejia-Wahba.do`):
# ```stata
# foreach set in nswre74 cps1re74 cps3re74 {
#     forvalues t = 1/5 {
#         reg re78 treat `spec`t''
#         ...
# foreach set in cps1re74 cps3re74 {
#     forvalues t = 2/5 {
#         probit treat `spec`t''
#         predict pscore, pr
#         keep if pscore > .1 & pscore < .9
#         reg re78 treat `spec`t''
# ```

# %%
spec = {
    "1": "", "2": "age + age2 + ed + black + hisp + nodeg", "3": "re75",
    "4": "re75 + age + age2 + ed + black + hisp + nodeg",
    "5": "re74 + re75 + age + age2 + ed + black + hisp + nodeg",
}
spec.update({f"{t}a": spec[t] + " + married" for t in ("2", "4", "5")})
order = ["1", "2", "2a", "3", "4", "4a", "5", "5a"]

rows = {}
for s, file in [("nswr", "nswre74.dta"), ("cps1", "cps1re74.dta"), ("cps3", "cps3re74.dta")]:
    d = read_data(file)
    for t in order:
        rhs = "treat" + (" + " + spec[t] if spec[t] else "")
        m = sp.regress(f"re78 ~ {rhs}", data=d)
        globals()[f"ex3_3_3_{s}_{t}"] = m
        rows.setdefault(t, {})[s] = f"{m.params['treat']:,.0f} ({m.std_errors['treat']:,.0f})"

for s, file in [("cps1", "cps1re74.dta"), ("cps3", "cps3re74.dta")]:
    d = read_data(file)
    for t in order[1:]:
        p = sp.probit(f"treat ~ {spec[t]}", data=d).predict(d)
        dd = d[(p > 0.1) & (p < 0.9)]
        globals()[f"ex3_3_3_{s}ps_{t}_n1"] = int((dd.treat == 1).sum())
        globals()[f"ex3_3_3_{s}ps_{t}_n0"] = int((dd.treat == 0).sum())
        if len(dd) == 0:
            rows[t][f"{s} p-score"] = "no obs."
            continue
        m = sp.regress(f"re78 ~ treat + {spec[t]}", data=dd)
        globals()[f"ex3_3_3_{s}ps_{t}_b"] = m.params["treat"]
        globals()[f"ex3_3_3_{s}ps_{t}_se"] = m.std_errors["treat"]
        rows[t][f"{s} p-score"] = f"{m.params['treat']:,.0f} ({m.std_errors['treat']:,.0f})"

print(pd.DataFrame(rows).T.fillna(""))

# %% [markdown]
# With the full CPS-1 comparison group the raw difference is −8,498: the
# NSW trainees earn far less than the average CPS worker. Controlling for
# demographics and, above all, past earnings brings the estimate close to
# the experimental 1,794; the propensity-score screened samples get there
# too (with only lagged earnings in the probit, the CPS-1 screen leaves no
# one, as the authors' program reports).
