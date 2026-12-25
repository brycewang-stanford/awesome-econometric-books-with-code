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
# # Chapter 6 — The Wages of Schooling
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mastering 'Metrics* (2014),
# Chapter 6, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
# from the book's official Stata code. The do-file
# [`stata/ch06.do`](stata/ch06.do) runs that code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Regressions with dummies for census year, year of birth and state of birth
# are compared on the coefficients the book reports.
#
# Original code for this chapter:
# [`cm_graphs.do`](original/Chapter-6-Fig-6-3-6-4/cm_graphs.do),
# [`AA_regs.do`](original/Chapter-6-Table-6-3/AA_regs.do) and
# [`ak91.do`](original/Chapter-6-Tables-6-4-6-5-Fig-6-1-6-2/ak91.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from mm_data import read_data

# %% [markdown]
# ## Table 6.2 — Returns to schooling for Twinsburg twins
#
# Ashenfelter and Krueger (1994) and Ashenfelter and Rouse (1998) surveyed
# identical twins at the Twinsburg festival. Stata (`twins.do`):
# ```stata
# replace age2 = age2/100
# reg lwage educ age age2 female white, robust
# reg dlwage deduc if first==1, noconstant robust
# ivregress 2sls lwage (educ=educt_t) age age2 female white, robust
# ivregress 2sls dlwage (deduc=deduct) if first==1, noconstant robust
# ```
# `d` variables are differences within a pair, taken once per pair
# (`first==1`). The IV columns instrument a twin's schooling with the
# schooling the *other* twin reports for them (`educt_t`), which corrects for
# measurement error. `ivregress` reports large-sample statistics: `small=False`.

# %%
twins = read_data("pubtwins.dta")
twins["age2"] = twins.age2 / 100
pairs = twins[twins["first"] == 1]

ex6_2_ols = sp.regress("lwage ~ educ + age + age2 + female + white", data=twins, robust="hc1")
ex6_2_fd = sp.regress("dlwage ~ 0 + deduc", data=pairs, robust="hc1")
ex6_2_iv = sp.iv("lwage ~ age + age2 + female + white + (educ ~ educt_t)", data=twins,
                 robust="hc1", small=False)
ex6_2_fd_iv = sp.iv("dlwage ~ 0 + (deduc ~ deduct)", data=pairs, robust="hc1", small=False)
print(sp.regtable(ex6_2_ols, ex6_2_fd, ex6_2_iv, ex6_2_fd_iv,
                  model_labels=["OLS", "Twin differences", "IV", "IV twin differences"]))

# %% [markdown]
# A year of schooling raises wages by about 11%; differencing within pairs
# drops it to 6%, and correcting the differences for measurement error brings
# it back to 11%.
#
# ## Table 6.3 — Returns to schooling using child labor law instruments
#
# Acemoglu and Angrist (2000): state compulsory schooling and child labor
# laws (`cl7`–`cl9`, the years of schooling required to work) as instruments.
# Stata (`AA_regs.do`), with sampling weights and state-clustered errors:
# ```stata
# regress indEduc i.year i.yob i.sob cl7 cl8 cl9 [pw=weight], cluster(sob)
# testparm cl*
# regress lnwkwage i.year i.yob i.sob cl7 cl8 cl9 [pw=weight], cluster(sob)
# regress lnwkwage indEduc i.year i.yob i.sob [pw=weight], cluster(sob)
# ivregress 2sls lnwkwage (indEduc = cl7 cl8 cl9) i.year i.yob i.sob [pw=weight], cluster(sob)
# ```
# and the same with state-of-birth trends, `i.sob#c.yob`. `[pw=]` is
# `weights_as="sampling"`.

# %%
aa = read_data("AA_small.dta")
fe = "C(year) + C(yob) + C(sob)"
table63 = {}
for k, spec in enumerate([fe, f"{fe} + C(sob):yob"], start=1):
    pw = dict(weights="weight", weights_as="sampling", cluster="sob")
    first = sp.regress(f"indEduc ~ {spec} + cl7 + cl8 + cl9", data=aa, **pw)
    reduced = sp.regress(f"lnwkwage ~ {spec} + cl7 + cl8 + cl9", data=aa, **pw)
    ols = sp.regress(f"lnwkwage ~ indEduc + {spec}", data=aa, **pw)
    iv = sp.iv(f"lnwkwage ~ {spec} + (indEduc ~ cl7 + cl8 + cl9)", data=aa, small=False, **pw)
    for name, model in [("first", first), ("reduced", reduced)]:
        for v in ["cl7", "cl8", "cl9"]:
            globals()[f"ex6_3_{name}{k}_{v}"] = model.params[v]
            globals()[f"ex6_3_{name}{k}_{v}_se"] = model.std_errors[v]
        globals()[f"ex6_3_{name}{k}_f"] = sp.test(model, ["cl7 = 0", "cl8 = 0", "cl9 = 0"])
    globals()[f"ex6_3_first{k}_n"] = first.nobs
    globals()[f"ex6_3_ols{k}"], globals()[f"ex6_3_ols{k}_se"] = ols.params["indEduc"], ols.std_errors["indEduc"]
    globals()[f"ex6_3_iv{k}"], globals()[f"ex6_3_iv{k}_se"] = iv.params["indEduc"], iv.std_errors["indEduc"]
    globals()[f"ex6_3_iv{k}_n"] = iv.nobs
    table63["no trends" if k == 1 else "state trends"] = {
        "first stage cl7": first.params["cl7"], "first stage cl8": first.params["cl8"],
        "first stage cl9": first.params["cl9"],
        "first-stage F": globals()[f"ex6_3_first{k}_f"]["statistic"],
        "OLS": ols.params["indEduc"], "2SLS": iv.params["indEduc"], "2SLS SE": iv.std_errors["indEduc"]}
print(pd.DataFrame(table63).round(3))

# %% [markdown]
# Without state trends, 2SLS gives 0.124 against OLS 0.075; with trends the
# instruments are weak and the 2SLS estimate is imprecise.
#
# **The trends column is a numerical trap in Stata, not here.** Year of birth
# runs from 1900 to 1949 and is interacted with 48 state dummies, so the
# design matrix is badly conditioned. Written as above, Stata's `ivregress`
# reports 0.399472. With the same state trends centred and scaled within
# state it gives 0.399353 (standard error 0.360385), and so does a first
# stage and a second stage run with `regress`. StatsPAI gives 0.399353 from
# the uncentred trends. The do-file therefore passes the centred trends to
# `ivregress`, and also runs the 2SLS after partialling out the controls
# (Frisch–Waugh–Lovell).

# %%
ex6_3_iv2_fwl, ex6_3_iv2_fwl_se = ex6_3_iv2, ex6_3_iv2_se
print(f"StatsPAI 2SLS with state trends: {ex6_3_iv2:.9f} (SE {ex6_3_iv2_se:.9f})")
_TRENDS = "Stata settings: "
PARITY_NOTES = {
    "ex6_3_iv2": _TRENDS + "ivregress gets the state trends centred and scaled within state, which span the same space. "
                           "With the book's i.sob#c.yob it loses digits and reports 0.399472 (ex6_3_iv2_fwl: 0.399353)",
    "ex6_3_iv2_se": _TRENDS + "as ex6_3_iv2; the book's command reports 0.360590 instead of 0.360385",
    **{k: _TRENDS + "the same 2SLS after partialling out the controls (Frisch-Waugh-Lovell)"
       for k in ("ex6_3_iv2_fwl", "ex6_3_iv2_fwl_se")},
}

# %% [markdown]
# ## Table 6.4 — IV recipe with a single quarter-of-birth instrument
#
# Angrist and Krueger (1991): men born in the fourth quarter start school
# younger and can drop out with more schooling. Stata (`ak91.do`):
# ```stata
# tab qob, gen(q)
# reg lnw q4, robust
# reg s q4, robust
# ivregress 2sls lnw (s = q4), robust
# ```

# %%
ak = read_data("ak91.dta")
for q in range(1, 5):
    ak[f"q{q}"] = (ak.qob == q).astype(int)
ak["age"] = ((79 - ak.yob) * 4 + 5 - ak.qob) / 4

ex6_4_reduced = sp.regress("lnw ~ q4", data=ak, robust="hc1")
ex6_4_first = sp.regress("s ~ q4", data=ak, robust="hc1")
ex6_4_iv = sp.iv("lnw ~ (s ~ q4)", data=ak, robust="hc1", small=False)
recipe = pd.DataFrame({
    "Born in Q1–Q3": [ex6_4_reduced.params["Intercept"], ex6_4_first.params["Intercept"], None],
    "Born in Q4": [ex6_4_reduced.params.sum(), ex6_4_first.params.sum(), None],
    "Difference": [ex6_4_reduced.params["q4"], ex6_4_first.params["q4"], ex6_4_iv.params["s"]],
    "(SE)": [ex6_4_reduced.std_errors["q4"], ex6_4_first.std_errors["q4"], ex6_4_iv.std_errors["s"]],
}, index=["ln weekly wage", "years of schooling", "Wald estimate"])
print(recipe.round(4))

# %% [markdown]
# The Wald estimate is the reduced form over the first stage:
# 0.0068 / 0.092 = 0.074.
#
# ## Table 6.5 — OLS and 2SLS returns to schooling with quarter-of-birth instruments
#
# ```stata
# reg lnw s, robust
# reg s q4
# testparm q4
# ivregress 2sls lnw (s = q4), robust
# reg lnw s i.yob, robust
# ivregress 2sls lnw (s = q4) i.yob, robust
# reg s q2 q3 q4 i.yob
# ivregress 2sls lnw (s = i.qob) i.yob, robust
# ```
# The first-stage F statistics come from conventional (non-robust) first
# stages, as in the book's code. `i.qob` is the three dummies `q2`–`q4`.

# %%
ex6_5_col1 = sp.regress("lnw ~ s", data=ak, robust="hc1")
ex6_5_col2_f = sp.test(sp.regress("s ~ q4", data=ak), "q4 = 0")
ex6_5_col2 = sp.iv("lnw ~ (s ~ q4)", data=ak, robust="hc1", small=False)
col3 = sp.regress("lnw ~ s + C(yob)", data=ak, robust="hc1")
ex6_5_col3, ex6_5_col3_se, ex6_5_col3_n = col3.params["s"], col3.std_errors["s"], col3.nobs
ex6_5_col4_f = sp.test(sp.regress("s ~ q4 + C(yob)", data=ak), "q4 = 0")
col4 = sp.iv("lnw ~ C(yob) + (s ~ q4)", data=ak, robust="hc1", small=False)
ex6_5_col4, ex6_5_col4_se = col4.params["s"], col4.std_errors["s"]
ex6_5_col5_f = sp.test(sp.regress("s ~ q2 + q3 + q4 + C(yob)", data=ak), ["q2 = 0", "q3 = 0", "q4 = 0"])
col5 = sp.iv("lnw ~ C(yob) + (s ~ q2 + q3 + q4)", data=ak, robust="hc1", small=False)
ex6_5_col5, ex6_5_col5_se = col5.params["s"], col5.std_errors["s"]

table65 = pd.DataFrame({
    "(1) OLS": [ex6_5_col1.params["s"], ex6_5_col1.std_errors["s"], None],
    "(2) 2SLS, Q4": [ex6_5_col2.params["s"], ex6_5_col2.std_errors["s"], ex6_5_col2_f["statistic"]],
    "(3) OLS + yob": [ex6_5_col3, ex6_5_col3_se, None],
    "(4) 2SLS, Q4 + yob": [ex6_5_col4, ex6_5_col4_se, ex6_5_col4_f["statistic"]],
    "(5) 2SLS, 3 QOB + yob": [ex6_5_col5, ex6_5_col5_se, ex6_5_col5_f["statistic"]],
}, index=["years of schooling", "(SE)", "first-stage F"])
print(table65.round(4))

# %% [markdown]
# ## Figures 6.1 and 6.2 — Schooling and earnings by quarter of birth
#
# ```stata
# collapse s lnw q*, by(age)
# ```

# %%
cells = sp.collapse(ak, "(mean) s lnw q1 q2 q3 q4", by="age").sort_values("age").reset_index(drop=True)
ex6_1_cells = len(cells)
for i, row in cells.iterrows():
    globals()[f"ex6_1_s_{i + 1}"] = row["s"]
    globals()[f"ex6_2_lnw_{i + 1}"] = row["lnw"]
cells["yob"] = 80 - cells.age

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for ax, var, label in [(axes[0], "s", "Years of education"), (axes[1], "lnw", "Log weekly earnings")]:
    ax.plot(cells.yob, cells[var], color="gray")
    ax.scatter(cells.yob[cells.q4 == 1], cells[var][cells.q4 == 1], label="Quarter 4")
    ax.scatter(cells.yob[cells.q1 == 1], cells[var][cells.q1 == 1], facecolors="none",
               edgecolors="black", label="Quarter 1")
    ax.set_xlabel("Year of birth")
    ax.set_ylabel(label)
    ax.legend()
axes[0].set_title("Figure 6.1")
axes[1].set_title("Figure 6.2")
plt.show()

# %% [markdown]
# ## Figures 6.3 and 6.4 — The last-chance exam (Clark and Martorell 2014)
#
# Texas students who fail the exit exam a last time do not get a diploma.
# Stata (`cm_graphs.do`) fits a quartic on each side of the passing score,
# weighting each score cell by its size:
# ```stata
# gen test_lcs_pass=(minscore>=0)
# gen test_lcs_left_min`i'=(minscore^(`i'))*(test_lcs_pass==0)
# gen test_lcs_right_min`i'=(minscore^(`i'))*(test_lcs_pass==1)
# reg receivehsd test_lcs_pass test_lcs_left_min1-4 if minscore<0 [w=n]
# reg receivehsd test_lcs_pass test_lcs_right_min1-4 if minscore>=0 [w=n]
# reg avgearnings test_lcs_pass test_lcs_left_min1-4 if minscore<0 & minscore>=-30 [w=person_years]
# reg avgearnings test_lcs_pass test_lcs_right_min1-4 if minscore>=0 [w=person_years]
# ```
# On each side `test_lcs_pass` is constant, so it is collinear with the
# intercept and `regress` omits it. The jump at the cutoff is the difference
# between the two intercepts.

# %%
cm = read_data("clark_martorell_cellmeans.dta")
cm["test_lcs_pass"] = (cm.minscore >= 0).astype(int)
for i in range(1, 5):
    cm[f"test_lcs_left_min{i}"] = cm.minscore ** i * (cm.test_lcs_pass == 0)
    cm[f"test_lcs_right_min{i}"] = cm.minscore ** i * (cm.test_lcs_pass == 1)
left_terms = " + ".join(f"test_lcs_left_min{i}" for i in range(1, 5))
right_terms = " + ".join(f"test_lcs_right_min{i}" for i in range(1, 5))
left, right = cm[cm.minscore < 0], cm[cm.minscore >= 0]

ex6_3_fig_hsd_left = sp.regress(f"receivehsd ~ test_lcs_pass + {left_terms}", data=left, weights="n")
ex6_3_fig_hsd_right = sp.regress(f"receivehsd ~ test_lcs_pass + {right_terms}", data=right, weights="n")
ex6_3_fig_hsd_jump = ex6_3_fig_hsd_right.params["Intercept"] - ex6_3_fig_hsd_left.params["Intercept"]

earn_left = left[left.minscore >= -30]
ex6_4_fig_earn_left = sp.regress(f"avgearnings ~ test_lcs_pass + {left_terms}", data=earn_left,
                                 weights="person_years")
ex6_4_fig_earn_right = sp.regress(f"avgearnings ~ test_lcs_pass + {right_terms}", data=right,
                                  weights="person_years")
ex6_4_fig_earn_jump = ex6_4_fig_earn_right.params["Intercept"] - ex6_4_fig_earn_left.params["Intercept"]
print(f"diploma receipt jumps by {ex6_3_fig_hsd_jump:.3f} at the cutoff; "
      f"earnings by ${ex6_4_fig_earn_jump:,.0f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for ax, y, models, data_l, label in [
        (axes[0], "receivehsd", (ex6_3_fig_hsd_left, ex6_3_fig_hsd_right), left, "Fraction receiving diploma"),
        (axes[1], "avgearnings", (ex6_4_fig_earn_left, ex6_4_fig_earn_right), earn_left, "Annual earnings")]:
    ax.scatter(cm.minscore, cm[y], color="black", s=12)
    for model, part in zip(models, (data_l, right)):
        part = part.sort_values("minscore")
        ax.plot(part.minscore, model.predict(part), color="black")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Test score relative to cutoff")
    ax.set_ylabel(label)
axes[0].set_title("Figure 6.3")
axes[1].set_title("Figure 6.4")
plt.show()

# %% [markdown]
# Passing the last-chance exam raises the probability of a diploma by about
# 0.42, but annual earnings barely change: the diploma's "sheepskin" value
# is small.
