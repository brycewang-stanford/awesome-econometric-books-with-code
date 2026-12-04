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
# # Chapter 15 — Panel Data Models
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 15,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch15.do`](stata/ch15.do) runs Adkins and Hill's
# `chap15.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.panel(data, formula, entity=, time=, method="fe" | "re" | "be")` is
# `xtreg, fe / re / be`; `cluster=` is `vce(cluster)` (and Stata's
# `xtreg, fe vce(robust)`, which clusters by panel). The random-effects
# result carries theta, sigma_u and sigma_e in `model_info`. The
# Hausman–Taylor estimator (`xthtaylor`) is `sp.xthtaylor`.
#
# Original code for this chapter: [`chap15.do`](original/chap15.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import read_data
from poefit import summ


def sse(m) -> float:
    return float((np.asarray(m.residuals()) ** 2).sum())


def swamy_arora(data, formula, entity, time):
    """sigma_e, sigma_u and theta by hand, as the book computes them (balanced panel)."""
    fe = sp.panel(data, formula, entity=entity, time=time, method="fe")
    be = sp.panel(data, formula, entity=entity, time=time, method="be")
    n, t = data[entity].nunique(), len(data) / data[entity].nunique()
    s2e = sse(fe) / (len(data) - n - len(fe.params))    # fe drops time-invariant regressors
    s2u = sse(be) / (n - len(be.params)) - s2e / t      # be keeps them, with a constant
    return np.sqrt(s2e), np.sqrt(max(s2u, 0.0)), 1 - np.sqrt(s2e / (t * s2u + s2e))


nls = read_data("nls_panel")
ex15_1 = summ(nls, ["lwage", "educ", "south", "black", "union", "exper", "tenure"])

# %% [markdown]
# ## Examples 15.2–15.3 — First differences
#
# ```stata
# regress D.lsales D.lcapital D.llabor, noconstant     // 2005-2006
# regress D.lwage D.educ D.exper, noconstant           // 1987-1988
# ```
# `educ` does not change between 1987 and 1988, so D.educ is all zero and
# both programs drop it.

# %%
def first_diff(d, entity, time, cols):
    d = d.sort_values([entity, time]).copy()
    for c in cols:
        d[f"d_{c}"] = d[c] - sp.lag(d, c, 1, id=entity, time=time)
    return d


chem2 = read_data("chemical2")
c56 = first_diff(chem2[chem2.year > 2004], "firm", "year", ["lsales", "lcapital", "llabor"])
ex15_2_pooled = sp.regress("lsales ~ lcapital + llabor", data=c56)
ex15_2_fd = sp.regress("d_lsales ~ d_lcapital + d_llabor - 1", data=c56)
n78 = first_diff(nls[nls.year > 86], "id", "year", ["lwage", "educ", "exper"])
ex15_3_a = sp.regress("d_lwage ~ d_educ + d_exper - 1", data=n78)
ex15_3_b = sp.regress("d_lwage ~ d_exper - 1", data=n78)
print(sp.regtable(ex15_2_pooled, ex15_2_fd))

# %% [markdown]
# ## Examples 15.4–15.6 — Fixed effects: within and LSDV estimators
#
# ```stata
# xtreg lsales lcapital llabor, fe
# reg lsales bn.firm lcapital llabor, noconstant
# ```

# %%
f = "lsales ~ lcapital + llabor"
ex15_4 = sp.panel(chem2[chem2.year > 2004], f, entity="firm", time="year", method="fe")
ex15_5 = sp.panel(chem2, f, entity="firm", time="year", method="fe")
ex15_5_f_f = ex15_5.f_test_effects()["statistic"]
s_e, _, _ = swamy_arora(chem2, f, "firm", "year")
ex15_5_sigma_e = s_e
# sigma_u of xtreg, fe: the standard deviation of the estimated firm effects
g = chem2.groupby("firm")[["lsales", "lcapital", "llabor"]].mean()
u = g.lsales - ex15_5.params["lcapital"] * g.lcapital - ex15_5.params["llabor"] * g.llabor
ex15_5_sigma_u = float(u.std(ddof=1))
ex15_6_lsdv = sp.regress("lsales ~ C(firm) + lcapital + llabor - 1", data=chem2)
print(ex15_5.summary())

# %% [markdown]
# ## Examples 15.7–15.8 — Robust and cluster-robust standard errors

# %%
ex15_7_ols = sp.regress(f, data=chem2)
ex15_7_robust = sp.regress(f, data=chem2, robust="hc1")
ex15_7_cluster = sp.regress(f, data=chem2, cluster="firm")
ex15_8_cluster = sp.panel(chem2, f, entity="firm", time="year", method="fe", cluster="firm")
print(sp.regtable(ex15_7_ols, ex15_7_robust, ex15_7_cluster, model_labels=["usual", "robust", "cluster"]))

# %% [markdown]
# ## Examples 15.9–15.10 — Random effects
#
# ```stata
# xtreg lsales lcapital llabor, re
# xtreg lwage educ exper exper2 tenure tenure2 black south union, re
# xtreg ..., be
# ```
# The book also computes the random-effects estimator by hand: theta from
# the within and between regressions, then OLS on the partially demeaned
# data, y − theta·ȳᵢ.

# %%
ex15_9 = sp.panel(chem2, f, entity="firm", time="year", method="re")
ex15_9_sigma_u, ex15_9_theta = ex15_9.model_info["sigma_u"], ex15_9.model_info["theta"]
ex15_9_cluster = sp.panel(chem2, f, entity="firm", time="year", method="re", cluster="firm")
x1 = ["educ", "exper", "exper2", "tenure", "tenure2", "black", "south", "union"]
fw = "lwage ~ " + " + ".join(x1)
ex15_10_fe = sp.panel(nls, fw, entity="id", time="year", method="fe")
ex15_10_re = sp.panel(nls, fw, entity="id", time="year", method="re")
ex15_10_be = sp.panel(nls, fw, entity="id", time="year", method="be")
ex15_10_theta = ex15_10_re.model_info["theta"]
_, _, ex15_10_theta_hand = swamy_arora(nls, fw, "id", "year")
th = ex15_10_theta
gls = nls.copy()
gls["one"] = 1.0
for v in ["lwage", "one"] + x1:
    gls[f"{v}d"] = gls[v] - th * gls.groupby("id")[v].transform("mean")
gls = gls.astype({c: "float32" for c in gls.columns if c.endswith("d") and c != "id"}).astype(float)
ex15_10_gls = sp.regress("lwaged ~ " + " + ".join(f"{v}d" for v in ["educ", "exper", "exper2", "tenure",
                         "tenure2", "black", "south", "union", "one"]) + " - 1", data=gls)
print(f"theta = {ex15_10_theta:.4f}")
print(sp.regtable(ex15_10_fe, ex15_10_re, ex15_10_gls, model_labels=["FE", "RE", "RE by hand"]))

# %% [markdown]
# ## Examples 15.11–15.12 — Testing for random effects; Hausman tests
#
# ```stata
# xttest0                    // Breusch-Pagan LM test
# hausman fe re
# ```

# %%
chem3 = read_data("chemical3")
re3 = sp.panel(chem3, f, entity="firm", time="year", method="re")
fe3 = sp.panel(chem3, f, entity="firm", time="year", method="fe")
ex15_11_xttest0 = re3.bp_lm_test()["statistic"]
ols3 = sp.regress(f, data=chem3)
e = pd.Series(np.asarray(ols3.residuals()), index=chem3.index)
n, t = chem3.firm.nunique(), len(chem3) / chem3.firm.nunique()
sum_sq = (e.groupby(chem3.firm).sum() ** 2).sum()
ex15_11_lm = (sum_sq / sse(ols3) - 1) * np.sqrt(n * t / (2 * (t - 1)))
ex15_12_t = ((fe3.params["lcapital"] - re3.params["lcapital"])
             / np.sqrt(fe3.std_errors["lcapital"] ** 2 - re3.std_errors["lcapital"] ** 2))
ex15_12_hausman = sp.hausman(fe3, re3)["statistic"]
ex15_12_wage_hausman = sp.hausman(ex15_10_fe, ex15_10_re)["statistic"]
print(f"LM = {ex15_11_lm:.3f} (squared: {ex15_11_lm ** 2:.3f} = xttest0 {ex15_11_xttest0:.3f}); "
      f"Hausman chi2: chemicals {ex15_12_hausman:.3f}, wages {ex15_12_wage_hausman:.3f}")

# %% [markdown]
# ## Example 15.13 — The Mundlak approach
#
# Adding the firm means of the regressors to the random-effects model; a test
# that their coefficients are zero is a test of the random-effects assumption.

# %%
for v in ("lcapital", "llabor"):
    chem3[f"{v}bar"] = chem3.groupby("firm")[v].transform("mean")
fm = "lsales ~ lcapital + llabor + lcapitalbar + llaborbar"
ex15_13_ols = sp.regress(fm, data=chem3, cluster="firm")
ex15_13_ols_f = sp.test(ex15_13_ols, "lcapitalbar llaborbar")["statistic"]
ex15_13_re = sp.panel(chem3, fm, entity="firm", time="year", method="re")
ex15_13_re_chi2 = sp.test(ex15_13_re, "lcapitalbar llaborbar")["statistic"]
ex15_13_re_cluster = sp.panel(chem3, fm, entity="firm", time="year", method="re", cluster="firm")
ex15_13_re_cluster_chi2 = sp.test(ex15_13_re_cluster, "lcapitalbar llaborbar")["statistic"]
xm = ["exper", "exper2", "tenure", "tenure2", "south", "union"]
for v in xm:
    nls[f"{v}bar"] = nls.groupby("id")[v].transform("mean")
fwm = "lwage ~ " + " + ".join([f"{v}bar" for v in xm] + xm + ["educ", "black"])
ex15_13_wage = sp.panel(nls, fwm, entity="id", time="year", method="re")
ex15_13_wage_chi2 = sp.test(ex15_13_wage, " ".join(f"{v}bar" for v in xm))["statistic"]
ex15_13_wage_cluster = sp.panel(nls, fwm, entity="id", time="year", method="re", cluster="id")
ex15_13_wage_cluster_chi2 = sp.test(ex15_13_wage_cluster, " ".join(f"{v}bar" for v in xm))["statistic"]
print(f"Mundlak tests: chemicals chi2 = {ex15_13_re_chi2:.3f}; wages chi2 = {ex15_13_wage_chi2:.3f}")

# %% [markdown]
# ## Example 15.16 — The Hausman–Taylor estimator
#
# Education is constant over the five years, so fixed effects cannot estimate
# its return. Hausman–Taylor can, treating `south` and `educ` as correlated
# with the individual effect and using the other regressors as instruments.
#
# ```stata
# xthtaylor lwage educ black exper exper2 tenure tenure2 south union, ///
#     endog(south educ) constant(educ black)
# ```

# %%
nls_ht = read_data("nls_panel")
ex15_16 = sp.xthtaylor("lwage ~ educ + black + exper + exper2 + tenure + tenure2 + south + union",
                       data=nls_ht, id="id", endog=["south", "educ"])
ex15_16_sigma_u, ex15_16_sigma_e = ex15_16.model_info["sigma_u"], ex15_16.model_info["sigma_e"]
print(ex15_16.summary())

# %%
PARITY_NOTES = {
    "ex15_10_be": "coefficients and standard errors identical (1e-13); N differs by convention: "
                  "Stata's xtreg, be reports the number of observations (3,580), sp.panel the "
                  "number of groups in the between regression (716)",
}
