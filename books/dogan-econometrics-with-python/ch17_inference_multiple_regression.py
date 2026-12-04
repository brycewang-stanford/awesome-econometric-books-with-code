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
# # Chapter 17 — Hypothesis Tests and Confidence Intervals in Multiple Regression
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*,
# [Chapter 17](https://osmdogan.github.io/Python_Book/Chapter7-MultipleRegressionInference.html)
# (Stock and Watson, Chapter 7): single and joint tests in the test score
# regression, Bonferroni critical values, a confidence set for two
# coefficients and the specifications of Table 14.3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch17.do`](stata/ch17.do).
#
# statsmodels' `fit(cov_type="HC1")` reports large-sample (normal) p-values
# and intervals; `sp.regress(..., robust="hc1")` reports the t distribution
# with $n-k-1$ degrees of freedom, as Stata's `regress, vce(robust)`. The
# book's normal-based numbers are computed from the same estimates and
# standard errors below.
#
# Original code for this chapter:
# [`Chapter7-MultipleRegressionInference.qmd`](original/Chapter7-MultipleRegressionInference.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from dg_data import read
from dgfit import scalars

# %% [markdown]
# ## Hypothesis tests and confidence intervals for a single coefficient

# %%
# Stata: import excel caschool.xlsx, sheet("caschool") firstrow
data = read("caschool.xlsx", sheet_name="caschool", header=0)
# Stata: gen double expn = expn_stu/1000
data["expn"] = data["expn_stu"] / 1000

# Stata: regress testscr str expn el_pct / regress testscr str expn el_pct, vce(robust)
sec17_1_homo = sp.regress("testscr ~ str + expn + el_pct", data=data)
sec17_1_hc1 = sp.regress("testscr ~ str + expn + el_pct", data=data, robust="hc1")
print(sp.regtable(sec17_1_homo, sec17_1_hc1, model_labels=["Homoskedastic Model", "Heteroskedastic Model"]))

# %%
result2 = sec17_1_hc1
z = stats.norm.ppf(0.975)
t = result2.tvalues["str"]
p_normal = 2 * stats.norm.cdf(-abs(t))
print("p-value (normal):", round(p_normal, 3))
ci_normal = pd.DataFrame({"lower": result2.params - z * result2.std_errors,
                          "upper": result2.params + z * result2.std_errors})
print(ci_normal.round(2))
# Stata: 2*normal(-abs(_b[str]/_se[str])); _b[x] -/+ invnormal(0.975)*_se[x]
sec17_1_p = scalars(p_normal=p_normal, p_t=result2.pvalues["str"])
order = ["str", "expn", "el_pct", "Intercept"]
sec17_1_ci_normal = scalars(**{f"{s}_{k}": ci_normal.loc[k, col] for s, col in (("lo", "lower"), ("hi", "upper"))
                               for k in order})

# %% [markdown]
# ## Tests of joint hypotheses
#
# The critical value of the $F_{5,10}$ distribution at 5%, as in the book's
# figure.

# %%
d1, d2, alpha = 5, 10, 0.05
critical_value = stats.f.ppf(1 - alpha, d1, d2)
# Stata: invFtail(5, 10, 0.05)
sec17_2_fcrit = scalars(crit=critical_value)
x = np.linspace(0, 5, 1000)
y = stats.f.pdf(x, d1, d2)
plt.figure(figsize=(5, 4))
plt.plot(x, y, color="steelblue", label="F-distribution")
plt.fill_between(x, y, where=x > critical_value, color="steelblue", alpha=0.5, label="Area = significance level")
plt.annotate("Critical value", xy=(critical_value, 0), xytext=(critical_value + 0.5, 0.2),
             arrowprops=dict(arrowstyle="->", lw=1))
plt.xlabel("F-statistic values")
plt.ylabel("Density")
plt.legend(frameon=False)
plt.xlim(0, 5)
plt.show()

# %% [markdown]
# ### Application to test scores and the student–teacher ratio

# %%
# Stata: test str expn
f_test = sp.test(result2, "str=0, expn=0")
print(f_test)
# The book's large-sample p-value and critical value: chi2(2)/2
# Stata: chi2tail(2, 2*r(F)); invchi2tail(2, 0.05)/2
sec17_3_joint = scalars(F=f_test["statistic"], p=f_test["pvalue"],
                        p_chi2=stats.chi2.sf(2 * f_test["statistic"], df=2),
                        crit=stats.chi2.ppf(1 - 0.05, df=2) / 2)

# Stata: e(F), Ftail(e(df_m), e(df_r), e(F)) -- the robust overall F test
print(result2.diagnostics["F-statistic"], result2.diagnostics["Prob (F-statistic)"])
sec17_3_overall = scalars(F=result2.diagnostics["F-statistic"], p=result2.diagnostics["Prob (F-statistic)"])

# Stata: test str expn el_pct
t3 = sp.test(result2, "str=0, expn=0, el_pct=0")
sec17_3_all = scalars(F=t3["statistic"], p=t3["pvalue"])
# Stata: test str = expn
t4 = sp.test(result2, "str=expn")
sec17_3_eq = scalars(F=t4["statistic"], p=t4["pvalue"])
print(t3, t4, sep="\n")

# %% [markdown]
# ## The Bonferroni test of a joint hypothesis

# %%
# Stata: invnormal(1 - alpha/(2q))
alphas, restrictions = [0.10, 0.05, 0.01], [2, 3, 4]
bonf = pd.DataFrame({f"alpha = {a}": {q: stats.norm.ppf(1 - a / (2 * q)) for q in restrictions} for a in alphas})
bonf.index.name = "Number of Restrictions (q)"
print(bonf)
sec17_4_bonferroni = scalars(**{f"a{int(a * 100)}_q{q}": bonf.loc[q, f"alpha = {a}"]
                                for a in alphas for q in restrictions})

# %% [markdown]
# ## Confidence sets for multiple coefficients
#
# The 95% confidence set for the coefficients on `str` and `expn` is the
# set of values not rejected by the joint (robust) F test. The book
# evaluates the test on a 30 × 30 grid; the parity check compares all 900
# F statistics.

# %%
f_critical = stats.chi2.ppf(1 - 0.05, df=2) / 2
b = result2.params[["str", "expn"]]
str_vals = np.linspace(b["str"] - 2.0, b["str"] + 2.0, 30)
expn_vals = np.linspace(b["expn"] - 5, b["expn"] + 5, 30)
str_grid, expn_grid = np.meshgrid(str_vals, expn_vals)
f_values = np.zeros_like(str_grid)
for i in range(30):
    for j in range(30):
        # Stata: test (str = s) (expn = e)
        f_values[i, j] = sp.test(result2, f"str = {float(str_grid[i, j])!r}, expn = {float(expn_grid[i, j])!r}")["statistic"]
sec17_4_confset = scalars(**{f"f_{i + 1}_{j + 1}": f_values[i, j] for i in range(30) for j in range(30)})

plt.figure(figsize=(6, 4.5))
plt.contour(str_grid, expn_grid, f_values, levels=[f_critical], colors="steelblue")
plt.scatter(b["str"], b["expn"], color="black", label="Estimated coefficients")
plt.axhline(0, color="gray")
plt.axvline(0, color="gray")
plt.xlabel(r"$\beta_1$")
plt.ylabel(r"$\beta_2$")
plt.legend()
plt.show()

# %% [markdown]
# ## Analysis of the test score data set

# %%
fig, axs = plt.subplots(2, 2, figsize=(8, 6))
for ax, (col, title) in zip(axs.flatten(), [("el_pct", "Percentage of english language learners"),
                                            ("meal_pct", "Percentage qualifying for reduced price lunch"),
                                            ("calw_pct", "Percentage qualifying for income assistance")]):
    ax.scatter(data[col], data.testscr, color="steelblue", s=10)
    ax.set(title=title, xlabel="Percent", ylabel="Test Scores")
axs[1, 1].axis("off")
plt.tight_layout()
plt.show()

# %%
# Stata: regress testscr <rhs>, vce(robust)  (Table 14.3)
specs = ["str", "str + el_pct", "str + el_pct + meal_pct", "str + el_pct + calw_pct",
         "str + el_pct + meal_pct + calw_pct"]
models, sers = [], {}
for k, rhs in enumerate(specs, start=1):
    m = sp.regress(f"testscr ~ {rhs}", data=data, robust="hc1")
    globals()[f"sec17_5_m{k}"] = m
    models.append(m)
    sers[f"ser{k}"] = np.sqrt((np.asarray(m.residuals()) ** 2).sum() / m.df_resid)
sec17_5_ser = scalars(**sers)
print(sp.regtable(*models, model_labels=[f"Model {k}" for k in range(1, 6)]))
print(pd.Series(sers).round(3))
