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
# # Chapter 4 — Multiple Regression Analysis: Inference
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 4,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch04.do`](stata/ch04.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the [`wooldridge`](https://pypi.org/project/wooldridge/) package,
# the same files as Stata's `bcuse`. Where the data file already holds a logged
# variable (`lsalary`, `lnox`, ...), we use it, so hypotheses can name it directly.
#
# | Task | Stata | StatsPAI |
# |---|---|---|
# | t statistics, p-values, CIs | `regress` | `sp.regress(...)`, `.tvalues`, `.pvalues`, `.conf_int()` |
# | one linear combination | `lincom jc - univ` | `r.lincom("jc - univ")` |
# | joint (F) test | `test bavg hrunsyr rbisyr` | `sp.test(r, ["bavg = 0", ...])` |
# | side-by-side table | `esttab` | `sp.regtable(r1, r2, ...)` |
#
# Original code for this chapter:
# [`upfie/Python/04/`](original/upfie/Python/04/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import stats

import statspai as sp
import wooldridge as woo
import pandas as pd


def textbook_data(name):
    """Read the textbook's own data file, the one Stata's `bcuse` loads.

    A few files in the `wooldridge` package differ slightly from it (401k,
    jtrain, mlb1, rdchem, vote1, ...), so those are read from the source.
    """
    url = f"http://fmwww.bc.edu/ec-p/data/wooldridge/{name}.dta"
    df = pd.read_stata(url, convert_categoricals=False)
    return df.astype({c: "float64" for c in df.columns if df[c].dtype == "float32"})


# %% [markdown]
# ## Example 4.1 — Hourly wage equation
#
# Stata: `regress lwage educ exper tenure`

# %%
wage1 = woo.data("wage1")
ex4_1 = sp.regress("lwage ~ educ + exper + tenure", data=wage1)
print(ex4_1.summary())

# %% [markdown]
# Is the return to experience positive, against $H_0: \beta_{exper} = 0$?
# The one-sided 5% critical value with 522 degrees of freedom is about 1.648.

# %%
ex4_1_t_exper = ex4_1.tvalues["exper"]
df_r = ex4_1.nobs - 4
p_one_sided = stats.t.sf(ex4_1_t_exper, df_r)
print(f"t = {ex4_1_t_exper:.3f}, critical value = {stats.t.ppf(0.95, df_r):.3f}, "
      f"one-sided p = {p_one_sided:.4f}")

# %% [markdown]
# ## Example 4.2 — Student performance and school size
#
# Stata: `regress math10 totcomp staff enroll`, then the level-log version
# `regress math10 ltotcomp lstaff lenroll`

# %%
meap93 = textbook_data("meap93")
ex4_2a = sp.regress("math10 ~ totcomp + staff + enroll", data=meap93)
ex4_2b = sp.regress("math10 ~ ltotcomp + lstaff + lenroll", data=meap93)
print(sp.regtable(ex4_2a, ex4_2b, model_labels=["levels", "logs"]))

# %% [markdown]
# Against the one-sided alternative $H_1: \beta_{enroll} < 0$ (bigger schools do
# worse), the level model gives $t = -0.92$, far from the 5% critical value
# $-1.65$. In the log model the $t$ on `lenroll` is $-1.83$, significant at 5%
# one-sided: a 10 percent larger enrollment lowers the pass rate by about
# $0.13$ percentage points.

# %%
for name, r in [("levels", ex4_2a), ("logs", ex4_2b)]:
    term = "enroll" if name == "levels" else "lenroll"
    t = r.tvalues[term]
    print(f"{name:6s}: t({term}) = {t:.3f}, one-sided p = {stats.t.cdf(t, r.nobs - 4):.4f}")

# %% [markdown]
# ## Example 4.3 — Determinants of college GPA
#
# Stata: `regress colGPA hsGPA ACT skipped`

# %%
gpa1 = woo.data("gpa1")
ex4_3 = sp.regress("colGPA ~ hsGPA + ACT + skipped", data=gpa1)
print(ex4_3.summary())

# %% [markdown]
# Each lecture skipped per week lowers predicted college GPA by about 0.083
# points, with $t \approx -3.2$.
#
# ## Example 4.4 — Campus crime and enrollment
#
# Is the elasticity of crime with respect to enrollment one? $H_0:
# \beta_{lenroll} = 1$ against $H_1: \beta_{lenroll} > 1$.
#
# Stata: `regress lcrime lenroll`, then `test lenroll = 1`

# %%
campus = woo.data("campus")
ex4_4 = sp.regress("lcrime ~ lenroll", data=campus)
print(ex4_4.summary())
ex4_4_test = sp.test(ex4_4, "lenroll = 1")
t = (ex4_4.params["lenroll"] - 1) / ex4_4.std_errors["lenroll"]
print(f"F = {ex4_4_test['statistic']:.3f} (= t^2), t = {t:.3f}, "
      f"one-sided p = {stats.t.sf(t, ex4_4.nobs - 2):.4f}")

# %% [markdown]
# The estimate 1.27 is significantly larger than one at the 5% level: crime
# rises faster than enrollment.
#
# ## Example 4.5 — Housing prices and air pollution
#
# $H_0: \beta_{lnox} = -1$ (a unit elasticity of price with respect to pollution).
#
# Stata: `gen ldist = ln(dist)`, `regress lprice lnox ldist rooms stratio`, then
# `test lnox = -1`

# %%
hprice2 = woo.data("hprice2")
ex4_5 = sp.regress("lprice ~ lnox + np.log(dist) + rooms + stratio", data=hprice2)
print(ex4_5.summary())
ex4_5_test = sp.test(ex4_5, "lnox = -1")
print(f"t = {(ex4_5.params['lnox'] + 1) / ex4_5.std_errors['lnox']:.3f}, "
      f"p = {ex4_5_test['pvalue']:.3f}")

# %% [markdown]
# With $t \approx 0.40$ we cannot reject an elasticity of $-1$.
#
# ## Example 4.6 — Participation rates in 401(k) plans
#
# Stata: `regress prate mrate age totemp`

# %%
k401 = textbook_data("401k")
ex4_6 = sp.regress("prate ~ mrate + age + totemp", data=k401)
print(ex4_6.summary())

# %% [markdown]
# Firm size is statistically significant ($t \approx -3.5$) but small in
# practice: 10,000 more employees lower the participation rate by about
# 1.3 percentage points.
#
# ## Example 4.7 — Effect of job training on firm scrap rates
#
# Non-union firms in 1987 only.
#
# Stata: `regress lscrap hrsemp lsales lemploy if year == 1987 & union == 0`

# %%
jtrain = textbook_data("jtrain")
jtrain87 = jtrain[(jtrain["year"] == 1987) & (jtrain["union"] == 0)]
ex4_7 = sp.regress("lscrap ~ hrsemp + lsales + lemploy", data=jtrain87)
print(ex4_7.summary())
t = ex4_7.tvalues["hrsemp"]
print(f"t(hrsemp) = {t:.3f}, one-sided p (H1: beta < 0) = {stats.t.cdf(t, ex4_7.nobs - 4):.4f}")

# %% [markdown]
# Only 29 firms have complete data. The training effect is negative, but its
# one-sided p-value is about 0.11: not quite significant at the 10% level.
#
# ## Example 4.8 — Model of R&D expenditures
#
# Stata: `regress lrd lsales profmarg`

# %%
rdchem = textbook_data("rdchem")
ex4_8 = sp.regress("lrd ~ lsales + profmarg", data=rdchem)
print(ex4_8.summary())
ci = ex4_8.conf_int()
ex4_8_ci_lo = ci.loc["lsales"].iloc[0]
ex4_8_ci_hi = ci.loc["lsales"].iloc[1]
print(f"95% CI for the sales elasticity: [{ex4_8_ci_lo:.3f}, {ex4_8_ci_hi:.3f}]")

# %% [markdown]
# The interval for the sales elasticity excludes zero but contains one, so R&D
# spending may be proportional to sales. The 95% interval for `profmarg`
# contains zero.
#
# ## Section 4.4 — Testing one linear combination: junior college vs university
#
# Is a year at a two-year college worth as much as a year at a university?
# $H_0: \beta_{jc} = \beta_{univ}$.
#
# Stata: `regress lwage jc univ exper`, then `lincom jc - univ`

# %%
twoyear = woo.data("twoyear")
sec4_4_twoyear = sp.regress("lwage ~ jc + univ + exper", data=twoyear)
print(sec4_4_twoyear.summary())
sec4_4_lincom = sec4_4_twoyear.lincom("jc - univ")
sec4_4_lincom_est = sec4_4_lincom["estimate"]
print(f"jc - univ = {sec4_4_lincom_est:.5f}, se = {sec4_4_lincom['se']:.5f}, "
      f"t = {sec4_4_lincom['statistic']:.3f}, p = {sec4_4_lincom['pvalue']:.3f}")

# %% [markdown]
# The same test by reparameterising: with `totcoll = jc + univ`, the
# coefficient on `jc` becomes $\theta = \beta_{jc} - \beta_{univ}$ and its
# standard error is read off directly.
#
# Stata: `regress lwage jc totcoll exper`

# %%
sec4_4_totcoll = sp.regress("lwage ~ jc + totcoll + exper", data=twoyear)
print(f"theta = {sec4_4_totcoll.params['jc']:.5f}, se = {sec4_4_totcoll.std_errors['jc']:.5f}")

# %% [markdown]
# The difference is about one percentage point in favour of universities,
# with $t \approx -1.47$: not significant against a two-sided alternative.
#
# ## Section 4.5 — Exclusion restrictions: major league baseball salaries
#
# Do batting average, home runs and runs batted in matter once years in the
# league and games per year are held fixed?
#
# Stata: `regress lsalary years gamesyr bavg hrunsyr rbisyr`, then
# `test bavg hrunsyr rbisyr`

# %%
mlb1 = textbook_data("mlb1")
sec4_5_ur = sp.regress("lsalary ~ years + gamesyr + bavg + hrunsyr + rbisyr", data=mlb1)
print(sec4_5_ur.summary())
sec4_5_f = sp.test(sec4_5_ur, ["bavg = 0", "hrunsyr = 0", "rbisyr = 0"])
print(f"F(3, {sec4_5_f['df'][1]}) = {sec4_5_f['statistic']:.3f}, p = {sec4_5_f['pvalue']:.2e}")

# %% [markdown]
# None of the three is individually significant, but jointly they are: they
# are highly collinear (`hrunsyr` and `rbisyr` especially).
#
# The F statistic from the sums of squared residuals, or equivalently from the
# R-squareds, of the restricted and unrestricted models:
# $F = \frac{(R^2_{ur} - R^2_r)/q}{(1 - R^2_{ur})/(n - k - 1)}$.
#
# Stata: `regress lsalary years gamesyr`

# %%
sec4_5_r = sp.regress("lsalary ~ years + gamesyr", data=mlb1)
q, df_ur = 3, sec4_5_ur.nobs - 6
sec4_5_f_r2 = ((sec4_5_ur.r2 - sec4_5_r.r2) / q) / ((1 - sec4_5_ur.r2) / df_ur)
print(f"R-squared form: F = {sec4_5_f_r2:.3f}")

# %% [markdown]
# The overall F statistic tests that all slopes are zero (Stata: `e(F)`):

# %%
sec4_5_overall_f = sec4_5_ur.diagnostics["F-statistic"]
print(f"overall F = {sec4_5_overall_f:.2f}")

# %% [markdown]
# ## Example 4.9 — Parents' education in a birth weight equation
#
# `motheduc` and `fatheduc` are missing for some births, so the restricted model
# must be estimated on the unrestricted model's sample for the R-squared form
# of the F test to be valid.
#
# Stata: `regress bwght cigs parity faminc motheduc fatheduc`, then
# `test motheduc fatheduc`, and `regress bwght cigs parity faminc if e(sample)`

# %%
bwght = woo.data("bwght")
ex4_9 = sp.regress("bwght ~ cigs + parity + faminc + motheduc + fatheduc", data=bwght)
ex4_9_f = sp.test(ex4_9, ["motheduc = 0", "fatheduc = 0"])
bw_sample = bwght.dropna(subset=["motheduc", "fatheduc"])
ex4_9_r = sp.regress("bwght ~ cigs + parity + faminc", data=bw_sample)
print(sp.regtable(ex4_9, ex4_9_r, model_labels=["unrestricted", "restricted"]))
print(f"F(2, {ex4_9_f['df'][1]}) = {ex4_9_f['statistic']:.3f}, p = {ex4_9_f['pvalue']:.3f}")

# %% [markdown]
# With $F = 1.44$ ($p = 0.24$), parents' education is jointly insignificant.
#
# ## Example 4.10 — Salary–pension tradeoff for teachers
#
# `bensal` is the benefits-to-salary ratio $b/s$. If teachers trade salary
# for pension dollar for dollar, its coefficient is $-1$.
#
# Stata: `regress lsalary bensal`, `regress lsalary bensal lenroll lstaff`,
# `regress lsalary bensal lenroll lstaff droprate gradrate`, then `test bensal = -1`

# %%
ex4_10a = sp.regress("lsalary ~ bensal", data=meap93)
ex4_10b = sp.regress("lsalary ~ bensal + lenroll + lstaff", data=meap93)
ex4_10c = sp.regress("lsalary ~ bensal + lenroll + lstaff + droprate + gradrate", data=meap93)
print(sp.regtable(ex4_10a, ex4_10b, ex4_10c, dep_var_labels=["log(salary)"] * 3))
ex4_10_test = sp.test(ex4_10c, "bensal = -1")
print(f"H0: b/s = -1 in column (3): F = {ex4_10_test['statistic']:.3f}, p = {ex4_10_test['pvalue']:.3f}")

# %% [markdown]
# The coefficient on $b/s$ shrinks toward zero once school size is controlled
# for (from $-0.83$ to $-0.59$), and the dollar-for-dollar tradeoff $-1$ is
# rejected at the 5% level in the full model ($t \approx 2.5$).
#
# ## Section 4.5 — General linear restrictions: are assessments rational?
#
# If the assessed value is a rational valuation, $\beta_{lassess} = 1$ and
# lot size, square footage and bedrooms add nothing.
#
# Stata: `regress lprice lassess llotsize lsqrft bdrms`, then
# `test (lassess = 1) (llotsize = 0) (lsqrft = 0) (bdrms = 0)`

# %%
hprice1 = woo.data("hprice1")
sec4_5_hprice = sp.regress("lprice ~ lassess + llotsize + lsqrft + bdrms", data=hprice1)
sec4_5_hprice_f = sp.test(sec4_5_hprice, ["lassess = 1", "llotsize = 0", "lsqrft = 0", "bdrms = 0"])
print(sec4_5_hprice.summary())
print(f"F(4, {sec4_5_hprice_f['df'][1]}) = {sec4_5_hprice_f['statistic']:.3f}, "
      f"p = {sec4_5_hprice_f['pvalue']:.3f}")

# %% [markdown]
# With $F = 0.67$ we cannot reject that the assessments are rational.
