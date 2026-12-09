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
# # Chapter 7 — Moving beyond linearity (lab 7.8)
#
# ISLP, lab of Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# Every fit is `sp.regress` or `sp.logit`. The polynomials and splines are
# terms of the formula: `poly()` for orthogonal polynomials and `ns()` for
# natural cubic splines (both StatsPAI 1.48.0, R's `poly()` and `ns()`),
# `bs()` for B-splines.
#
# Original code for this chapter:
# [`Ch07-nonlin-lab.ipynb`](original/Ch07-nonlin-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
import statsmodels.api as sm
from isl_data import data
from islfit import scalars, vector

Wage = data("Wage")
y, age = Wage.wage, Wage.age


def fit_on(cols: pd.DataFrame, intercept=True, outcome=y):
    df = cols.assign(_y=outcome.to_numpy())
    return sp.regress("_y ~ " + " + ".join(cols.columns) + ("" if intercept else " - 1"), data=df)


def rss(res):
    return float((res.residuals() ** 2).sum())


# %% [markdown]
# ## 7.8.1 Polynomial regression and step functions
#
# `wage` on `poly(age, 4)` (orthogonal polynomials). Stata: the same
# columns from `isl_poly()` in Mata, `regress`.

# %%
sec7_8_1_poly4 = sp.regress("wage ~ poly(age, 4)", data=Wage)
print(sec7_8_1_poly4.summary())

# %% [markdown]
# `anova_lm` of the polynomials of degree 1 to 5: each F compares a model
# with the next one, with the residual variance of the largest model.
# Stata: the residual sums of squares of the five `regress` runs.

# %%
def anova_F(fits):
    big = fits[-1]
    s2 = rss(big) / big.df_resid
    return [(rss(a) - rss(b)) / (a.df_resid - b.df_resid) / s2 for a, b in zip(fits[:-1], fits[1:])]


fits = [sp.regress(f"wage ~ poly(age, {d})", data=Wage) for d in range(1, 6)]
sec7_8_1_anova = vector("F", anova_F(fits))
print(sec7_8_1_anova.params)

fits = [sp.regress(f"wage ~ C(education) + poly(age, {d})", data=Wage) for d in range(1, 4)]
sec7_8_1_anova_educ = vector("F", anova_F(fits))
print(sec7_8_1_anova_educ.params)

# %% [markdown]
# Logistic regression of `wage > 250` on `poly(age, 4)`. Stata: `logit`.

# %%
sec7_8_1_logit = sp.logit("high ~ poly(age, 4)", data=Wage.assign(high=(y > 250).astype(float)))
print(sec7_8_1_logit.summary())

# %% [markdown]
# Step function: `pd.cut(age, 4)`, four equal-width bins, one dummy each
# and no intercept (the bin means). Stata: the same cut points, `regress
# ibn.bin, noconstant`.

# %%
cut_age = pd.cut(age, 4)
print(cut_age.cat.categories)
C4 = pd.get_dummies(cut_age, dtype=float)
C4.columns = [f"bin{j + 1}" for j in range(4)]
sec7_8_1_cut = fit_on(C4, intercept=False)
print(sec7_8_1_cut.params)

# %% [markdown]
# ## 7.8.2 Splines
#
# Cubic B-splines with knots at 25, 40 and 60 (`bs('age',
# internal_knots=[25,40,60])`, six columns), as the formula term
# `bs(age, knots=(25, 40, 60))`. Stata: the same basis from the Cox–de Boor
# recursion in Mata (`isl_bspline()`).

# %%
sec7_8_2_bs = sp.regress("wage ~ bs(age, knots=(25, 40, 60), degree=3)", data=Wage)
print(sec7_8_2_bs.params)

# %% [markdown]
# Degree-0 B-splines with `df=3`: knots at the quartiles of `age` (33.75, 42,
# 51); a step function whose steps start at the knots.

# %%
q = sp.sample_quantile(age, [0.25, 0.5, 0.75], type=7)
sec7_8_2_bs0 = sp.regress("wage ~ bs(age, df=3, degree=0)", data=Wage)
print(q, sec7_8_2_bs0.params, sep="\n")

# %% [markdown]
# Natural cubic spline with `df=5`, the formula term `ns(age, df=5)`:
# interior knots at the 20/40/60/80% quantiles of `age`, boundary knots at
# its range, and R's basis, so the coefficients are the lab's. Stata's
# `mkspline ..., cubic` spans the same space with another basis (restricted
# cubic splines with knots at the minimum, the four quantiles and the
# maximum), so the comparison is on what does not depend on the basis: R²,
# and the fitted curve at ages 20, 30, ..., 80.

# %%
print("knots:", sp.sample_quantile(age, [0.2, 0.4, 0.6, 0.8], type=7))
M_ns = sp.regress("wage ~ ns(age, df=5)", data=Wage)
print(M_ns.params)
grid = np.arange(20, 81, 10)
pred = np.asarray(M_ns.predict(data=pd.DataFrame({"age": grid.astype(float)})))
sec7_8_2_ns5 = scalars(r2=M_ns.r2, **{f"fit_age{a}": v for a, v in zip(grid, pred)})
print(sec7_8_2_ns5.params)

# %% [markdown]
# ## 7.8.3 Smoothing splines and GAMs
#
# The lab's GAMs with smoothing penalties come from `pygam`, which is not
# ported (StatsPAI's `sp.gam` uses other smoothers, and Stata has no
# equivalent). The unpenalized GAM fitted by least squares is: `ns(age,
# df=4)`, `ns(year, df=5)` and one dummy per education level, no intercept;
# here the same column space as an intercept, the same two `ns()` terms
# and `C(education)`.
# Compared: R², and the partial effect of `age` the lab plots (the fit
# along 100 ages with the other columns at their means, centred), at its
# two ends and its maximum.

# %%
gam_bh = sp.regress("wage ~ ns(age, df=4) + ns(year, df=5) + C(education)", data=Wage)
age_grid = np.linspace(age.min(), age.max(), 100)
Xg = pd.DataFrame({"age": age_grid, "year": float(Wage.year.mean()), "education": Wage.education.iloc[0]})
partial_age = np.asarray(gam_bh.predict(data=Xg))  # additive: the other terms only shift it
partial_age = partial_age - partial_age.mean()
sec7_8_3_gam_bh = scalars(r2_uncentered=1 - rss(gam_bh) / (y ** 2).sum(), rss=rss(gam_bh),
                          partial_first=partial_age[0], partial_last=partial_age[-1], partial_max=partial_age.max())
print(sec7_8_3_gam_bh.params)

# %% [markdown]
# ## 7.8.4 Local regression
#
# `lowess` from statsmodels with spans 0.2 and 0.5, run as in the lab, not
# compared (statsmodels robustifies the fit with three reweighting passes;
# Stata's `lowess` does not, and it smooths only at the data points).

# %%
for span in (0.2, 0.5):
    fitted = sm.nonparametric.lowess(y, age, frac=span, xvals=age_grid)
    print(span, fitted[[0, 50, 99]].round(3))
