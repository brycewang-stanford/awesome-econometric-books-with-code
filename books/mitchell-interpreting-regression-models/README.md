# Mitchell, *Interpreting and Visualizing Regression Models Using Stata* (2nd edition) — in StatsPAI

<img src="cover.jpg" alt="Cover of Interpreting and Visualizing Regression Models Using Stata" width="180" align="right">

Michael N. Mitchell, *Interpreting and Visualizing Regression Models Using
Stata*, 2nd edition (Stata Press, 2021). The book explains regression
coefficients with `margins`, `contrast`, `pwcompare` and `marginsplot`:
linear, polynomial and piecewise terms, interactions of every kind,
multilevel and longitudinal models, nonlinear models and survey data. Here
it is worked through with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI), chapter by
chapter, and every coefficient, margin, contrast and standard error is
checked against Stata 18.

**Parity with Stata: 225 of 231 results identical, 3 within 1e-2, 3
differ. Four are in the random-slope models of Chapter 15, where the
likelihood is nearly flat in a school-level variance (in one of them Stata
stops below the maximum); two are in the survey chapter: a StatsPAI
problem with `margins` after a survey logit, and the N reported for a
subpopulation.** Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python ivrm_data.py                # downloads 22 of the book's data sets and NHANES II once
python ch07_categorical.py         # or open notebooks/ch07_categorical.ipynb
```

**Where the examples come from.** Stata Press publishes the book's data
(`net get ivrm2`) but not its do-files. The `ivrm2` package holds only the
data and the `showcoding` command, kept unchanged in
[`original/`](original/). So the examples are rebuilt from the book's
table of contents. Each chapter fits the models its sections describe on
the book's own data sets and asks the questions those sections ask:
predicted values at chosen points, slopes, simple effects, contrasts,
interaction contrasts and tests. The model specifications are ours (for
example, which covariates the GSS income regressions adjust for, and the
knot at day 30 in Chapter 16), so the numbers will not match the book's
pages. They match Stata, which runs the same specifications in
[`stata/`](stata/).

**Where the data come from.** [`ivrm_data.py`](ivrm_data.py) downloads the
data sets from <https://www.stata-press.com/data/ivrm2/>, and NHANES II
(`webuse nhanes2`, Chapter 19) from the Stata 18 manual data. It checks the
SHA-256 of each file and caches them in `~/.cache/ivrm2` (or
`$IVRM2_CACHE`). Stata's byte and int columns are widened to int64. The
reference runs read the same cache.

**`margins` in Python.** [`ivrmfit.py`](ivrmfit.py) puts the StatsPAI
results in the order of the Stata exports. Most rows are plain StatsPAI
calls:

| Stata | StatsPAI |
|---|---|
| `margins, at(x=(...) z=(...))` | `sp.margins_at(fit, data=df, at={"x": [...], "z": [...]})` |
| `margins, dydx(x) at(z=(...))` | `sp.margins(fit, data=df, variables=["x"], at={"z": v})`, one call per point: `at=` takes one value per variable |
| `contrast r.A`, `ar.A`, `gw.A` | `sp.contrast(fit, data=df, variable="A", method="r" / "ar" / "gw")` |
| `contrast r.A@B` | `sp.contrast(..., subset=df.B == b)` for each `b` |
| `contrast g.A`, `a.`, `h.`, `j.`, `p.`, `q.`, `{A w1 w2 ...}` | `sp.lincom` with the operator's weights (`lcw`); `sp.contrast` has no such methods |
| `contrast r.A#r.B`, `lincom` | `sp.lincom` |
| `pwcompare A, mcompare(bonferroni)` | `sp.pwcompare(fit, data=df, variable="A", adjust="bonferroni")` |
| `testparm` | `sp.test(fit, ["a = 0", ...])` |
| `nlcom -_b[x]/(2*_b[c.x#c.x])` | `sp.nlcom(fit, "-_b[x]/(2*_b[I(x ** 2)])")` |
| `anova y A##B` | no `sp.anova`: the model in sum coding, `C(A, Sum) * C(B, Sum)`, and `sp.test` of each term |
| `mkspline`, `fp`, `nl` | spline columns built by hand; the 44 fractional polynomials and the knot grid are loops over `sp.regress`; the knot as a parameter is `sp.nls` |
| `mixed y x \|\| g: z, cov(un)` | `sp.mixed(df, "y", ["x"], "g", x_random=["z"], method="ml")` |
| `mixed y x \|\| g:, noconstant residuals(un, t(t))` | `sp.mixed(..., noconstant=True, residuals="unstructured", residuals_time="t")` |
| `xtreg y x, re` | `sp.panel(df, "y ~ x", entity="g", time="t", method="re")` |
| `svy: regress`, `svy: logit` | `sp.svyglm(formula, sp.svydesign(...), family=...)` |
| `margins` after `svy:` | `sp.margins` / `sp.margins_at` on the `sp.svyglm` result (linear models; see below for logit) |

Stata orders a grid `at(a=(...) b=(...))` by the order in which the
variables enter the model, not the order written inside `at()`, so some
`margins_at` dictionaries list the variables in model order.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Continuous predictors: linear](ch02_continuous_linear.py) | [ipynb](notebooks/ch02_continuous_linear.ipynb) | [do](stata/ch02.do) | 11/11 ✅ |
| 3 | [Continuous predictors: polynomials](ch03_continuous_polynomials.py) | [ipynb](notebooks/ch03_continuous_polynomials.ipynb) | [do](stata/ch03.do) | 10/10 ✅ |
| 4 | [Continuous predictors: piecewise models](ch04_continuous_piecewise.py) | [ipynb](notebooks/ch04_continuous_piecewise.ipynb) | [do](stata/ch04.do) | 12/12 ✅ |
| 5 | [Continuous by continuous interactions](ch05_continuous_by_continuous.py) | [ipynb](notebooks/ch05_continuous_by_continuous.ipynb) | [do](stata/ch05.do) | 9/9 ✅ |
| 6 | [Continuous by continuous by continuous interactions](ch06_continuous_three_way.py) | [ipynb](notebooks/ch06_continuous_three_way.ipynb) | [do](stata/ch06.do) | 5/5 ✅ |
| 7 | [Categorical predictors](ch07_categorical.py) | [ipynb](notebooks/ch07_categorical.ipynb) | [do](stata/ch07.do) | 20/20 ✅ |
| 8 | [Categorical by categorical interactions](ch08_categorical_by_categorical.py) | [ipynb](notebooks/ch08_categorical_by_categorical.ipynb) | [do](stata/ch08.do) | 21/21 ✅ |
| 9 | [Categorical by categorical by categorical interactions](ch09_categorical_three_way.py) | [ipynb](notebooks/ch09_categorical_three_way.ipynb) | [do](stata/ch09.do) | 16/16 ✅ |
| 10 | [Linear by categorical interactions](ch10_linear_by_categorical.py) | [ipynb](notebooks/ch10_linear_by_categorical.ipynb) | [do](stata/ch10.do) | 9/9 ✅ |
| 11 | [Polynomial by categorical interactions](ch11_polynomial_by_categorical.py) | [ipynb](notebooks/ch11_polynomial_by_categorical.ipynb) | [do](stata/ch11.do) | 7/7 ✅ |
| 12 | [Piecewise by categorical interactions](ch12_piecewise_by_categorical.py) | [ipynb](notebooks/ch12_piecewise_by_categorical.ipynb) | [do](stata/ch12.do) | 7/7 ✅ |
| 13 | [Continuous by continuous by categorical interactions](ch13_continuous_by_continuous_by_categorical.py) | [ipynb](notebooks/ch13_continuous_by_continuous_by_categorical.ipynb) | [do](stata/ch13.do) | 5/5 ✅ |
| 14 | [Continuous by categorical by categorical interactions](ch14_continuous_by_categorical_by_categorical.py) | [ipynb](notebooks/ch14_continuous_by_categorical_by_categorical.ipynb) | [do](stata/ch14.do) | 4/4 ✅ |
| 15 | [Multilevel models](ch15_multilevel.py) | [ipynb](notebooks/ch15_multilevel.ipynb) | [do](stata/ch15.do) | 19 ✅ · 3 ⚠️ · 1 ❌ |
| 16 | [Time as a continuous predictor](ch16_time_continuous.py) | [ipynb](notebooks/ch16_time_continuous.ipynb) | [do](stata/ch16.do) | 21/21 ✅ |
| 17 | [Time as a categorical predictor](ch17_time_categorical.py) | [ipynb](notebooks/ch17_time_categorical.ipynb) | [do](stata/ch17.do) | 24/24 ✅ |
| 18 | [Nonlinear models](ch18_nonlinear.py) | [ipynb](notebooks/ch18_nonlinear.ipynb) | [do](stata/ch18.do) | 21/21 ✅ |
| 19 | [Complex survey data](ch19_survey.py) | [ipynb](notebooks/ch19_survey.ipynb) | [do](stata/ch19.do) | 4 ✅ · 2 ❌ |

Chapter 1 has no code. The appendices on `margins`, `marginsplot`, factor
variables and customizing output have no new models. The graphs
(`marginsplot`) are not redrawn: each chapter compares the numbers behind
them.

What is not reproduced, and how some results are reached:

- **Margins after `mixed` and `xtreg`.** The slopes and contrasts come from
  the same random-intercept model fitted by GLS (`xtreg, re`), with
  `sp.lincom` and `sp.test`, in the do-files as here. Since StatsPAI 1.48.0
  `sp.lincom`, `sp.test` and `sp.margins` also accept `sp.mixed` and
  `sp.panel` results. The joint tests after `mixed` use the result's
  `wald_test`.
- **`nl`** for an unknown knot (Chapter 4): `sp.nls`. Education is in whole
  years, so the sum of squares has a local minimum between each pair of them;
  both programs start at 8.5, 9.5, ..., 17.5 and keep the smallest (knot
  13.519).

What the differences are:

- `sec15_3_mixed_vc` (❌), `sec15_3_mixed_test` (⚠️): the school-level
  intercept variance is barely identified (Stata 4.92, s.e. 74). Stata's
  `mixed` stops below the maximum, at log likelihood −18136.293746 after a
  non-concave step; StatsPAI 1.48.0 reaches −18136.293664 on the boundary
  where the intercept and slope are perfectly correlated, with an intercept
  variance of 3.91 and no standard errors there. The coefficients agree to
  1e-4 (`sec15_3_mixed`, ✅).
- `sec15_2_slope_vc`, `sec15_5_mixed_vc` (⚠️): both programs reach the
  same log likelihood (to 1e-9), but the likelihood is flat in the
  intercept variance, so the variances differ by 0.01–0.1%.
- `sec19_3_slopes` (❌): **StatsPAI problem.** `sp.margins` after
  `sp.svyglm(family="binomial")` returns the slope of the linear index (the
  logit coefficient, 0.0370) instead of the slope of the probability
  (Stata 0.00839), without a warning. The survey logit itself agrees
  (`sec19_3_svylogit`, ✅).
- `sec19_2_subpop` (❌): the coefficients and standard errors agree, but
  `sp.svyglm(subpop=)` reports N = 5,436 (the subpopulation) where Stata's
  `e(N)` is the 10,351 rows of the design.

The book's random-slope models of Chapter 16 and the random-intercept
models of Chapters 15–17 match Stata's `mixed` to 1e-6.
