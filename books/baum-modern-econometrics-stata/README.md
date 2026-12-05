# Baum, *An Introduction to Modern Econometrics Using Stata* (2nd edition) — in StatsPAI

<img src="cover.jpg" alt="Cover of An Introduction to Modern Econometrics Using Stata" width="180" align="right">

Christopher F. Baum, *An Introduction to Modern Econometrics Using Stata*,
2nd edition (Stata Press). The author's do-files, chapter by chapter, are
re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and
checked against Stata 18, one number at a time.

**Parity with Stata: 357 of 366 results identical, 2 within 1e-2, 7 differ (each one explained; 3 of them are StatsPAI bugs, 1 a bug in the user-written `ivhettest`).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-baum-modern-econometrics-stata-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-baum-modern-econometrics-stata-done.md).

## Run it

```bash
pip install statspai jupytext
python bm_data.py                         # downloads the book's data and Stata's example data once
python ch08_instrumental_variables.py     # or open notebooks/ch08_instrumental_variables.ipynb
```

**Where the data come from.** Stata Press publishes the book's data sets
and do-files at <https://www.stata-press.com/data/imeus2/>. The do-files
also read some of Stata's own example data sets (`webuse nlswork`,
`grunfeld`, `401k`, ...), which come from
<https://www.stata-press.com/data/r18/>. [`bm_data.py`](bm_data.py)
downloads both once into `~/.cache/imeus2` (or `$IMEUS2_CACHE`). The
reference runs in [`stata/`](stata/) read the same cache. The author's
do-files are kept unchanged in [`original/`](original/).

**Stata 18, not 19.** The book is written for Stata 19. Its few Stata 19
commands are run in their Stata 18 form in the reference do-files:
`xtreg, cre` as the Mundlak regression, `xtreg, fe absorb()` with the
dummies, `regress, vce(hac bartlett 5)` as `newey, lag(5)`, `cfregress` as
its two OLS steps. `vce(hc3 clustvar)` has no Stata 18 counterpart and is
shown but not compared.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Working with economic and financial data](ch02_data_management.py) | [ipynb](notebooks/ch02_data_management.ipynb) | [do](stata/ch02.do) | 35/35 ✅ |
| 3 | [Organizing and handling economic data](ch03_organizing_data.py) | [ipynb](notebooks/ch03_organizing_data.ipynb) | [do](stata/ch03.do) | 31 ✅ · 1 ❌ |
| 4 | [Linear regression](ch04_linear_regression.py) | [ipynb](notebooks/ch04_linear_regression.ipynb) | [do](stata/ch04.do) | 43/43 ✅ |
| 5 | [Specifying the functional form](ch05_functional_form.py) | [ipynb](notebooks/ch05_functional_form.ipynb) | [do](stata/ch05.do) | 16/16 ✅ |
| 6 | [Regression with non-i.i.d. errors](ch06_non_iid_errors.py) | [ipynb](notebooks/ch06_non_iid_errors.ipynb) | [do](stata/ch06.do) | 29/29 ✅ |
| 7 | [Regression with indicator variables](ch07_indicator_variables.py) | [ipynb](notebooks/ch07_indicator_variables.ipynb) | [do](stata/ch07.do) | 48 ✅ · 1 ⚠️ · 1 ❌ |
| 8 | [Instrumental-variables estimators](ch08_instrumental_variables.py) | [ipynb](notebooks/ch08_instrumental_variables.ipynb) | [do](stata/ch08.do) | 38 ✅ · 1 ❌ |
| 9 | [Panel-data models](ch09_panel_data.py) | [ipynb](notebooks/ch09_panel_data.ipynb) | [do](stata/ch09.do) | 32 ✅ · 2 ❌ |
| 10 | [Models of discrete and limited dependent variables](ch10_limited_dependent.py) | [ipynb](notebooks/ch10_limited_dependent.ipynb) | [do](stata/ch10.do) | 57 ✅ · 1 ⚠️ · 2 ❌ |
| A | [Getting data into Stata](ch11_appendix_a_reading_data.py) | [ipynb](notebooks/ch11_appendix_a_reading_data.ipynb) | [do](stata/ch11.do) | 8/8 ✅ |
| B | [The basics of Stata programming](ch12_appendix_b_programming.py) | [ipynb](notebooks/ch12_appendix_b_programming.ipynb) | [do](stata/ch12.do) | 20/20 ✅ |

The appendices are numbered 11 (A) and 12 (B) because the parity tool
needs a number. Chapter 1 has no code; `election2024.do` (building the
election data from `cpr2024.xlsx`) is at the end of Chapter 10.

What the differences are:

- `ex3_2b`: `bysort family_id` without a stable sort leaves the order of the
  two parents of a family arbitrary, so Stata and pandas keep different
  parents.
- `ex7_32` (and its fitted values `ex7_32_hat`, ⚠️): **StatsPAI bug** —
  `sp.regress` keeps all seven B-spline columns, which sum to one, and
  returns coefficients near 4e11. `ex7_32_six` fits the six identified
  columns and matches.
- `ex8_10`: a bug in `ivhettest` with factor variables (not StatsPAI);
  `ex8_10_dummies` runs the same test with explicit dummies and matches.
- `ex9_4`: `xtreg, be` coefficients match; StatsPAI reports `nobs` = 48
  panel means, Stata 336 observations.
- `ex9_10_td`: **StatsPAI bug** — system GMM with `time_dummies=True` leaves
  out the 1983 dummy. `ex9_10` passes the dummies by hand and matches.
- `ex10_28_inflate` (and `ex10_28_alpha`, ⚠️): the inflation coefficient of
  `phylim` is not identified (it predicts the outcome perfectly), so both
  programs stop at an arbitrary large negative number.
- `ex10_34_ll`: **StatsPAI bug** — `sp.tobit` reports a log likelihood of
  −30282.9; at its own (correct) estimates the tobit log likelihood is
  −3349.97, Stata's.

Not compared: graphs (`marginsplot`, `xtline`, `tsline`, `histogram`,
`scatter`; the scripts draw them with matplotlib), `list`, `describe`,
`notes`, label commands and the `collect` table styling, and the
Cumby–Huizinga test (`actest`) and the redundancy test (`ivreg2,
redundant()`), which StatsPAI does not have.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `margins, eyex(x)` / `eydx()` / `dyex()` | `bmfit.avg_elasticity` | `sp.margins` has no elasticities; delta method with numerical derivatives |
| `margins, ... vce(unconditional)` | `bm_margins.unconditional` | `sp.margins` gives the delta-method SEs only; the unconditional ones are linearised from the model's log likelihood |
| `ivreg2 ..., bw(#)` (HAC), Hansen J after robust 2SLS, `orthog()` (C statistic) | [`bm_iv.py`](bm_iv.py) | `sp.iv` has no kernel weights, reports no J after robust 2SLS and has no C statistic |
| `ivhettest` (Pagan–Hall) | `bm_iv.pagan_hall` | no StatsPAI function |
| `ivreg2h` (Lewbel instruments) | pandas + `sp.iv` | the generated instruments are built by hand; for `GenExtInst` the first stage uses the `z()` variables only, as `ivreg2h` does |
| `sureg ..., c(1 2 3)`, `test [eq1]x = [eq2]x` | GLS normal equations in NumPy | `sp.sureg` has no constraints, no cross-equation tests and no joint covariance matrix |
| `sureg` Breusch–Pagan test | by hand from the OLS residuals | `sp.sureg` computes it from the SUR residuals (25.6 instead of 12.06) |
| `xtabond2 ..., iv(i.year)` | `sp.xtabond` with the dummies as `x=` | `time_dummies=True` normalises the year effects differently, and drops a needed dummy in system GMM |
| `xtsum ... state` | `sp.xtsum` without the panel variable | `sp.xtsum` fails when the `id` variable is in the list |
| `xtreg, fe` `sigma_u`, `rho` | by hand | not returned by `sp.panel(method="fe")`, and `fixef()` does not work on it |
| `fracreg probit ... c.x##c.x i.d` + `margins` | `sp.fracreg` for the fit; `sp.glm(family="binomial", link="probit", robust="robust")` for `margins` | `sp.fracreg` takes a list of columns, so `margins` cannot see the square or the factor |
| `glm y ... [fw=w], family(binomial n)` | share with weight `n × w` | `sp.glm` refuses `cbind()` together with `weights=` |
| `regress, vce(cluster a b)` | `sp.twoway_cluster` | `sp.regress(cluster=[a, b])` uses a single small-sample factor |
| `cnsreg`, `nnest`, `levpredict`, `makespline bspline` | substitution, by hand, `scipy` B-splines | no StatsPAI counterpart (`sp.cnsreg` exists but is not listed by `dir(sp)`) |
| `estat sbknown, break()` | `sp.chow_test(break_point=[...], time=)` | identical (Wald χ², df, p) |
| `prais` term `rho` | named `rho_ar1` | the parity tool drops terms called `rho` |
| `generate` (float storage) | `bmfit.f32` | Stata stores new variables as floats unless `double` is asked for |
