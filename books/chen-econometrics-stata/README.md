# 陈强《计量经济学及 Stata 应用》（第 2 版）— in StatsPAI

<img src="cover.jpg" alt="Cover of 计量经济学及 Stata 应用" width="180" align="right">

陈强《计量经济学及Stata应用》, 2nd edition (高等教育出版社). The
author's do-files, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 314 of 326 results identical, 2 within 1e-2, 10 differ (all in Chapter 18's synthetic control, where the two searches for the predictor weights stop at different local optima).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python cq_data.py                         # downloads the author's data once
python cq_sim.py                          # writes the simulated draws (chapters 4, 6, 14)
python ch10_instrumental_variables.py     # or open notebooks/ch10_instrumental_variables.ipynb
```

**Where the data come from.** The author publishes the data sets and
do-files as one RAR archive on the book's site
([数据集与程序下载](http://www.econometrics-stata.com/col.jsp?id=101)).
[`cq_data.py`](cq_data.py) downloads it once into `~/.cache/cq2e-data` (or
`$CQ2E_CACHE`) and unpacks it with `bsdtar`, `7z` or `unar`, whichever is
installed. Chapter 16 also uses `rdrobust_senate.dta` from the rdrobust
package. The do-files in [`stata/`](stata/) read the same cache.

**Simulations.** Stata and NumPy draw different random numbers, so
[`cq_sim.py`](cq_sim.py) makes every draw of the book's simulations once,
with fixed seeds, and both programs read the same CSV files. The book's
sample sizes and numbers of replications are kept.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Getting started with Stata](ch02_stata_basics.py) | [ipynb](notebooks/ch02_stata_basics.ipynb) | [do](stata/ch02.do) | 6/6 ✅ |
| 3 | [Review of probability and statistics](ch03_probability_statistics.py) | [ipynb](notebooks/ch03_probability_statistics.ipynb) | [do](stata/ch03.do) | 8/8 ✅ |
| 4 | [Simple regression](ch04_simple_regression.py) | [ipynb](notebooks/ch04_simple_regression.ipynb) | [do](stata/ch04.do) | 5/5 ✅ |
| 5 | [Multiple regression](ch05_multiple_regression.py) | [ipynb](notebooks/ch05_multiple_regression.ipynb) | [do](stata/ch05.do) | 16/16 ✅ |
| 6 | [Large-sample theory of OLS](ch06_large_sample_ols.py) | [ipynb](notebooks/ch06_large_sample_ols.ipynb) | [do](stata/ch06.do) | 9/9 ✅ |
| 7 | [Heteroskedasticity](ch07_heteroskedasticity.py) | [ipynb](notebooks/ch07_heteroskedasticity.ipynb) | [do](stata/ch07.do) | 10/10 ✅ |
| 8 | [Autocorrelation](ch08_autocorrelation.py) | [ipynb](notebooks/ch08_autocorrelation.ipynb) | [do](stata/ch08.do) | 15/15 ✅ |
| 9 | [Model specification and data problems](ch09_specification.py) | [ipynb](notebooks/ch09_specification.ipynb) | [do](stata/ch09.do) | 42/42 ✅ |
| 10 | [Endogeneity and instrumental variables](ch10_instrumental_variables.py) | [ipynb](notebooks/ch10_instrumental_variables.ipynb) | [do](stata/ch10.do) | 11/11 ✅ |
| 11 | [Binary choice models](ch11_binary_choice.py) | [ipynb](notebooks/ch11_binary_choice.ipynb) | [do](stata/ch11.do) | 22/22 ✅ |
| 12 | [Panel data](ch12_panel_data.py) | [ipynb](notebooks/ch12_panel_data.ipynb) | [do](stata/ch12.do) | 32 ✅ |
| 13 | [Stationary time series](ch13_time_series.py) | [ipynb](notebooks/ch13_time_series.ipynb) | [do](stata/ch13.do) | 38/38 ✅ |
| 14 | [Unit roots and cointegration](ch14_unit_roots_cointegration.py) | [ipynb](notebooks/ch14_unit_roots_cointegration.ipynb) | [do](stata/ch14.do) | 31/31 ✅ |
| 15 | [Matching estimators](ch15_matching.py) | [ipynb](notebooks/ch15_matching.ipynb) | [do](stata/ch15.do) | 26/26 ✅ |
| 16 | [Regression discontinuity design](ch16_regression_discontinuity.py) | [ipynb](notebooks/ch16_regression_discontinuity.ipynb) | [do](stata/ch16.do) | 10/10 ✅ |
| 17 | [Difference in differences](ch17_difference_in_differences.py) | [ipynb](notebooks/ch17_difference_in_differences.ipynb) | [do](stata/ch17.do) | 21/21 ✅ |
| 18 | [Synthetic control method](ch18_synthetic_control.py) | [ipynb](notebooks/ch18_synthetic_control.ipynb) | [do](stata/ch18.do) | 2 ✅ · 1 ⚠️ · 10 ❌ |
| 19 | [Regression control method](ch19_regression_control.py) | [ipynb](notebooks/ch19_regression_control.ipynb) | [do](stata/ch19.do) | 11/11 ✅ |

Not covered: graphs (`twoway`, `rvfplot`, `tsline`, `kdensity`, the
figures of Chapters 16–18 other than the numbers behind them), `describe`,
`list` and calculator lines (`display log(2)`) that produce no estimate.
Chapter 1 has no code.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `logit ... [fweight=freq], r` | `sp.logit(..., weights="freq", weights_as="frequency", robust="robust")` | without `weights_as="frequency"` the weights are not frequency weights |
| `reg ... [fweight=freq], r` | `sp.regress(..., weights="freq", weights_as="frequency")` | |
| `corr [fweight=freq]` | on the data expanded to 2,201 rows | `sp.pwcorr` has no weights |
| `xtserial ..., output` | `sp.xtserial` | the first-difference regression is also `sp.panel(method="fd")`: 1980 is missing, so 1980 and 1981 have no difference |
| `hausman FE RE, constant sigmamore` | `sp.hausman(..., constant=True, sigmamore=True)` | uses the constant of `xtreg, fe`, as Stata |
| `estat ovtest, rhs` | `sp.estat(fit, "ovtest", rhs=True)` | with `expr` and `expr2` both in the model, Stata rescales them so that `expr`² is `expr2`, and tests a different hypothesis |
| `dfuller` critical values | `sp.unitroot` | MacKinnon's response surface rather than Fuller's table; the statistics agree |
| `tebalance summarize` after `teffects nnmatch` | `sp.balance_diagnostics(..., variance_divisor="frequency")` | Stata divides the weighted sums of squares by Σw − 1; the default follows cobalt (Σw − Σw²/Σw) |
| `synth ..., nested` | `sp.synth(..., v_method="nested", v_search="global")` | the loss has many local minima; Stata's search and the default one of `sp.synth` can stop at different ones |
| `ipolate y1 year, gen(y2)` | `sp.ipolate(data, "y1", "year")` | |
| `i.prov#i.year`, `c.prerebel#i.year`, `i.pref#c.year` | `prov^year`, `year[[prerebel]]`, `pref[[year]]` | `sp.feols` formula syntax |
| `gen` (float storage) | `.astype("float32")` where the do-file stores a float | matters for powers and ratios |

## What the differences are

- **Chapter 9, `estat ovtest, rhs`.** With `expr` and `expr2` both in the
  model, the square of `expr` is `expr2` itself. Stata enters the powers
  first, omits `expr2` and tests a model without it (F(11, 741) = 1.731);
  `sp.estat(..., version="stata")` does the same. The default tests the
  other ten powers against the model as fitted (F(10, 741) = 1.272).
- **Chapter 14, `dfuller` critical values.** Stata interpolates Fuller's
  table, as `sp.unitroot(critical_values="fuller")` does; the default is
  MacKinnon's response surface.

## Chapter 18: the book's result and the minimum

`synth, nested` minimizes the pre-1989 MSPE over the predictor weights V, a loss
with many local minima. The book's command (`nested sigf(6)`) stops at one of
them; the minimum is lower.

| | Pre-1989 RMSPE | Average effect 1989–2000 | Two-sided placebo p-values |
|---|---:|---:|---|
| the book's command (Stata) | 1.7963 | −18.60 | .053 in ten years, .158 in 1991, .105 in 1992 |
| `sp.synth`, default search | 1.7562 | −18.95 | |
| global minimum (`v_search="global"`) | 1.7540 | −18.98 | .048 in eight years, .095 in 1990, 1991, 1998 and 1999 |

The parity table compares the global minimum, since two local searches need not
stop at the same point. The main fit is checked in Stata, with `synth`'s own solver, many random
starting points and no rounding of W ([`stata/ch18.do`](stata/ch18.do)); the 38
placebo states, the leave-one-out fits and the fit with predictors up to 1984 are
checked in R with `MSCMT` ([`r/ch18.R`](r/ch18.R)). The book's commands, as they
are, are in [`stata/ch18_original.do`](stata/ch18_original.do), with their
results in [`ch18_original.csv`](parity/stata_results/ch18_original.csv) and their
log in [`ch18_original_log.txt`](stata/ch18_original_log.txt).
