# Doğan and Taşpınar, *Introduction to Econometrics with Python* — in StatsPAI

Osman Doğan and Süleyman Taşpınar,
[*Introduction to Econometrics with Python*](https://osmdogan.github.io/Python_Book/)
(2026, free online), the Python companion to Stock and Watson's
*Introduction to Econometrics*. The book's code uses statsmodels,
linearmodels, scikit-learn, SciPy and NumPy. Here every chapter with
econometrics in it is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 356 of 368 results identical; 9 more are Monte Carlo coverage rates within Monte Carlo error of Stata's, and 3 differ by less than 1e-3 (two because an optimiser stops early in StatsPAI, one because Stata's does).** Compared: coefficients, standard errors,
N, R² and adjusted R², F, Wald and χ² tests, summary statistics,
probabilities, marginal effects, forecasts and their standard errors,
information criteria, unit-root, cointegration and break tests, VAR, VECM
and GARCH estimates, cross-validated penalties, and the Monte Carlo
studies. Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on
StatsPAI (in Chinese):
[`StatsPAI问题汇总-dogan-econometrics-with-python.md`](../../StatsPAI-problems/StatsPAI问题汇总-dogan-econometrics-with-python.md).

Chapters are numbered as on the book's website: Chapters 1–10 teach Python
itself (NumPy, pandas, graphics, object-oriented programming), so the
econometrics starts at Chapter 11, which is Chapter 1 of Stock and Watson.

## Run it

```bash
pip install statspai jupytext
python dg_data.py                       # downloads the data once (about 45 MB)
python ch22_instrumental_variables.py   # or open notebooks/ch22_instrumental_variables.ipynb
```

**Where the data come from.** The authors publish every dataset of the book
at [github.com/osmdogan/datasets](https://github.com/osmdogan/datasets).
[`dg_data.py`](dg_data.py) downloads the files from a fixed commit of that
repository into `~/.cache/dogan-data` (or `$DOGAN_CACHE`). The do-files in
[`stata/`](stata/) read the same cache. Scripts with simulations write their
draws to `<cache>/sim/`, and the do-files read those draws, so both
programs use the same random numbers; run a chapter script before its
do-file.

## Chapters

| Ch. | S&W | Topic | Results | Notebook | Stata | Parity |
|---:|---:|---|---|---|---|:-:|
| 11 | 1 | [Economic questions and data](ch11_economic_questions.py) | the four datasets of the chapter, summary statistics | [ipynb](notebooks/ch11_economic_questions.ipynb) | [do](stata/ch11.do) | 5/5 ✅ |
| 12 | 2 | [Review of probability](ch12_probability.py) | distributions, moments, conditional expectations, earnings by education | [ipynb](notebooks/ch12_probability.ipynb) | [do](stata/ch12.do) | 10/10 ✅ |
| 13 | 3 | [Review of statistics](ch13_statistics.py) | t tests of the gender gap, confidence-interval coverage (Table 13.1), correlation and covariance | [ipynb](notebooks/ch13_statistics.ipynb) | [do](stata/ch13.do) | 7/16 ✅ · 9 🎲 |
| 14 | 4 | [Linear regression with one regressor](ch14_linear_regression_one_regressor.py) | test scores on class size, sampling distribution of OLS | [ipynb](notebooks/ch14_linear_regression_one_regressor.ipynb) | [do](stata/ch14.do) | 9/9 ✅ |
| 15 | 5 | [Tests and confidence intervals, one regressor](ch15_inference_one_regressor.py) | robust and classical SEs, binary regressor | [ipynb](notebooks/ch15_inference_one_regressor.ipynb) | [do](stata/ch15.do) | 8/8 ✅ |
| 16 | 6 | [Multiple regression](ch16_multiple_regression.py) | omitted-variable simulation, Frisch–Waugh, dummy-variable trap | [ipynb](notebooks/ch16_multiple_regression.ipynb) | [do](stata/ch16.do) | 11/11 ✅ |
| 17 | 7 | [Tests in multiple regression](ch17_inference_multiple_regression.py) | joint F tests, the confidence set (a 900-point grid) | [ipynb](notebooks/ch17_inference_multiple_regression.ipynb) | [do](stata/ch17.do) | 17/17 ✅ |
| 18 | 8 | [Nonlinear regression functions](ch18_nonlinear_regression.py) | Tables 15.1–15.7 of the book: polynomials, logs, interactions, predicted effects | [ipynb](notebooks/ch18_nonlinear_regression.ipynb) | [do](stata/ch18.do) | 44/44 ✅ |
| 19 | 9 | [Assessing studies](ch19_assessing_studies.py) | Massachusetts vs California, measurement-error simulation | [ipynb](notebooks/ch19_assessing_studies.ipynb) | [do](stata/ch19.do) | 25/25 ✅ |
| 20 | 10 | [Panel data](ch20_panel_data.py) | traffic fatalities: entity, time and two-way fixed effects, random effects | [ipynb](notebooks/ch20_panel_data.ipynb) | [do](stata/ch20.do) | 20/20 ✅ |
| 21 | 11 | [Binary dependent variables](ch21_binary_dependent_variable.py) | HMDA: LPM, probit, logit, marginal effects, Table 21.9 | [ipynb](notebooks/ch21_binary_dependent_variable.ipynb) | [do](stata/ch21.do) | 44/44 ✅ |
| 22 | 12 | [Instrumental variables](ch22_instrumental_variables.py) | cigarette demand, J tests, Acemoglu–Johnson–Robinson | [ipynb](notebooks/ch22_instrumental_variables.ipynb) | [do](stata/ch22.do) | 22/22 ✅ |
| 23 | 13 | [Experiments and quasi-experiments](ch23_experiments.py) | Project STAR, Card–Krueger, an event study, sharp RD, Ludwig–Miller rdrobust | [ipynb](notebooks/ch23_experiments.ipynb) | [do](stata/ch23.do) | 21/21 ✅ |
| 24 | 14 | [Prediction with many regressors](ch24_big_data.py) | ridge, lasso and principal components on the school data, cross-validation | [ipynb](notebooks/ch24_big_data.ipynb) | [do](stata/ch24.do), [do](stata/ch24_vl.do) | 18/20 ✅ · 2 ⚠️ |
| 25 | 15 | [Time series regression and forecasting](ch25_time_series.py) | AR/ADL, ARIMA, lag selection, pseudo out-of-sample forecasts, QLR, ADF, three Monte Carlo studies | [ipynb](notebooks/ch25_time_series.ipynb) | [do](stata/ch25.do) | 50/50 ✅ |
| 26 | 16 | [Dynamic causal effects](ch26_dynamic_causal_effects.py) | orange juice prices and freezes, HAC SEs, cumulative multipliers | [ipynb](notebooks/ch26_dynamic_causal_effects.ipynb) | [do](stata/ch26.do) | 9/9 ✅ |
| 27 | 17 | [Additional time series topics](ch27_additional_time_series.py) | VAR, Granger causality, forecasts and IRFs, cointegration, VECM, GARCH | [ipynb](notebooks/ch27_additional_time_series.ipynb) | [do](stata/ch27.do) | 24/25 ✅ · 1 ⚠️ |
| 28 | 18 | [Regression theory, one regressor](ch28_regression_theory.py) | law of large numbers and central limit theorem simulations | [ipynb](notebooks/ch28_regression_theory.ipynb) | [do](stata/ch28.do) | 12/12 ✅ |

**How the numbers compare with the book's.** Where the book's own code
differs from the Stata command, the scripts follow the code and say so. The
differences that recur:

- The book's clustered standard errors from `linearmodels` have no
  small-sample correction; Stata's and StatsPAI's do, so they are slightly
  larger (Chapters 20 and 23).
- Some of the book's calls pass an option that statsmodels ignores, such as
  `fit(vcov="HC1")`: the book then prints classical standard errors, and so
  do the scripts (Chapters 22 and 25).
- A few printed numbers in the book's text do not match its own data or
  code; the scripts give both and explain the difference.

Not covered:

- Chapters 1–10 (Python itself) and Chapter 29 (matrix algebra; no data).
- Appendix A (a map of the California school districts) and Appendices
  B–D (derivations).
- Figures that only draw a formula; the figures of data are kept.
