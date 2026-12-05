# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Introduction to Econometrics with R" width="180" align="right">

Christoph Hanck, Martin Arnold, Alexander Gerber and Martin Schmelzer,
[*Introduction to Econometrics with R*](https://www.econometrics-with-r.org/)
(free online; source at
[github.com/mca91/EconometricsWithR](https://github.com/mca91/EconometricsWithR),
CC BY-NC-SA 4.0), the R companion to Stock and Watson's *Introduction to
Econometrics*. The book's code uses `AER`, `sandwich`, `plm`, `dynlm`,
`urca`, `vars` and `fGarch`. Here the R code of every chapter that produces
an estimate, a test or a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 288 of 291 results identical, 1 within 1e-3, 2
Monte Carlo proportions within sampling error.** The one ⚠️ is Stata's
`arima` stopping short of the maximum at its default tolerance (Chapter 15).
Compared: coefficients, standard errors (classical, HC0/HC1/HC3, clustered,
three kinds of HAC), N, R² and adjusted R², F, Wald and t tests, J and
Sargan statistics, predicted probabilities, quantiles, autocorrelations,
forecasts and forecast errors, information criteria, ADF, DF-GLS and
Engle–Granger statistics, QLR break tests, VAR, VECM, ARIMA, Cochrane–Orcutt
and GARCH estimates. Full report: [`parity/PARITY.md`](parity/PARITY.md);
notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-hanck-econometrics-with-r-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-hanck-econometrics-with-r-done.md).

## Run it

```bash
pip install statspai jupytext
python hk_data.py                        # downloads the data once (about 40 MB)
python ch12_instrumental_variables.py    # or open notebooks/ch12_instrumental_variables.ipynb
```

**Where the data come from.** No R is needed. The `AER` datasets
(`CASchools`, `CPSSWEducation`, `CigarettesSW`, `FrozenJuice`, `Journals`,
`MASchools`, `NYSESW`, `Fatalities`, `HMDA`, `STAR`) are the CSV files of
the [Rdatasets](https://github.com/vincentarelbundock/Rdatasets) mirror at a
fixed commit (checked equal to R's `data()` to 1e-13); the book's own files
(`cps_ch3.xlsx`, `us_macro_quarterly.xlsx`, `Stock_Returns_1931_2002.xlsx`,
`Wilshire5000.csv`) come from the book's repository at a fixed commit.
[`hk_data.py`](hk_data.py) downloads both into `~/.cache/hanck-data` (or
`$HANCK_CACHE`); the do-files in [`stata/`](stata/) read the same cache.
Scripts with simulations write their draws to `<cache>/sim/`, and the
do-files read those draws, so both programs use the same random numbers;
run a chapter script before its do-file. The book's R sources are in
[`original/`](original/).

## Chapters

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Probability theory](ch02_probability_theory.py) | distributions, dice and coin simulations, LLN, CLT | [ipynb](notebooks/ch02_probability_theory.ipynb) | [do](stata/ch02.do) | 11/11 ✅ |
| 3 | [A review of statistics](ch03_review_of_statistics.py) | estimators, t tests, Welch, CPS gender gap 1992–2008, covariance and correlation | [ipynb](notebooks/ch03_review_of_statistics.ipynb) | [do](stata/ch03.do) | 15/15 ✅ |
| 4 | [Linear regression with one regressor](ch04_linear_regression_one_regressor.py) | class size and test scores, R² and SER, OLS assumptions by simulation | [ipynb](notebooks/ch04_linear_regression_one_regressor.ipynb) | [do](stata/ch04.do) | 11/11 ✅ |
| 5 | [Hypothesis tests, simple regression](ch05_hypothesis_tests_slr.py) | t tests, confidence intervals and their coverage, HC1, heteroskedasticity Monte Carlo | [ipynb](notebooks/ch05_hypothesis_tests_slr.ipynb) | [do](stata/ch05.do) | 12/12 ✅ · 2 🎲 |
| 6 | [Multiple regression](ch06_multiple_regression.py) | omitted variable bias, measures of fit, perfect multicollinearity | [ipynb](notebooks/ch06_multiple_regression.ipynb) | [do](stata/ch06.do) | 9/9 ✅ |
| 7 | [Tests in multiple regression](ch07_hypothesis_tests_mr.py) | robust t and F tests, confidence sets, model specification | [ipynb](notebooks/ch07_hypothesis_tests_mr.ipynb) | [do](stata/ch07.do) | 21/21 ✅ |
| 8 | [Nonlinear regression functions](ch08_nonlinear_regression.py) | polynomials, logarithms, interactions, economics journals, Table 8.3 | [ipynb](notebooks/ch08_nonlinear_regression.ipynb) | [do](stata/ch08.do) | 34/34 ✅ |
| 9 | [Assessing studies](ch09_assessing_studies.py) | threats to validity by simulation, Massachusetts (Tables 9.1–9.2) | [ipynb](notebooks/ch09_assessing_studies.ipynb) | [do](stata/ch09.do) | 26/26 ✅ |
| 10 | [Panel data](ch10_panel_data.py) | traffic fatalities, entity and time fixed effects, drunk-driving laws | [ipynb](notebooks/ch10_panel_data.ipynb) | [do](stata/ch10.do) | 17/17 ✅ |
| 11 | [Binary dependent variables](ch11_binary_dependent_variable.py) | LPM, probit, logit, Boston HMDA (Table 11.2) | [ipynb](notebooks/ch11_binary_dependent_variable.ipynb) | [do](stata/ch11.do) | 20/20 ✅ |
| 12 | [Instrumental variables](ch12_instrumental_variables.py) | cigarette demand, TSLS, instrument relevance, J test | [ipynb](notebooks/ch12_instrumental_variables.ipynb) | [do](stata/ch12.do) | 17/17 ✅ |
| 13 | [Experiments and quasi-experiments](ch13_experiments.py) | Project STAR, differences-in-differences, sharp and fuzzy RDD | [ipynb](notebooks/ch13_experiments.ipynb) | [do](stata/ch13.do) | 17/17 ✅ |
| 14 | [Time series regression and forecasting](ch14_time_series_forecasting.py) | AR and ADL models, forecasts, BIC, random walks, ADF, QLR, pseudo out-of-sample forecasts, "Can you beat the market?" | [ipynb](notebooks/ch14_time_series_forecasting.ipynb) | [do](stata/ch14.do) | 35/35 ✅ |
| 15 | [Dynamic causal effects](ch15_dynamic_causal_effects.py) | orange juice and freezes, dynamic multipliers, HAC standard errors, GLS, QLR | [ipynb](notebooks/ch15_dynamic_causal_effects.ipynb) | [do](stata/ch15.do) | 19/20 ✅ · 1 ⚠️ |
| 16 | [Additional topics in time series](ch16_additional_time_series.py) | VAR and forecasts, DF-GLS, cointegration and VECM, GARCH(1,1) | [ipynb](notebooks/ch16_additional_time_series.ipynb) | [do](stata/ch16.do) | 24/24 ✅ |

**How the numbers compare with the book's.** The scripts follow the book's
code, and the Python results reproduce the book's printed numbers (checked
against R where the book prints none). Where R's defaults differ from
Stata's, the comparison is with Stata and the chapter says so:

- `vcovHC()` without `type` is HC3; `sandwich()` is HC0 (the do-files
  rescale Stata's HC1 with [`stata/hc0.ado`](stata/hc0.ado)).
- For a `plm` fit, `vcovHC(type = "HC1")` has no G/(G−1) factor, so the
  book's clustered standard errors are about 1% smaller than Stata's
  (Chapter 10). For a `glm` probit, `sandwich` uses the expected
  information, so the book's robust standard errors differ from Stata's
  (0.537 against 0.465 in Chapter 11).
- `vcovHAC()` (quadratic-spectral kernel, Andrews bandwidth) and
  `NeweyWest()` with its automatic lag have no Stata command; the do-files
  compute them in Mata ([`qshac.ado`](stata/qshac.ado),
  [`nwbw.ado`](stata/nwbw.ado)) and the scripts with `sp.lrvar`
  (Chapters 15–16). Both agree with R to 1e-9.
- A few lines of the book's code do not compute what the text describes:
  the pseudo out-of-sample forecasts of Chapter 14 and the direct forecasts
  of Chapter 16 pair the lag coefficients with the wrong quarters;
  `diff(L(LogGDP), 2)` in Chapter 14 is a two-quarter difference; the
  "fuzzy" RDD of Chapter 13 instruments a variable that is an exact multiple
  of its instrument. The scripts reproduce the book's numbers and give the
  corrected ones next to them.
- `nlme::gls()` (REML) is replaced by exact ML, and `orcutt::cochrane.orcutt()`
  (no longer on CRAN) by `sp.prais(method="corc")` (Chapter 15).

Simulations are drawn once with NumPy, so their numbers differ from the
book's R draws. Two large Monte Carlo studies (Chapter 5) are compared as
proportions within three Monte Carlo standard errors (🎲); the
Dickey–Fuller critical-value simulation of Chapter 14 and the other
summary-only simulations are shown but not compared.

Not covered:

- Chapter 1 (an introduction to R) and the interactive DataCamp exercises
  at the end of each chapter.
- Figures that only draw a formula; the figures of data are kept.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `glm(..., family = binomial("probit"))` + `vcovHC(type = "HC1")` | `sp.probit(..., robust="robust")` | `robust="hc1"` uses n/(n−k), `"robust"` Stata's n/(n−1) |
| `lm(y ~ factor)` with a nullable integer column | `astype(float)` before `C()` | patsy rejects pandas' `Int64` |
| `ivreg(y ~ x + w \| w + z)` | `sp.ivreg("y ~ w + (x ~ z)")`, then `hkfit.stata_order` | StatsPAI lists the exogenous regressors first |
| `lm(y ~ factor + x)` | `sp.regress("y ~ C(f) + x")`, Stata `i.f x` | StatsPAI lists `C()` dummies first |
| `vcovHAC(m)` | `sp.lrvar(scores, kernel="qs", bandwidth="andrews")` in the sandwich | `sp.regress(robust="hac")` has only the Bartlett kernel |
| `NeweyWest(m)` (automatic lag) | `sp.lrvar(..., bandwidth="newey-west", integer_lag=True)` for `hac_lags` | no automatic Newey–West (1994) lag in `sp.regress` |
| `summary(m)$sigma` | `sqrt(Σû² / df_resid)` | no Root MSE in 1.47.0 diagnostics |
| `quantile(x, type = 7)` | `numpy.quantile` | `sp.sumstats` offers fixed percentiles only; Stata reference `pq7.ado` |
| `ur.df(..., selectlags = "AIC")` | explicit regressions on the common sample | `sp.unitroot(lags="aic")` re-estimates on all observations, as Stata does |
