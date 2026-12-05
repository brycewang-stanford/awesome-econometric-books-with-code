# Kleiber and Zeileis, *Applied Econometrics with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Econometrics with R" width="180" align="right">

Christian Kleiber and Achim Zeileis,
[*Applied Econometrics with R*](https://link.springer.com/book/10.1007/978-0-387-77318-6)
(Springer, 2008). The book's R code ships with the R package
[AER](https://CRAN.R-project.org/package=AER) as seven demos,
`demo("Ch-Intro")` to `demo("Ch-Programming")`. Here every estimate and
test in them that StatsPAI can compute is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 139 of 141 results identical, 2 within 1e-2, none differ (both explained: `sp.zinb` stops short of convergence on a flat ridge, and Stata's `arima` stops at a local optimum in one of 36 BIC models).** Compared: coefficients, standard errors,
N, F, Wald, LM and χ² tests, confidence and prediction intervals, summary
statistics and quantiles, influence measures, sandwich and HAC standard
errors, quantile regressions, regression splines, panel and GMM estimates,
SUR, binary, count, censored, multinomial and ordered response models,
seasonal ARIMA forecasts, unit-root, cointegration and structural-change
tests, GARCH, a Monte Carlo study, a bootstrap and a hand-written
likelihood. Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on
StatsPAI (in Chinese):
[`StatsPAI问题汇总-kleiber-zeileis-applied-econometrics-with-r-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-kleiber-zeileis-applied-econometrics-with-r-done.md).
The demos themselves are in [`original/demo/`](original/demo/).

## Run it

```bash
pip install statspai jupytext pyreadr
python kz_data.py                       # downloads the data once and writes CSV copies for Stata
python ch05_microeconometrics.py        # or open notebooks/ch05_microeconometrics.ipynb
```

**Where the data come from.** The data sets are part of the R packages AER,
sandwich, plm and strucchange (and `UKDriverDeaths` of base R).
[`kz_data.py`](kz_data.py) downloads the `.rda` files from the GitHub
mirror of CRAN at fixed package versions (AER 1.2-17, sandwich 3.1-1,
plm 2.6-6, strucchange 1.5-4; `UKDriverDeaths` from Rdatasets at a fixed
commit) into `~/.cache/kz-aer-data` (or `$KZ_CACHE`) and reads them with
`pyreadr`, so R is not needed. R factors become pandas categoricals and
time series get `time`, `year` and `period` columns. The do-files in
[`stata/`](stata/) read the CSV copies in the same cache.

**Simulations.** Chapter 7's Monte Carlo series and bootstrap resamples are
drawn in Python with fixed seeds and written to the cache;
[`stata/ch07.do`](stata/ch07.do) reads the same draws, so run
`ch07_programming.py` before the do-file. The bootstrap uses the resamples
of `sp.bootstrap(..., seed=123)` itself. R's own random numbers cannot be
reproduced, so these numbers differ from the book's by simulation noise.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction: journals demand, CPS wages, quantile regression](ch01_introduction.py) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 9/9 ✅ |
| 2 | [Basics: exploratory data analysis of CPS 1985 wages](ch02_basics.py) | [ipynb](notebooks/ch02_basics.ipynb) | [do](stata/ch02.do) | 5/5 ✅ |
| 3 | [Linear regression: splines, factors, WLS/FGLS, dynamic, panel, GMM, SUR](ch03_linear_regression.py) | [ipynb](notebooks/ch03_linear_regression.ipynb) | [do](stata/ch03.do) | 38/38 ✅ |
| 4 | [Diagnostics and alternative methods: influence, tests, sandwich/HAC, quantile regression](ch04_diagnostics.py) | [ipynb](notebooks/ch04_diagnostics.ipynb) | [do](stata/ch04.do) | 31/31 ✅ |
| 5 | [Microeconometrics: probit/logit, count, zero-inflated, hurdle, tobit, multinomial, ordered](ch05_microeconometrics.py) | [ipynb](notebooks/ch05_microeconometrics.ipynb) | [do](stata/ch05.do) | 29 ✅ · 1 ⚠️ |
| 6 | [Time series: decomposition, SARIMA, unit roots, cointegration, structural change, GARCH](ch06_time_series.py) | [ipynb](notebooks/ch06_time_series.ipynb) | [do](stata/ch06.do) | 20 ✅ · 1 ⚠️ |
| 7 | [Programming: Monte Carlo power study, bootstrap, maximum likelihood](ch07_programming.py) | [ipynb](notebooks/ch07_programming.ipynb) | [do](stata/ch07.do) | 7/7 ✅ |

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `lm(y ~ bs(x, df = 5))` | `sp.regress("y ~ bs(x, df=5)")` (patsy) | the same B-spline basis; Stata builds it in Mata ([`kzbs.ado`](stata/kzbs.ado)) |
| `quantile()` (type 7) | `sp.sumstats(percentile_method="linear")` | Stata's `summarize, detail` uses another rule |
| `plm(..., random.method = "walhus")` | Wallace–Hussain components by hand, then `sp.regress` on quasi-demeaned data | `sp.panel` RE is Swamy–Arora only, which needs more than three firms |
| `pgmm(...)` "Sargan" | `sp.xtabond(...).model_info["hansen_stat"]` | pgmm's Sargan is the two-step Hansen J; StatsPAI's own Sargan uses a different σ² from xtabond2's |
| `systemfit(..., "SUR")` | `sp.sureg` | `systemfit` corrects for degrees of freedom (`sureg, dfk`); `sp.sureg` cannot, so Stata's default `sureg` is compared |
| `kernHAC()`, `NeweyWest()` | `sp.regress(..., robust="newey", hac_lags=4)` | no prewhitening, quadratic spectral kernel or automatic bandwidth in StatsPAI |
| `sandwich()` for `glm`, `tobit` | `robust="hc0"`; Stata's `vce(robust)` × √((n−1)/n) | R has no small-sample factor |
| `vcovOPG()` | scores by hand | `sp.poisson` has no OPG option |
| `hurdle(y ~ . \| z)` | `sp.logit` for the zero part, `sp.hurdle` checked with all regressors in both parts | `sp.hurdle` has no separate zero-part regressors |
| `tobit` + `linearHypothesis` | robust standard errors only | `sp.tobit` stores no covariance matrix |
| `arima()` | `sp.arima(..., vce="oim")` | R uses the Hessian; StatsPAI's default is OPG |
| `tseries::garch()` | `sp.garch(..., vce="opg")` | R and Stata use OPG; StatsPAI's default is OIM |
| `sctest(Fstats(...))` | `sp.structural_break(method="sup-f")` × k | StatsPAI reports the F scale, strucchange the Wald scale |
| `optim(..., hessian = TRUE)` | SciPy, from StatsPAI's OLS start | StatsPAI has no general-purpose ML routine |

Not covered:

- Chapters 1–2: the R language itself (objects, functions, graphics,
  `Sweave`), and the bivariate kernel density image of Chapter 1.
- Chapter 4: the robust LTS regression (`lqs`) and the Wald test of equal
  slopes across quantiles (`anova` of two `rq` fits); StatsPAI has neither.
  The book's `kernHAC()` / `NeweyWest()` rows are replaced by Newey–West
  with four lags.
- Chapter 5: the book's hurdle count part with fewer regressors in the zero
  part (see above).
- Chapter 6: `HoltWinters()`, `ar()` (Yule–Walker), `po.test()`,
  `efp(type = "RE")` and `StructTS()`; StatsPAI has none of them. `stl()` is
  run with `sp.stl` and shown, but Stata has no STL, so it is not compared.
- Chapter 7: the power of the Durbin–Watson test (StatsPAI gives no DW
  p-value); the DW statistic and the Breusch–Godfrey power are compared.
