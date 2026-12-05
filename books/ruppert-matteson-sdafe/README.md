# Ruppert & Matteson, *Statistics and Data Analysis for Financial Engineering* — in StatsPAI

<img src="cover.jpg" alt="Cover of Statistics and Data Analysis for Financial Engineering" width="180" align="right">

David Ruppert and David S. Matteson, *Statistics and Data Analysis for
Financial Engineering, with R Examples* (2nd ed., Springer, 2015). The
authors' R scripts, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 106 of 122 results identical, 4 within 1e-3, 12
differ (each one explained: 8 are StatsPAI problems — wrong observed-
information standard errors of `sp.garch` with an AR term or t errors,
`sp.garch` stopping on the α + β = 1 boundary, `sp.nls` stopping short on a
badly scaled STRIPS curve, `sp.factor` stopping at a worse local maximum —
and 4 are only the observation count of a differenced ARIMA).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-ruppert-matteson-sdafe-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-ruppert-matteson-sdafe-done.md).

## Run it

```bash
pip install statspai jupytext
python sd_data.py               # downloads the book's data once
python ch14_garch.py            # or open notebooks/ch14_garch.ipynb
```

**Where the data come from.** The authors publish the data sets and R
scripts on <https://people.orie.cornell.edu/davidr/SDAFE2/>. That server's
certificate chain is incomplete, so [`sd_data.py`](sd_data.py) downloads
the data archive (`datasets.zip`, which also holds the CSV copies of the
data the scripts load from `Ecdat`, `evir` and `AER`) from its Wayback
Machine copy, checks its SHA-256, unpacks it into `~/.cache/sdafe-data`
(or `$SDAFE_CACHE`) and writes clean CSV copies there for the Stata
reference runs in [`stata/`](stata/) (`python sd_data.py` before the
do-files). The authors' scripts are kept unchanged in
[`original/`](original/).

Example ids number the analyses of each chapter in the order of the book's
R script (`ex12_1`, `ex12_2`, ...), not the book's example numbers.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Returns](ch02_returns.py) | [ipynb](notebooks/ch02_returns.ipynb) | [do](stata/ch02.do) | 1/1 ✅ |
| 4 | [Exploratory data analysis](ch04_eda.py) | [ipynb](notebooks/ch04_eda.ipynb) | [do](stata/ch04.do) | 2 ⚠️ |
| 7 | [Multivariate statistical models](ch07_multivariate.py) | [ipynb](notebooks/ch07_multivariate.ipynb) | [do](stata/ch07.do) | 2/2 ✅ |
| 9 | [Regression: basics](ch09_regression_basics.py) | [ipynb](notebooks/ch09_regression_basics.ipynb) | [do](stata/ch09.do) | 15/15 ✅ |
| 10 | [Regression: troubleshooting](ch10_regression_troubleshooting.py) | [ipynb](notebooks/ch10_regression_troubleshooting.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Regression: advanced topics](ch11_regression_advanced.py) | [ipynb](notebooks/ch11_regression_advanced.ipynb) | [do](stata/ch11.do) | 13 ✅ · 2 ⚠️ · 1 ❌ |
| 12 | [Time series models: basics](ch12_univariate_ts.py) | [ipynb](notebooks/ch12_univariate_ts.ipynb) | [do](stata/ch12.do) | 23 ✅ · 2 ❌ |
| 13 | [Time series models: further topics](ch13_ts_models_2.py) | [ipynb](notebooks/ch13_ts_models_2.ipynb) | [do](stata/ch13.do) | 18 ✅ · 2 ❌ |
| 14 | [GARCH models](ch14_garch.py) | [ipynb](notebooks/ch14_garch.ipynb) | [do](stata/ch14.do) | 3 ✅ · 5 ❌ |
| 15 | [Cointegration](ch15_cointegration.py) | [ipynb](notebooks/ch15_cointegration.ipynb) | [do](stata/ch15.do) | 6/6 ✅ |
| 16 | [Portfolio selection](ch16_portfolios.py) | [ipynb](notebooks/ch16_portfolios.ipynb) | [do](stata/ch16.do) | 1/1 ✅ |
| 17 | [The capital asset pricing model](ch17_capm.py) | [ipynb](notebooks/ch17_capm.ipynb) | [do](stata/ch17.do) | 9/9 ✅ |
| 18 | [Factor models and principal components](ch18_factor_models.py) | [ipynb](notebooks/ch18_factor_models.ipynb) | [do](stata/ch18.do) | 8 ✅ · 1 ❌ |
| 19 | [Risk management](ch19_risk.py) | [ipynb](notebooks/ch19_risk.ipynb) | [do](stata/ch19.do) | 1 ✅ · 1 ❌ |

What the differences are:

- ❌ `ex14_1_bmw_norm`, `ex14_1_bmw_t`, `ex14_5_sp500`, `ex19_2_garch_t`:
  **StatsPAI difference** — estimates and log likelihood match Stata, but
  `sp.garch`'s observed-information standard errors of ω, α and β are
  10–40% too small whenever the model has an AR term or t errors. A
  central-difference Hessian of the same likelihood, written out
  independently, reproduces Stata's standard errors to 1e-5.
- ❌ `ex14_3_tbill`, `ex14_6_irates`: **StatsPAI difference** — Stata's
  maximum has α + β > 1 (1.245, with a negative ω, for the T-bill rate;
  1.065 for the interest-rate changes); `sp.garch`, like rugarch, enforces
  α + β < 1 and stops on the boundary (log likelihood −224.857 against
  −219.846, and 630.599 against 630.916) without a warning, reporting
  standard errors of 1e-12 for α and β.
- ❌ `ex11_3_cubic`, ⚠️ `ex11_3_quad`, `ex11_3_spline`: **StatsPAI
  difference** — `sp.nls` stops before the minimum of the sum of squares on
  the STRIPS forward-rate curves, whose parameters multiply T, T², T³ and
  T⁴ (sum of squares 0.53676 against Stata's 0.53214 for the cubic).
- ❌ `ex18_5_fa`: **StatsPAI difference** — the four-factor ML factor
  analysis of the equity funds has several local maxima with Heywood cases;
  `sp.factor` stops at one with discrepancy 0.01211, while a better one
  (0.00837 under the same lower bound of 0.005) exists; Stata's `factor, ml
  protect(50)` finds it.
- ❌ `ex12_6_rf_ari`, `ex12_8_arima111`, `ex13_1_s111`, `ex13_1_s011`:
  estimates and standard errors match; `sp.arima`'s `n` counts the
  observations before differencing, Stata's `e(N)` those that enter the
  likelihood.
- ⚠️ `ex4_1_swilk`, `ex4_2_ford`: `sp.swilk` agrees with R's
  `shapiro.test` (the book's numbers) to 1e-10; Stata's `swilk`
  approximates the coefficients differently, so W differs in the fifth
  digit at n ≈ 2000.

Not covered: chapter 3 (bond arithmetic, no estimation); chapters 5 and 6
(maximum likelihood fits of t, skewed-t and generalized error
distributions, and their bootstrap: no t or skewed-t MLE in StatsPAI or
Stata); chapter 8 (copulas); chapter 20 (Bayesian MCMC); chapter 21
(nonparametric regression: the `locpoly`/`gam` smoothers have no common
estimator); `stepAIC`/`regsubsets` searches, `auto.arima`, `po.test`,
fractional differencing, the multivariate Ljung–Box and multivariate GARCH
functions of `SDAFE2.R`, the APARCH model, the frontier without short sales
(a quadratic program), everything drawn with R's random numbers, and plots.
`WeekIntAllData.txt`, `MCD_PriceDaily.csv`, `FourStocks_Daily2013.csv`,
`MacroVars.csv`, `IncomeUK` and `FrozenJuice` are not in the data archive
(Chapter 10 uses `WeekInt.txt` instead).

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `arima()` standard errors | `sp.arima(..., vce="oim")` | R reports the inverse Hessian; `sp.arima`'s default is OPG |
| `arima(x, order=c(p,1,q))` | `sp.arima(x, order=(p, 1, q))`; Stata `arima, arima(p,1,q) noconstant` | R puts no mean in a differenced model |
| `predict(fit, n.ahead)` after a seasonal ARIMA | `.forecast(h)`; Stata's level forecast variance from the psi weights (Mata) | Stata's `mse` after a differenced model is that of the differenced series |
| `ugarchfit` (rugarch) | `sp.garch(y, ar=1, dist="t")`; Stata `arch` with `technique(nr)` and tight tolerances | rugarch starts the variance recursion at the mean squared residual, so the book's numbers differ in the later digits |
| `archm=TRUE, archpow=1` | `sp.garch(y, in_mean="sd")` | the conditional standard deviation (not the variance) enters the mean |
| `nls(y ~ f(x, b))` | `sp.nls("y ~ f(x, {b})")`, powers written `^` | parameters in braces; `**` is not read |
| `nls(..., weights = w)` | `sp.nls` on the model multiplied by `sqrt(w)` | `sp.nls` takes no weights |
| `sandwich::NeweyWest(fit, lag, prewhite=F)` | `sp.regress(vce="hac", hac_lags=, hac_small=True)` | Stata's `newey` has the n/(n−k) factor; R's default has not |
| `ar(X, order.max=1)` | `sp.var(X, lags=1)` | R fits the VAR by Yule–Walker, StatsPAI and Stata by OLS |
| `ca.jo(X, K)` | `sp.johansen(X, lags=K-1, trend="c")` | `lags` counts lagged differences |
| `prcomp(X)` | `sp.pca(X, covariance=True)` | R's `prcomp` works on the covariance matrix |
| `tseries::adf.test`, `pp.test`, `kpss.test` | `sp.unitroot` with the lags `tseries` picks; `.z_rho` for `pp.test` | `pp.test` reports Z(α); `kpss.test` uses `trunc(3 sqrt(n)/13)` lags |
| `anova(fit1, fit3)` | `sp.test(fit, [...])` | nested F test |
| `quantile(x, alpha)` | `numpy.quantile` | no StatsPAI quantile; Stata interpolates R's type 7 by hand |
