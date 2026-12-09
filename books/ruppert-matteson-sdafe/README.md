# Ruppert & Matteson, *Statistics and Data Analysis for Financial Engineering* — in StatsPAI

<img src="cover.jpg" alt="Cover of Statistics and Data Analysis for Financial Engineering" width="180" align="right">

David Ruppert and David S. Matteson, *Statistics and Data Analysis for
Financial Engineering, with R Examples* (2nd ed., Springer, 2015). The
authors' R scripts, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 132 of 140 results identical, 4
within 1e-2, 4 differ. Each difference is explained: 2 are `sp.garch`
stopping on the α + β = 1 boundary, 1 is `sp.factor` stopping at a worse
local maximum, and 1 is `sp.arfima`'s standard errors on a series with a
small variance.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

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
| 9 | [Regression: basics](ch09_regression_basics.py) | [ipynb](notebooks/ch09_regression_basics.ipynb) | [do](stata/ch09.do) | 18/18 ✅ |
| 10 | [Regression: troubleshooting](ch10_regression_troubleshooting.py) | [ipynb](notebooks/ch10_regression_troubleshooting.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Regression: advanced topics](ch11_regression_advanced.py) | [ipynb](notebooks/ch11_regression_advanced.ipynb) | [do](stata/ch11.do) | 16/16 ✅ |
| 12 | [Time series models: basics](ch12_univariate_ts.py) | [ipynb](notebooks/ch12_univariate_ts.ipynb) | [do](stata/ch12.do) | 28 ✅ · 1 ⚠️ |
| 13 | [Time series models: further topics](ch13_ts_models_2.py) | [ipynb](notebooks/ch13_ts_models_2.ipynb) | [do](stata/ch13.do) | 24 ✅ · 1 ❌ |
| 14 | [GARCH models](ch14_garch.py) | [ipynb](notebooks/ch14_garch.ipynb) | [do](stata/ch14.do) | 8 ✅ · 1 ⚠️ · 2 ❌ |
| 15 | [Cointegration](ch15_cointegration.py) | [ipynb](notebooks/ch15_cointegration.ipynb) | [do](stata/ch15.do) | 7/7 ✅ |
| 16 | [Portfolio selection](ch16_portfolios.py) | [ipynb](notebooks/ch16_portfolios.ipynb) | [do](stata/ch16.do) | 1/1 ✅ |
| 17 | [The capital asset pricing model](ch17_capm.py) | [ipynb](notebooks/ch17_capm.ipynb) | [do](stata/ch17.do) | 9/9 ✅ |
| 18 | [Factor models and principal components](ch18_factor_models.py) | [ipynb](notebooks/ch18_factor_models.ipynb) | [do](stata/ch18.do) | 8 ✅ · 1 ❌ |
| 19 | [Risk management](ch19_risk.py) | [ipynb](notebooks/ch19_risk.ipynb) | [do](stata/ch19.do) | 4/4 ✅ |

What the differences are:

- ❌ `ex14_3_tbill`, `ex14_6_irates`: **StatsPAI difference** — Stata's
  maximum has α + β > 1 (1.245, with a negative ω, for the T-bill rate;
  1.065 for the interest-rate changes); `sp.garch`, like rugarch, enforces
  α + β < 1 and stops on the boundary (log likelihood −224.857 against
  −219.846, and 630.599 against 630.916) without a warning, reporting
  standard errors of 1e-12 for α and β.
- ❌ `ex13_19_arfima_cpi`: **StatsPAI problem** — the ARFIMA(0, d, 0) fit
  of the changes in √CPI (variance 1e-4): the estimates agree with Stata's
  `arfima` to 1e-7, but `sp.arfima`'s standard errors depend on the scale
  of the data (SE of σ² 1.10e-6 against 6.56e-6; with the series times 10
  StatsPAI gives Stata's). On the inflation rate (`ex13_19_arfima`) all
  agree.
- ❌ `ex18_5_fa`: **StatsPAI difference** — the four-factor ML factor
  analysis of the equity funds has several local maxima with Heywood cases;
  `sp.factor` stops at one with discrepancy 0.01211, while a better one
  (0.00837 under the same lower bound of 0.005) exists; Stata's `factor, ml
  protect(50)` finds it.
- ⚠️ `ex4_1_swilk`, `ex4_2_ford`: `sp.swilk` agrees with R's
  `shapiro.test` (the book's numbers) to 1e-10; Stata's `swilk`
  approximates the coefficients differently, so W differs in the fifth
  digit at n ≈ 2000.
- ⚠️ `ex12_6_rf_grid`: the log likelihoods of the grid of ARMA(p, q) fits
  of the risk-free rate. The likelihoods have several maxima; for ARMA(1,2)
  and ARMA(2,2) `sp.arima` reaches a higher one than Stata's `arima`
  (647.689 against 647.663, 649.178 against 648.557). The other six agree.
- ⚠️ `ex14_5_sp500`: estimates agree to 8e-5 and the observed-information
  standard errors to 1.2e-4 (relative). StatsPAI 1.48.0 fixed the
  `sp.garch` standard errors with an AR term or t errors, which were 10–40%
  too small in 1.47.0.

New with StatsPAI 1.48.0: best subsets (`sp.best_subset`) and `stepAIC`
(`sp.stepwise(criterion="aic")`) in chapter 9; `auto.arima`
(`sp.arima(auto=True)`) and the Box–Pierce test in chapter 12;
`auto.arima`, the multivariate Ljung–Box test (`sp.mq`) and ARFIMA
(`sp.arfima`, for `fracdiff`) in chapter 13; the t fit of standardized
residuals (`sp.fit_distribution`), `auto.arima` and `sp.mq` in chapter 14;
`po.test` (`sp.phillips_ouliaris`) in chapter 15; the t fit with its VaR
and ES and R's quantile (`sp.sample_quantile`) in chapter 19. Stata has no
`auto.arima`, best-subset or AIC search: the do-files fit the selected
models (and enumerate the subsets with `regress`). The APARCH model of
Example 14.3 (`sp.garch(model="aparch")`) is shown with rugarch's numbers
but not compared: Stata's `arch, aparch` is no reference (its likelihood
does not equal the sum over its own predicted variances).

Not covered: chapter 3 (bond arithmetic, no estimation); chapters 5 and 6
(maximum likelihood fits of t, skewed-t and generalized error
distributions, and their bootstrap): StatsPAI 1.48.0 now fits them
(`sp.fit_distribution`, as chapters 14 and 19 use) and Stata can through
`mlexp`, but the chapters are not ported yet; chapter 8 (copulas);
chapter 20 (Bayesian MCMC); chapter 21 (nonparametric regression: the
`locpoly`/`gam` smoothers have no common estimator); `stepAIC` on the logit
models of chapter 11 (`sp.stepwise` searches OLS models only);
`auto.arima` on a fractionally differenced series (no `diffseries` filter
in StatsPAI); the multivariate GARCH functions of `SDAFE2.R` (DCC, DOC);
the frontier without short sales (a quadratic program); everything drawn
with R's random numbers; and plots.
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
| `quantile(x, alpha)` | `sp.sample_quantile(x, alpha, type=7)` | Stata interpolates R's type 7 by hand |
| `fitdistr(x, "t")` | `sp.fit_distribution(x, dist="t")` | `fitdistr` stops early (df 2.9837 against 2.9876 at the maximum); Stata `mlexp` reaches the maximum |
| `fracdiff(x, nar=0, nma=0)` | `sp.arfima(x)` | `fracdiff` maximises an approximate likelihood; `sp.arfima` and Stata's `arfima` the exact one |
| `auto.arima(x, ic=)` | `sp.arima(auto=True, ic=)` | the default criterion is AICc, as in `forecast` |
