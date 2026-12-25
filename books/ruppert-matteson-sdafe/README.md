# Ruppert & Matteson, *Statistics and Data Analysis for Financial Engineering* — in StatsPAI

<img src="cover.jpg" alt="Cover of Statistics and Data Analysis for Financial Engineering" width="180" align="right">

David Ruppert and David S. Matteson, *Statistics and Data Analysis for
Financial Engineering, with R Examples* (2nd ed., Springer, 2015). The
authors' R scripts, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): all 140 results identical;
three results are checked against the book's R
functions instead of Stata (`factanal`: `ex18_5_fa`; `shapiro.test`:
`ex4_1_swilk`, `ex4_2_ford`).** Full report:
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
| 4 | [Exploratory data analysis](ch04_eda.py) | [ipynb](notebooks/ch04_eda.ipynb) | [do](stata/ch04.do) | 2/2 ✅ (against [R](r/ch04.R)) |
| 7 | [Multivariate statistical models](ch07_multivariate.py) | [ipynb](notebooks/ch07_multivariate.ipynb) | [do](stata/ch07.do) | 2/2 ✅ |
| 9 | [Regression: basics](ch09_regression_basics.py) | [ipynb](notebooks/ch09_regression_basics.ipynb) | [do](stata/ch09.do) | 18/18 ✅ |
| 10 | [Regression: troubleshooting](ch10_regression_troubleshooting.py) | [ipynb](notebooks/ch10_regression_troubleshooting.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 11 | [Regression: advanced topics](ch11_regression_advanced.py) | [ipynb](notebooks/ch11_regression_advanced.ipynb) | [do](stata/ch11.do) | 16/16 ✅ |
| 12 | [Time series models: basics](ch12_univariate_ts.py) | [ipynb](notebooks/ch12_univariate_ts.ipynb) | [do](stata/ch12.do) | 29/29 ✅ |
| 13 | [Time series models: further topics](ch13_ts_models_2.py) | [ipynb](notebooks/ch13_ts_models_2.ipynb) | [do](stata/ch13.do) | 25/25 ✅ |
| 14 | [GARCH models](ch14_garch.py) | [ipynb](notebooks/ch14_garch.ipynb) | [do](stata/ch14.do) | 11/11 ✅ |
| 15 | [Cointegration](ch15_cointegration.py) | [ipynb](notebooks/ch15_cointegration.ipynb) | [do](stata/ch15.do) | 7/7 ✅ |
| 16 | [Portfolio selection](ch16_portfolios.py) | [ipynb](notebooks/ch16_portfolios.ipynb) | [do](stata/ch16.do) | 1/1 ✅ |
| 17 | [The capital asset pricing model](ch17_capm.py) | [ipynb](notebooks/ch17_capm.ipynb) | [do](stata/ch17.do) | 9/9 ✅ |
| 18 | [Factor models and principal components](ch18_factor_models.py) | [ipynb](notebooks/ch18_factor_models.ipynb) | [do](stata/ch18.do) | 9/9 ✅ (1 against [R](r/ch18.R)) |
| 19 | [Risk management](ch19_risk.py) | [ipynb](notebooks/ch19_risk.ipynb) | [do](stata/ch19.do) | 4/4 ✅ |

What the differences are:

- `ex4_1_swilk`, `ex4_2_ford` are compared with R's `shapiro.test` (the
  book's numbers), which `sp.swilk` matches to 1e-10; Stata's `swilk`
  approximates the coefficients differently, so W differs in the fifth
  digit at n ≈ 2000.
- `ex12_6_rf_grid`: the log likelihoods of the grid of ARMA(p, q) fits of
  the risk-free rate. For ARMA(1,2) and ARMA(2,2) the likelihood has several
  maxima, and Stata's `arima` stops at a lower one from its own start
  (647.663 and 648.557 against 647.689 and 649.178). The do-file also starts
  it from 20 random points ([`arimams.ado`](stata/arimams.ado)) and keeps
  the highest, which is `sp.arima`'s.

Where an option or another reference was needed:

- `ex14_3_tbill`, `ex14_6_irates`: Stata's maximum has α + β > 1 (1.245,
  with a negative ω, for the T-bill rate; 1.065 for the interest-rate
  changes). `sp.garch`, like rugarch, enforces α + β < 1 by default, ends
  on that boundary and warns; `constraints="positive_variance"` drops the
  bound as Stata does, and the fits agree.
- `ex18_5_fa`: the four-factor ML factor analysis of the equity funds has
  several maxima. `n_starts=50` finds the best one (criterion 0.00837; one
  start, as in the book's `factanal(X, 4)`, stops at 0.01211). There two
  uniquenesses sit on the lower bound of 0.005 that `sp.factor` and R's
  `factanal` share and Stata's `factor, ml` does not have, so the reference
  is `factanal(nstart=50)` ([`r/ch18.R`](r/ch18.R)).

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
