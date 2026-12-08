# Tsay, *Analysis of Financial Time Series* (3rd ed.) — in StatsPAI

<img src="cover.jpg" alt="Cover of Analysis of Financial Time Series, 3rd edition" width="180" align="right">

Ruey S. Tsay, *Analysis of Financial Time Series*, 3rd edition (Wiley,
2010). The book's examples are re-run chapter by chapter with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. This is not the same book as Tsay's
*An Introduction to Analysis of Financial Data with R* (2012), which is in
[`../tsay-financial-data-r/`](../tsay-financial-data-r/).

**Parity with Stata: 86 of 95 results identical, 5 within 1e-2, 4 differ.
Each difference is explained: 2 are a StatsPAI GARCH standard-error problem
that is already fixed on StatsPAI main, 1 is the observation count of a
differenced ARIMA, and 1 is a Heywood case where StatsPAI follows R's
bound.** Full report: [`parity/PARITY.md`](parity/PARITY.md). Notes on
StatsPAI, in Chinese:
[`StatsPAI问题汇总-tsay-analysis-financial-time-series-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-tsay-analysis-financial-time-series-done.md).

## Run it

```bash
pip install statspai jupytext
python af_data.py              # downloads the book's data once
python ch03_volatility.py      # or open notebooks/ch03_volatility.ipynb
```

**Where the data come from.** Tsay publishes every data file of the book,
one text file each, on the book's page at Chicago Booth:
<https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition>.
The files are served from
`https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/<file>`.
[`af_data.py`](af_data.py) downloads the 35 files that the scripts use,
once, into `~/.cache/afts-data` (or `$AFTS_CACHE`). It also writes CSV
copies there for the Stata reference runs in [`stata/`](stata/), so run
`python af_data.py` before the do-files. All the data are public, and none
needs a login or a manual download. The author's RATS, SCA, R and Fortran
programs from the same page are kept unchanged in [`original/`](original/).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Financial time series and their characteristics](ch01_returns.py) | [ipynb](notebooks/ch01_returns.ipynb) | [do](stata/ch01.do) | 11/11 ✅ |
| 2 | [Linear time series analysis and its applications](ch02_linear.py) | [ipynb](notebooks/ch02_linear.ipynb) | [do](stata/ch02.do) | 21 ✅ · 2 ⚠️ · 1 ❌ |
| 3 | [Conditional heteroscedastic models](ch03_volatility.py) | [ipynb](notebooks/ch03_volatility.ipynb) | [do](stata/ch03.do) | 17 ✅ · 3 ⚠️ |
| 6 | [Continuous-time models (estimating μ and σ)](ch06_continuous.py) | [ipynb](notebooks/ch06_continuous.ipynb) | [do](stata/ch06.do) | 2/2 ✅ |
| 7 | [Extreme values, quantiles and value at risk](ch07_var.py) | [ipynb](notebooks/ch07_var.ipynb) | [do](stata/ch07.do) | 2 ✅ · 2 ❌ |
| 8 | [Multivariate time series analysis](ch08_multivariate.py) | [ipynb](notebooks/ch08_multivariate.ipynb) | [do](stata/ch08.do) | 12/12 ✅ |
| 9 | [Principal component analysis and factor models](ch09_factor.py) | [ipynb](notebooks/ch09_factor.ipynb) | [do](stata/ch09.do) | 18 ✅ · 1 ❌ |
| 11 | [State-space models and the Kalman filter](ch11_state_space.py) | [ipynb](notebooks/ch11_state_space.ipynb) | [do](stata/ch11.do) | 3/3 ✅ |

Chapters 4 (nonlinear models), 5 (high-frequency data and duration models),
10 (multivariate volatility models) and 12 (MCMC methods) are not covered.
The reasons are given under "Not covered" below.

What the differences are:

- ❌ `ex7_3_garch`, `ex7_3_garch_t`: **a StatsPAI problem, already fixed on
  StatsPAI main but not yet released.** On the daily IBM log returns ω is
  about 3e-6, and the numerical Hessian of `sp.garch` 1.47.0 uses a step
  floor that is a third of ω. As a result, the standard errors of ω, α and β
  are 14–36% too small. The estimates and the log likelihood agree with
  Stata's. StatsPAI main (6bd6a3677) gives Stata's standard errors.
- ❌ `sec2_8_jnj`: the estimates and standard errors match. The two sides
  count observations differently: `sp.arima`'s `n` counts the observations
  before differencing (84), while Stata's `e(N)` counts those left after
  the regular and seasonal differences (79).
- ❌ `sec9_5_factor_bonds`: a Heywood case. `sp.factor` bounds the
  uniquenesses below at 0.005, as R's `factanal` does, and the 5-year bond
  sits on that bound. Stata has no such bound and puts that uniqueness at
  1e-6, which moves the other four uniquenesses by up to 1.4%.
- ⚠️ `sec3_8_egarch`: Stata from its default starting values stops at a
  lower local maximum (log likelihood 1131.55, against 1166.03). From the
  neutral start in [`stata/ch03.do`](stata/ch03.do) it reaches StatsPAI's
  maximum. The standard error of the mean then differs by 1%, because the
  |z| term of the EGARCH puts a kink in the likelihood near the estimate.
- ⚠️ the other four (`sec2_8_dec_sar`, `sec2_8_dec_sar_nomean`,
  `sec3_5_sp_ar3_garch`, `sec3_6_garchm`): the estimates agree to 4e-6 and
  the log likelihoods are the same. The observed-information standard errors
  come from two different numerical Hessians and agree to about 1e-3.

## Not covered

These parts of the book have no StatsPAI 1.47.0 counterpart. They are
listed in the notes on StatsPAI, where the features that StatsPAI main
already has are marked:

- subset ARMA models (fixed zero coefficients);
- IGARCH and RiskMetrics, CHARMA, APARCH and NGARCH;
- t-GARCH with fixed degrees of freedom (Example 7.3 fixes ν = 5);
- ARFIMA (long memory);
- the TAR, SETAR, STAR, neural-network and Markov-switching AR models of
  Chapter 4;
- the ACD duration models and the price-change models of Chapter 5;
- extreme value theory of Chapter 7 (GEV, GPD, peaks over threshold);
- VARMA and VMA models;
- the multivariate Ljung–Box statistics Q_k(m);
- threshold cointegration;
- multivariate GARCH (Chapter 10);
- MCMC (Chapter 12), and the stochastic volatility model.

Also left out:

- the macroeconomic and BARRA factor models of Chapter 9, whose data files
  the scripts do not use;
- the forecasts of volatility;
- the quantile regression of Section 7.4;
- the filtered and smoothed states of Chapter 11;
- plots.

## Where the StatsPAI code needed care

| Book | StatsPAI | Why |
|---|---|---|
| `arima()` / SCA standard errors | `sp.arima(..., vce="oim")` | the default in StatsPAI is OPG |
| fGarch, RATS GARCH | `sp.garch(x, vce="oim")`; Stata `arch` with `technique(nr) nrtolerance(1e-7)` and tight tolerances | fGarch and RATS start the variance recursion differently, so the book's numbers differ in the third digit; the tight tolerances make both sides stop at the same maximum |
| `garchFit(~garch(q,0))` | `sp.garch(x, p=0, q=q)` | `sp.garch` counts the GARCH terms in `p` and the ARCH terms in `q` (Stata's order) |
| Tsay's EGARCH(1,0) | `sp.garch(x, model="egarch", ar=1)` | Tsay's form, with the AR operator on the log variance, is Nelson's EGARCH(1,1) with the constant reparametrised |
| TGARCH(1,1) | `sp.garch(x, model="gjr")`; Stata `α = arch + tarch`, `γ = −tarch` by `lincom` | Stata puts the threshold term on positive shocks |
| `archTest(x, m)` | `sp.regress` of the squared demeaned series on its lags | no StatsPAI function; `sp.estat(..., "archlm")` gives Engle's T·R² version |
| RATS `rt - p0 - p2*rt{2}` | `sp.garch(r, ar=2)` | `sp.garch` takes the AR order as an integer, so both lags are fitted, on both sides |
| `ca.jo(x, K=p)` | `sp.johansen(..., lags=p-1)`; Stata `vecrank, lags(p)` | StatsPAI counts the lagged differences, Stata the order of the VAR in levels |
| `princomp(x)` | `sp.pca(x, covariance=True)`; Stata `pca, covariance mineigen(0)` | `princomp` divides by n, the other two by n − 1; Stata drops components with eigenvalue below 1e-5 by default |
