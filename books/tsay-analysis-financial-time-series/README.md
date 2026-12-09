# Tsay, *Analysis of Financial Time Series* (3rd ed.) — in StatsPAI

<img src="cover.jpg" alt="Cover of Analysis of Financial Time Series, 3rd edition" width="180" align="right">

Ruey S. Tsay, *Analysis of Financial Time Series*, 3rd edition (Wiley,
2010). The book's examples are re-run chapter by chapter with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. This is not the same book as Tsay's
*An Introduction to Analysis of Financial Data with R* (2012), which is in
[`../tsay-financial-data-r/`](../tsay-financial-data-r/).

**Parity with Stata (StatsPAI 1.48.0): 106 of 112 results identical, 5
within 1e-2, 1 differs: a Heywood case where StatsPAI follows R's bound.** Full report: [`parity/PARITY.md`](parity/PARITY.md).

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
| 2 | [Linear time series analysis and its applications](ch02_linear.py) | [ipynb](notebooks/ch02_linear.ipynb) | [do](stata/ch02.do) | 30 ✅ · 2 ⚠️ |
| 3 | [Conditional heteroscedastic models](ch03_volatility.py) | [ipynb](notebooks/ch03_volatility.ipynb) | [do](stata/ch03.do) | 21 ✅ · 1 ⚠️ |
| 6 | [Continuous-time models (estimating μ and σ)](ch06_continuous.py) | [ipynb](notebooks/ch06_continuous.ipynb) | [do](stata/ch06.do) | 2/2 ✅ |
| 7 | [Extreme values, quantiles and value at risk](ch07_var.py) | [ipynb](notebooks/ch07_var.ipynb) | [do](stata/ch07.do) | 9 ✅ · 2 ⚠️ |
| 8 | [Multivariate time series analysis](ch08_multivariate.py) | [ipynb](notebooks/ch08_multivariate.ipynb) | [do](stata/ch08.do) | 12/12 ✅ |
| 9 | [Principal component analysis and factor models](ch09_factor.py) | [ipynb](notebooks/ch09_factor.ipynb) | [do](stata/ch09.do) | 18 ✅ · 1 ❌ |
| 11 | [State-space models and the Kalman filter](ch11_state_space.py) | [ipynb](notebooks/ch11_state_space.ipynb) | [do](stata/ch11.do) | 3/3 ✅ |

Chapters 4 (nonlinear models), 5 (high-frequency data and duration models),
10 (multivariate volatility models) and 12 (MCMC methods) are not covered.
The reasons are given under "Not covered" below.

What the differences are:

- ❌ `sec9_5_factor_bonds`: a Heywood case. `sp.factor` bounds the
  uniquenesses below at 0.005, as R's `factanal` does, and the 5-year bond
  sits on that bound. Stata has no such bound and puts that uniqueness at
  1e-6, which moves the other four uniquenesses by up to 1.4%.
- ⚠️ `sec3_8_egarch`: Stata from its default starting values stops at a
  lower local maximum (log likelihood 1131.55, against 1166.03). From the
  neutral start in [`stata/ch03.do`](stata/ch03.do) it reaches StatsPAI's
  maximum. The standard error of the mean then differs by 1%, because the
  |z| term of the EGARCH puts a kink in the likelihood near the estimate.
- ⚠️ `sec2_8_dec_sar`, `sec2_8_dec_sar_nomean`: the estimates agree to
  4e-6 and the log likelihoods are the same. The observed-information
  standard errors come from two different numerical Hessians and agree to
  about 1e-3.
- ⚠️ `ex7_3_garch_t`: estimates and standard errors agree to 1.3e-4
  (relative).
- ⚠️ `ex7_3_garch_t5` (the book's model: lag 2 only, ν = 5): the log
  likelihoods agree (StatsPAI's is 4e-8 higher), but the likelihood is flat
  in ω and α, so the estimates differ by up to 6e-5 and the standard errors
  by up to 1.9e-4 (relative).

StatsPAI 1.48.0 also made 17 new comparisons possible, all ✅ but
`ex7_3_garch_t5`: the subset AR and MA models of Sections 2.4–2.5
(`sp.arima` with lag lists), ARFIMA(0, d, 0) of the absolute daily index
returns (Section 2.11, `sp.arfima`; a few minutes per series on each side), an
IGARCH(1,1) (Section 3.7), RiskMetrics (Section 7.2) and the RATS models of
Example 7.3 as written (`sp.garch(fixed=)`). It removed three differences
of the 1.47.0 run: the `sp.garch`
standard errors when ω is small (`ex7_3_garch`, `ex7_3_garch_t`), and
`n_used` gives Stata's `e(N)` for a differenced ARIMA (`sec2_8_jnj`).

## Not covered

StatsPAI 1.48.0 added subset ARMA lags, IGARCH and RiskMetrics, `fixed=`
parameters in `sp.garch` (the book's Example 7.3 exactly) and ARFIMA; these
are now compared (see above). What is left:

- **No Stata reference** (StatsPAI 1.48.0 fits them, Stata 18 has no
  command, so they are not compared):
  - APARCH and NGARCH (`sp.garch(model="aparch" | "ngarch")`): Stata's
    `arch, aparch` likelihood is not the sum over its own predicted
    variances, and Stata has no NGARCH;
  - the GPH estimate of d (`sp.gph`, printed in Chapter 2);
  - the ACD duration models of Chapter 5 (`sp.acd`);
  - extreme value theory of Chapter 7: GEV, the Hill estimator, GPD and
    peaks over threshold (`sp.gev_fit`, `sp.hill`, `sp.gpd_fit`);
  - the multivariate Ljung–Box statistics Q_k(m) (`sp.mq`);
  - the stochastic volatility model and MCMC (Chapter 12), `sp.stochvol`.
- **No StatsPAI function** (listed in the notes on StatsPAI): CHARMA and
  random-coefficient AR models; STAR and neural-network models and the
  price-change models of Chapter 5; VARMA and VMA models; threshold
  cointegration; multivariate GARCH (Chapter 10).
- **Not ported yet:** Chapter 4 (its TAR and Markov-switching AR models
  could use `sp.threshold` and `sp.mswitch`, against Stata's `threshold`
  and `mswitch`).

Also left out:

- the macroeconomic and BARRA factor models of Chapter 9, whose data files
  the scripts do not use;
- the forecasts of volatility;
- the empirical quantiles and the quantile regression of Section 7.4;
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
| RATS `rt - p0 - p2*rt{2}` | `sp.garch(r, ar=2, fixed={"ar[1]": 0})` | lag 1 held at zero (Stata `ar(2)`); the AR(2) mean with both lags is fitted as well |
| RATS t density with 5 degrees of freedom | `sp.garch(..., dist="t", fixed={"nu": 5})` | Stata `distribution(t 5)` |
| IGARCH, RiskMetrics | `sp.garch(model="igarch")`, with `mean=False, fixed={"omega": 0}` for RiskMetrics | Stata `arch` with `constraints()`: α + β = 1 (and ω = 0) |
| subset AR or MA lags | `sp.arima(order=([1, 3], 0, 0), method="statespace")` | Stata `ar(1 3)`, `ma(1 3 9)` |
| `ca.jo(x, K=p)` | `sp.johansen(..., lags=p-1)`; Stata `vecrank, lags(p)` | StatsPAI counts the lagged differences, Stata the order of the VAR in levels |
| `princomp(x)` | `sp.pca(x, covariance=True)`; Stata `pca, covariance mineigen(0)` | `princomp` divides by n, the other two by n − 1; Stata drops components with eigenvalue below 1e-5 by default |
