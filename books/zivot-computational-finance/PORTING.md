# Porting plan: Zivot, *Introduction to Computational Finance and Financial Econometrics with R*

Status: done (2026-12-08, StatsPAI 1.47.0): 9 chapter scripts (Chapters 1, 2, 5, 7, 8, 9, 12, 14, 16),
96 results checked against Stata 18, 96 ✅ · 0 ⚠️ · 0 ❌ (see README.md and parity/PARITY.md;
Chapter 13 not ported: no-short-sales quadratic programs). Zivot's online draft teaches returns, descriptive statistics, the Gaussian
white noise (GWN) model, the bootstrap, hypothesis tests, portfolio theory and the single index
model on monthly stock prices; the port covers the chapters that estimate something from data.

## Scope

- Book's code: [`original/`](original/) has the R code of the 16 online chapters, one file each
  (`chNN-<title>.R`, with a `# ---- <section>` comment before each block), the Quarto source of the
  next edition (`quarto/*.qmd`) and the IntroCompFinR 1.0 portfolio functions
  (`IntroCompFinR/pkg/IntroCompFinR/R/*.R`). **Port the `chNN-*.R` files**; use the `.qmd` only
  where it adds an estimate the draft lacks (single index model by `lm()`, Chapter 16).
- Data module: [`zcf_data.py`](zcf_data.py). Daily adjusted prices `msftDailyPrices`,
  `sbuxDailyPrices`, `sp500DailyPrices`, `baDailyPrices`, `jwnDailyPrices`, `amznDailyPrices`,
  `costDailyPrices` (1993-01-04 – 2014-12-31) and the monthly `VanguardPrices` (240 × 6), each
  indexed by date.
- Planned scripts: 8 (`ch01`, `ch02`, `ch05`, `ch07`, `ch08`, `ch09`, `ch12`, `ch16`), plus
  optional `ch13`–`ch15`. About 57 example ids in the tables, all checkable against Stata (✅); the 7 bootstrap
  ids are ✅ when the resampling indices are exported from Python, 🎲 otherwise. The optional
  `ch13` adds 3 ⛔ (no-short-sales quadratic programs).
- Out of scope, with reasons:
  - Ch. 3 (matrix algebra review) and Ch. 4 (time-series concepts: `arima.sim` draws and
    theoretical ACFs): no estimation.
  - Ch. 6 (simulating GWN returns) and Ch. 10 (simulating ARCH/GARCH paths with fixed parameters,
    `ugarchpath`): R random draws, no estimation.
  - Plots, `kbl()` tables, `args()`/`class()`/`slotNames()` calls.
  - Ch. 1 §1.4 live downloads from Yahoo (`quantmod::getSymbols`, see README "Gaps").
- **StatsPAI's role.** This book is mostly arithmetic on returns. Use StatsPAI where it has the
  estimator: `sp.sumstats` (moments, quantiles), `sp.corrgram` (ACF), `sp.xcorr` (cross
  correlations), `sp.pwcorr`, `sp.ttest` (mean and its CI), `sp.jackknife`, `sp.bootstrap`,
  `sp.regress` (single index model). Portfolio algebra has no StatsPAI function: plain NumPy,
  compared as scalars (Stata side in Mata), and listed as a StatsPAI gap.

## Data preparation used by most chapters

Most chapters do (e.g. `ch07-...R:1-21`):

```r
msftPrices = to.monthly(msftDailyPrices, OHLC=FALSE)   # last trading day of each month
smpl = "1998-01::2012-05"
msftRetS = na.omit(Return.calculate(msftPrices, method="simple"))
msftRetC = log(1 + msftRetS)
```

Write one helper in a book-local `zcffit.py`: `monthly(name)` = last observation of each calendar
month (`resample("ME").last()` on the daily series, then keep months 1998-01 … 2012-05), simple
returns `p/p.shift()-1` with the first month dropped (N = 172 for 1998-02 … 2012-05). Write the
same monthly prices to `<cache>/csv/` (`write_csv()` in `zcf_data.py`, `%.17g`) so Stata reads the
same numbers; the do-file computes returns itself.

## Chapter plan

Script numbers follow the draft's chapter numbers.

### ch01_return_calculations.py — return calculations

Original code: `original/ch01-Return-Calculations.R` (392 lines).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex1_1_fv | future/present value, compounding, effective annual rate | ch01:1-30 | none (arithmetic) | `display`-level arithmetic via `pnum` | ✅ scalars |
| ex1_2_ret | simple, multi-period and cc returns from the text's prices | ch01:32-60 | none | arithmetic | ✅ scalars |
| ex1_3_port | portfolio returns, no rebalancing / constant weights | ch01:62-173 | none | arithmetic | ✅ scalars |
| ex1_4_mean | `mean(msftDailyPrices)` | ch01:222-226 | `sp.sumstats` | `summarize` | ✅ |
| ex1_4_monthly | first/last monthly prices from `to.monthly` | ch01:228-241 | none (pandas) | `collapse (lastnm)` by month | ✅ scalars |
| ex1_4_returns | monthly simple and cc returns of SBUX/MSFT (head values, mean) | ch01:277-335 | none | `gen` | ✅ scalars |

### ch02_random_variables.py — normal distribution and VaR

Original code: `original/ch02-Review-of-Random-Variables.R` (287 lines). No data.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1_areas | `pnorm`/`qnorm` areas and quantiles | ch02:9-22, 44-71 | none (SciPy) | `normal()`, `invnormal()` | ✅ |
| ex2_1_t | t quantiles | ch02:73-78 | none | `invt()` | ✅ |
| ex2_1_var | VaR for simple and cc returns (q = 0.01, 0.05) | ch02:80-103 | none | arithmetic | ✅ |
| ex2_6_sol | solutions to selected problems (normal quantiles, VaR) | ch02:129-187 | none | arithmetic | ✅ |

### ch05_descriptive_statistics.py — descriptive statistics for financial data

Original code: `original/ch05-Descriptive-Statistics-for-Financial-Data.R` (463 lines). Data: MSFT
and S&P 500, daily and monthly simple returns, sample `1998-01::2012-05` (ch05:10-43).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_quant | empirical quantiles 1%, 5% of monthly returns | ch05:133-145 | `sp.sumstats(stats=["p1","p5"], percentile_method="linear")` — check it equals R type 7 | type-7 quantile computed in Mata (Stata's `_pctile` is a different definition) | ✅ |
| ex5_1_var | historical VaR, W = 100000 | ch05:147-153 | from ex5_1_quant | arithmetic | ✅ |
| ex5_1_shape | mean, sd, skewness, excess kurtosis (`PerformanceAnalytics`), monthly and daily | ch05:162-185 | `sp.sumstats(stats=["mean","sd","skewness","kurtosis"])` (raw kurtosis − 3) | `summarize, detail` (`r(kurtosis)`−3) | ✅ |
| ex5_2_acf | ACF lags 1–5 of monthly and daily MSFT returns | ch05:199-208 | `sp.corrgram(..., lags=5)` | `corrgram, lags(5)` | ✅ |
| ex5_3_cov | covariance and correlation, monthly and daily | ch05:229-246 | `sp.pwcorr`; covariance with pandas `.cov()` | `correlate, covariance` | ✅ |
| ex5_3_xcorr | cross-lag correlations (`acf` of the bivariate series) lag 0, 1 | ch05:255-275 | `sp.xcorr(x, y, lags=...)` | `xcorr x y, table lags(...)` | ✅ (check the sign convention of the lag) |
| ex5_4_roll | 24-month rolling means: min and max over the sample | ch05:276-331 | none (pandas rolling) | Mata/`forvalues` | ✅ scalars |

Smoothed histograms, ECDF, QQ plots, box plots and §5.1.6 (an artificial outlier in simulated GWN)
are not covered.

### ch07_gwn_estimation.py — estimating the GWN model

Original code: `original/ch07-Estimation-of-The-GWN-Model.R` (422 lines). Data: monthly cc returns
of MSFT, SBUX, S&P 500, `1998-01::2012-05` (ch07:1-21).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_4_mu | means | ch07:23-25 | `sp.sumstats` | `summarize` | ✅ |
| ex7_4_sigma | variances and sds | ch07:26-29 | `sp.sumstats` | `summarize` | ✅ |
| ex7_4_cov, ex7_4_cor | covariance and correlation matrices | ch07:30-44 | pandas / `sp.pwcorr` | `correlate, covariance` | ✅ |
| ex7_5_se | SEs of μ̂, σ̂², σ̂, σ̂_ij, ρ̂_ij (formulas) | ch07:50-68 | none (arithmetic on ex7_4) | arithmetic | ✅ |
| ex7_5_ci_mu | 95% t confidence interval for μ | ch07:70-80 | `sp.ttest(df, y="MSFT")` CI | `ci means MSFT` | ✅ |
| ex7_5_ci_other | approximate ±2 SE intervals for σ², σ, ρ | ch07:82-115 | none | arithmetic | ✅ |

§7.6 (Monte Carlo properties of the estimators, `set.seed(123)`) is optional: draw in Python, export
the draws, Stata computes the same summaries (✅). §7.9–7.10 problems: include the ones that use the
data, same tools.

### ch08_bootstrap.py — delta method, jackknife and bootstrap

Original code: `original/ch08-The-Bootstrap.R` (513 lines). Data: MSFT monthly simple and cc
returns (ch08:9-14). Functions: f1 = μ+σ q.05 (normal quantile), f2 = −W0·f1 (VaR), f3 = VaR for cc
returns, f4 = Sharpe ratio with r_f = 0.03/12.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_est | μ̂, σ̂ (cc and simple) and their SEs | ch08:15-31 | `sp.sumstats` + arithmetic | `summarize` | ✅ |
| ex8_2_f | f1–f4 plug-in estimates | ch08:33-44 | arithmetic | arithmetic | ✅ |
| ex8_3_q | quantile estimates and asymptotic SEs/CIs at 5%, 1%, 0.1% | ch08:45-115 | arithmetic | arithmetic | ✅ |
| ex8_3_dm1 … ex8_3_dm4 | `car::deltaMethod` SEs of f1–f4 with a diagonal vcov | ch08:116-157 | `sp.nlcom` needs a fitted result: check whether it accepts a params/vcov pair; else the analytic gradient in NumPy (note) | `matrix b`, `matrix V`, `ereturn post b V`, `nlcom` | ✅ |
| ex8_5_jack_mu | jackknife SE of the mean (brute force) | ch08:158-236 | `sp.jackknife(df, statistic=lambda d: d.r.mean())` | `jackknife r(mean): summarize r` | ✅ |
| ex8_5_jack_f | jackknife of f1–f4 (`bootstrap::jackknife`) | ch08:237-255 | `sp.jackknife` | `jackknife` of each `nlcom`-free expression | ✅ |
| ex8_6_boot_mu, ex8_6_boot_sigma, ex8_6_boot_f1 … ex8_6_boot_f4 | bootstrap bias/SE of μ̂, σ̂, f1–f4, R = 999 | ch08:256-425 | `sp.bootstrap(df, statistic=..., n_boot=999, seed=...)` | resample with **indices drawn in Python** and exported; Stata loops (`mcrun.ado`) | ✅ if the same indices are used; otherwise 🎲 (`PARITY_MC`) |

§8.7 (Monte Carlo comparison of delta method, jackknife and bootstrap SEs) is optional and heavy
(simulations inside simulations): leave it under "Not covered" unless time allows.

### ch09_hypothesis_testing.py — hypothesis tests in the GWN model

Original code: `original/ch09-Hypothesis-Testing.R` (484 lines). Data: monthly cc returns of MSFT,
SBUX, S&P 500 (`Return.calculate(method="log")`), `1998-01::2012-05` (ch09:1-14).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_3_z | z-tests on a simulated sample (`set.seed(123)`, n = 60) | ch09:16-68 | `sp.ttest` | draws exported from Python; `ttest` | ✅ (book's own numbers differ: R draws) |
| ex9_3_t | exact t-tests with σ unknown, on the data | ch09:69-92 | `sp.ttest(df, y=..., mu=0)` | `ttest MSFT == 0` | ✅ |
| ex9_3_zasy | z-scores of μ̂, σ̂, ρ̂ | ch09:93-138 | arithmetic | arithmetic | ✅ |
| ex9_4_means | test of equal means MSFT vs SBUX | ch09:139-149 | arithmetic (also `sp.ttest(paired)` for comparison) | arithmetic / `ttest MSFT == SBUX` | ✅ |
| ex9_4_sharpe | test of equal Sharpe ratios (formula) | ch09:150-164 | arithmetic | arithmetic | ✅ |
| ex9_6_jb | skewness, excess kurtosis, JB by formula and `jarque.bera.test` | ch09:165-187 | `sp.sumstats` + arithmetic (no JB function) | `summarize, detail` + formula | ✅ |
| ex9_6_roll | 24-month rolling mean and sd of SBUX: min/max | ch09:188-212 | pandas rolling | Mata | ✅ scalars |
| ex9_9_boot | bootstrap tests in the end-of-chapter solutions (`boot`) | ch09:231-484 | `sp.bootstrap` | exported indices | ✅ / 🎲 as ch08 |

### ch12_portfolio_matrix_algebra.py — portfolio theory with matrix algebra

Original code: `original/ch12-Portfolio-Theory-with-Matrix-Algebra.R` (422 lines); the
IntroCompFinR functions in `original/IntroCompFinR/pkg/IntroCompFinR/R/` (`globalMin.portfolio.R`,
`tangency.portfolio.R`, `efficient.portfolio.R`, `efficient.frontier.R`). Data: the three-asset
example typed into the text (MSFT, NORD, SBUX), and `VanguardPrices` (§12.8, sample
`2010-1::2014-12`, annualised by ×12).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex12_1 | portfolio mean/variance/covariance in matrix form | ch12:7-66 | none (NumPy) | Mata | ✅ |
| ex12_2_gmv | global minimum variance portfolio (closed form) | ch12:67-92 | none | Mata `invsym` | ✅ |
| ex12_3_eff | efficient portfolio with target return | ch12:93-137 | none | Mata | ✅ |
| ex12_4_frontier | points of the frontier (convex combinations) | ch12:138-218 | none | Mata | ✅ (a few points) |
| ex12_5_tan | tangency portfolio (r_f given in the code) | ch12:219-260 | none | Mata | ✅ |
| ex12_6_large | covariance of 6 funds from 5 observations (singular) | ch12:261-279 | none | Mata | ✅ (rank) |
| ex12_8_vanguard | GMV, efficient and tangency portfolios of the six Vanguard funds | ch12:360-422 | none | Mata | ✅ |

### ch13–ch15 (optional)

- **ch13_no_short_sales.py** (`original/ch13-Portfolio-Theory-No-Shorts.R`, 515 lines): two-asset
  cases have closed forms (✅); the multi-asset GMV/efficient/tangency portfolios without short
  sales use `quadprog::solve.QP` (ch13:165-296) — no quadratic programming in StatsPAI or Stata's
  built-in commands ⛔. The bootstrap at ch13:372-515 uses `boot` (as ch08).
- **ch14_risk_budgeting.py** (`original/ch14-Risk-Budgeting.R`, 94 lines): marginal, component and
  percent contributions to σ and to normal VaR for typed-in μ and Σ — pure matrix algebra, ✅ with
  Mata. No StatsPAI function.
- **ch15_portfolio_statistics.py** (`original/ch15-Statistical-Analysis-of-Portfolios.R`, 394
  lines): estimation error of the frontier, GMV and Sharpe ratio by simulation and bootstrap
  (`set.seed`) — draw in Python and export, as ch08.

### ch16_single_index_model.py — the single index model

Original code: `original/ch16-Single-Index-Model.R` (122 lines) and the next edition's
`original/quarto/16-singleIndexModelEstimation-new.qmd` (least squares by `lm()`). Data: monthly
simple returns of BA, JWN, MSFT, SBUX and S&P 500, `1998-01::2012-05` (ch16:1-16), N = 172.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex16_4_beta | plug-in β̂ = cov/var, α̂, σ̂²_ε (divisor n−2), R² for 4 assets | ch16:97-122 | `sp.regress("BA ~ SP500", data=d)` (β̂, α̂ are the OLS coefficients; σ̂²_ε = RMSE²) | `regress BA SP500` | ✅ (4 regressions with SEs) |
| ex16_4_r2 | R² of each regression | ch16:118-122 | from the fit | `e(r2)` | ✅ |
| ex16_3_mc | Monte Carlo simulation of the SI model | ch16:79-96 | — | draws exported | optional |

## Book-specific pitfalls

- **Monthly prices.** `to.monthly(..., OHLC=FALSE)` keeps the *last trading day* of each month and
  labels it with `yearmon`. In pandas, resample the daily series to month end and take `.last()`;
  do not use calendar-month-end dates that are not trading days. Check N = 173 monthly prices and
  172 returns for `1998-01::2012-05`.
- **Return types.** `Return.calculate(method="simple")` (also spelled `"discrete"`) is `p/p.shift()-1`;
  `method="log"` is the log difference; the GWN chapters use `log(1 + simple)`, which is the same
  number.
- **Moments.** PerformanceAnalytics `skewness()` is the population moment ratio and `kurtosis()`
  defaults to *excess* kurtosis; Stata's `summarize, detail` and `sp.sumstats` give raw kurtosis
  (≈ 3 for a normal; checked for `sp.sumstats` on 1.47.0): subtract 3 on both sides.
  `tseries::jarque.bera.test` uses population moments.
- **Quantiles.** R's default `quantile()` is type 7 (linear interpolation). Stata's
  `summarize, detail`/`_pctile` use another definition; compute type 7 in Mata
  (`x[floor(h)] + (h-floor(h))*(x[floor(h)+1]-x[floor(h)])`, `h = (n-1)p+1`).
- **Variances.** R's `var`/`sd`/`cov` divide by n−1, as Stata's `summarize` and `correlate,
  covariance`; R's `acf()` divides by n, as Stata's `corrgram`.
- **Delta method.** `car::deltaMethod` takes the vcov as given; the book builds a *diagonal*
  vcov from the GWN formulas (`se.muhat^2`, `se.sigmahat^2`), not from an estimation. Post the
  same b and V in Stata (`ereturn post`) before `nlcom`.
- **Random numbers.** R's `set.seed()` draws cannot be reproduced in NumPy; draw in Python, write
  the draws (or bootstrap indices) to the cache, and let Stata read them.
- The `…2020` data sets in `zcf_data.py` are not used by the draft; keep the 2014 versions.

## StatsPAI gaps found while planning

- No portfolio functions (global minimum variance, efficient and tangency portfolios, efficient
  frontier, with or without short sales) — IntroCompFinR's `globalMin.portfolio()` etc.
- No quadratic-programming helper for the no-short-sales problems.
- No risk-budgeting helpers (marginal/component contributions to σ, VaR, ES).
- No Jarque–Bera test.
- Possibly: `sp.nlcom` on a user-supplied (b, V) pair, as R's `deltaMethod(theta, g, V)` and
  Stata's `ereturn post` + `nlcom` allow — check before filing.

## Suggested order

1. Data helper `zcffit.monthly()` and `write_csv()`; ch01, ch02 (S).
2. ch05, ch07 (S–M): `sp.sumstats`, `sp.corrgram`, `sp.xcorr`, `sp.ttest`.
3. ch16 (S): the natural StatsPAI regression example.
4. ch09 (M), ch08 (M): tests, delta method, jackknife, bootstrap with exported indices.
5. ch12, ch14 (S): matrix algebra checked in Mata.
6. ch13, ch15 (M, optional).
