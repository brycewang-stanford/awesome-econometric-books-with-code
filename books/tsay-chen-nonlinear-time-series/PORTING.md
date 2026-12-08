# Porting plan: Tsay and Chen, *Nonlinear Time Series Analysis*

Status: done (2026-12-08): 7 chapter scripts (Chapters 1–7) and their do-files, 46 results
checked against Stata 18: 44 ✅ · 1 ⚠️ · 1 ❌ (see [`parity/PARITY.md`](parity/PARITY.md) and the
[README](README.md)). Chapter 8 (sequential Monte Carlo) is not covered. Notes on StatsPAI:
[`StatsPAI问题汇总-tsay-chen-nonlinear-time-series-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-tsay-chen-nonlinear-time-series-done.md).

## Scope

- Book's code: [`original/rcommands_chN.txt`](original/), eight R sessions, most with printed
  output (3620 lines). Packages used: NTS, fNonlinear, TSA, MSwM, sm, np, KernSmooth, splines,
  wavelets, mda (`bruto`), gam, dr, nnet, deepnet, darch, MASS (`polr`), tree, glarma, fGarch,
  rugarch, dlm, HiddenMarkov, plus the book's own SMC code (ch8).
- Data module: [`nts_data.py`](nts_data.py), `read(name)` / `scan(name)` per chapter folder
  (`ch1/w-coilwti` vs `ch4/w-coilwti`); unpacked size 102 MB (Chapter 6 has two 1.7-million-row
  return files). File names in the code differ from the posted files (`Amzn.csv` = `AMZN`,
  `SP500.csv` = `sp500`, `SPY0717.dat` = `SPY0717`).
- Planned scripts: 7 chapter scripts (ch01–ch07), 55 example ids: 30 checkable against Stata
  (✅), 1 approximate (⚠️), 2 Monte Carlo (🎲), 22 not comparable (⛔). Several ✅ rows depend on
  data the module must first pin (R datasets, glarma). This is the least checkable of the
  time-series books: most methods (neural networks, wavelets, SIR, GLARMA, ACM, functional AR,
  SMC) have neither a StatsPAI nor a Stata counterpart.
- Out of scope: Chapter 8 (sequential Monte Carlo: the book's own particle filters, 1002 lines; no
  StatsPAI or Stata function; NumPy reimplementation would not be a StatsPAI port); data the code
  downloads live (`quantmod` IBM/MSFT prices in ch1); R's built-in data sets unless they can be
  pinned (`lynx`, `faithful` — see pitfalls); `ch6` mixed-frequency and dynamic-factor examples
  (custom `dlm` builds over 1.7 M rows; lines 160–343).

Helpers to copy (book-local `ntsfit.py` and `stata/`):

- `books/tsay-financial-data-r/`: `tsfit.py`, `stata/{ts_setup.do, parch.ado, pgjr.ado,
  parima.ado, pnum.ado, pall.ado}` — same author, same `read.table` conventions, GARCH parity
  options (`technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100)
  vce(oim)`; EGARCH `technique(bhhh 20 nr 200) difficult`).
- `books/shumway-stoffer-time-series/`: `ssfit.py`; its ch06 shows `sp.mswitch` vs `mswitch`
  (starts near StatsPAI's multistart maximum) and `sp.statespace` vs `sspace`.
- `books/the-effect/stata/mcrun.ado` for simulated data read from CSV.
- Stata reads data from CSV: add `write_csv()` to `nts_data.py` (`%.17g`).

## Chapter plan

Script numbers = book chapter numbers.

### ch01_nonlinearity.py — Why should we care about nonlinearity?

Original code: `rcommands_ch1.txt` (170 lines). Data: simulated `rnorm(300)` (seed 1);
`read("q-unrate")`; R's `lynx`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex1_1_bds_sim | BDS test on iid normals, m = 2, 3, four ε | ch1.txt:1-30 | `sp.bds(x, max_dim=3, epsilon=...)` | SSC `bdstest` not installed | ⛔ Stata; StatsPAI vs book only (NumPy draw ≠ R draw) |
| ex1_2_lb_returns | Ljung–Box of returns and squares (IBM/MSFT from quantmod) | ch1.txt:31-76 | `sp.ljungbox` | `wntestq` | ⛔ data not posted (live download) |
| ex1_3_archlm | Engle's LM test with m = 10 by `lm` + `anova` | ch1.txt:77-101 | `sp.regress` + F | `regress` + `test` | ⛔ data (msft not posted) — keep the code on `SPY0717` as a substitute ✅ if wanted |
| ex1_4_keenan_unrate | Keenan test on the unemployment rate | ch1.txt:110-118 | two-step OLS with `sp.regress` (no StatsPAI Keenan function) | two `regress` steps | ✅ (as an OLS F) |
| ex1_5_tsay_unrate | Tsay's F test (`Tsay.test`) | ch1.txt:119-128 | `sp.regress` with cross-product regressors | `regress` | ✅ (as an OLS F, order chosen by AIC in R: fix it) |
| ex1_6_lynx | Keenan, Tsay, `F.test` on log10(lynx) | ch1.txt:129-153 | as above | as above | ✅ if `lynx` is added to the data module (R datasets, 114 values); else ⛔ |
| ex1_7_thr_test | `thr.test(unrate, p=5, d=5)` and `tlrt` | ch1.txt:155-170 | no StatsPAI function | none | ⛔ |

### ch02_parametric.py — Univariate parametric nonlinear models

Original code: `rcommands_ch2.txt` (631 lines). Data: `copper1800t1996`,
`m-precipitationLondon`, `GDPC1`, `INDPRO`; simulated MS data.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1_copper_ar | `ar(copper, method="mle")` and `arima(12,0,0)` | ch2.txt:18-34 | `sp.arima(copper, order=(12,0,0))` | `arima copper, ar(1/12) $tight` | ✅ |
| ex2_2_copper_fixed | AR(12) with fixed zero coefficients | ch2.txt:35-48 | no subset lags in `sp.arima` | `arima copper, ar(<list>)` | ⛔ StatsPAI gap; Stata alone |
| ex2_3_copper_auto | `auto.arima`; ARMA(3,2) no mean; Ljung–Box | ch2.txt:49-83 | `sp.arima(auto=True)`; `sp.arima(order=(3,0,2), trend="n")`; `sp.ljungbox` | `arima copper, arima(3,0,2) noconstant`; `wntestq` | ✅ (ARMA(3,2)); ⚠️ auto order |
| ex2_4_copper_tar | `TSA::tar(copper, 12, 12, 1)` and `tar(copper, 2, 2, 1)` | ch2.txt:84-117 | `sp.threshold("y ~ L1 + L2", data=d, threshold="L1")` | `threshold copper, threshvar(L.copper) regionvars(L(1/2).copper)` | ✅ CLS estimates (TSA's default MAIC selects orders: compare the fixed-order fit) |
| ex2_5_precip_tests | Keenan, `thr.test` (d = 1, 4) | ch2.txt:118-133 | Keenan via `sp.regress`; thr.test ⛔ | `regress` | ✅ Keenan; ⛔ thr.test |
| ex2_6_precip_tar | TAR(4,4), d = 4 | ch2.txt:134-180 | `sp.threshold(..., threshold="L4")` | `threshold pr, threshvar(L4.pr) regionvars(L(1/4).pr)` | ✅ |
| ex2_7_ms_sim | `msmFit(k=2, p=1, sw all)` on simulated data | ch2.txt:181-242 | `sp.mswitch(x, states=2, model="ar", ar=1, switch_ar=True, switch_variance=True)` | `mswitch ar x, ar(1) arswitch varswitch` | 🎲 data (simulate in NumPy) / ✅ given the draw |
| ex2_8_ms_gdp3 | `msmFit(m1, k=3, p=3)` on GDP growth (`diff(log(GDPC1))`, 273 obs), constant, AR terms and variance all switching | ch2.txt:243-338 | `sp.mswitch(g, x=lags, states=3, model="dr", switch=[...], switch_variance=True, starts=..., seed=...)` | `mswitch dr g, states(3) switch(L(1/3).g) varswitch` with `from()` | ✅ (MSwM's `p=` adds lagged y as switching regressors: the dynamic-regression form, not Hamilton's mean-adjusted `mswitch ar`) |
| ex2_9_ms_gdp_ar3 | `msmFit` on an AR(3) `lm` with switching | ch2.txt:339-396 | as above, `model="dr"` with lagged regressors | `mswitch dr g, states(3) switch(L(1/3).g) varswitch` | ✅ |
| ex2_10_indpro_sarima | ARIMA(4,0,2)×(1,0,1)₁₂ for IP growth | ch2.txt:397-423 | `sp.arima(dip, order=(4,0,2), seasonal_order=(1,0,1,12))` | `arima dip, arima(4,0,2) sarima(1,0,1,12) $tight` | ✅ |
| ex2_11_lstar | `tsDyn::lstar(adip, m=8, mL=8, mH=8, thDelay=4)` | ch2.txt:424-486 | no StatsPAI STAR (could be written with `sp.nls`) | `nl` with a logistic transition | ✅ via `sp.nls` vs `nl` (logistic STAR with 17+2 parameters; start from tsDyn's printed values) |
| ex2_12_lm_lags | `lm(y ~ -1 + Z)` regressions of INDPRO with lags | ch2.txt:487-631 | `sp.regress` | `regress` | ✅ |

### ch03_nonparametric.py — Univariate nonparametric models

Original code: `rcommands_ch3.txt` (256 lines). Data: R's `faithful`; `q-unempdur`,
`SN_y_tot_V2.0`, `m-gmsp6708`, `m-riskfree3m-6708`, `GDPC1`, ECG (`wavelets` package data),
`w-gasoil-pc`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_faithful | lm and `sm.regression` | ch3.txt:2-23 | `sp.regress`; `sp.lpoly(degree=0/1, kernel="gaussian")` | `regress`; `lpoly` | ⛔ data unless `faithful` is pinned (R datasets) |
| ex3_2_unempdur_ar | AR(1) on Δ unemployment duration, no mean | ch3.txt:24-36 | `sp.arima(dy, order=(1,0,0), trend="n")` | `arima dy, ar(1) noconstant` | ✅ |
| ex3_3_lowess | `lowess(dy_t ~ dy_{t−1})` | ch3.txt:37 | no StatsPAI lowess | `lowess` (different iteration defaults) | ⛔ StatsPAI gap |
| ex3_4_npreg | `np::npreg` local-constant regression with CV bandwidth | ch3.txt:41-56 | `sp.lpoly(degree=0)` with a given bandwidth (no LS-CV) | `npregress kernel dy L.dy, estimator(constant)` | ⚠️ bandwidth selection differs; ✅ at a fixed bandwidth |
| ex3_5_locpoly | `KernSmooth::locpoly` degree 0, 1, 2, bandwidth 0.5·sd on sunspots | ch3.txt:66-85 | `sp.lpoly(d, y="y", x="x", degree=k, kernel="gaussian", bandwidth=0.5*s)` | `lpoly y x, degree(k) kernel(gaussian) bwidth(h)` | ✅ (locpoly's binned grid: compare at common grid points; small differences from binning) |
| ex3_6_spline | `smooth.spline(df=2..5)`; CV spline on GDP | ch3.txt:89-138 | `sp.gam("y ~ s(x)", ...)` is P-spline/REML, not R's smoothing spline | none | ⛔ |
| ex3_7_bs | lm of GM on S&P returns with a cubic B-spline basis | ch3.txt:106-118 | `sp.regress` on a B-spline basis built with `patsy.bs` (same knots as R's `bs`, df default) | `regress` on `bspline`/`mkspline`-built basis (same knots) | ✅ (fitted values; basis built in Python and exported) |
| ex3_8_wavelet | Haar DWT of ECG | ch3.txt:140-175 | none | none | ⛔ |
| ex3_9_bruto | `mda::bruto` additive model | ch3.txt:176-183 | none | none | ⛔ |
| ex3_10_gam | `gam` with `s(x, 4)` terms on gasoline/oil weekly changes; lm comparison | ch3.txt:184-215 | `sp.regress` (linear) ✅; `sp.gam` (mgcv-like P-splines ≠ `gam::s` backfitting) | `regress`; no GAM in Stata | ✅ lm; ⛔ gam |
| ex3_11_sir | sliced inverse regression (`dr`) | ch3.txt:216-256 | none | none | ⛔ |

### ch04_ml_trees.py — Neural networks, deep learning and tree-based methods

Original code: `rcommands_ch4.txt` (437 lines). Data: `ch4/w-coilwti`, `AMZN`, `GSPC`,
`taq-wba-cpch-feb06-2017`, `GDPC1`, `d-Beijing-1317`, `d-Shanghai-1317`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_oil_lm | linear AR model for oil price changes, MSE/MAE | ch4.txt:2-11 | `sp.regress("y ~ 0 + ...", d)` | `regress ..., noconstant` | ✅ |
| ex4_2_nnet | `nnet`, `deepnet`, `darch` networks | ch4.txt:12-70, 157-200 | none | none | ⛔ (random weights, no counterpart) |
| ex4_3_polr | ordered probit of price-change categories on lagged TAQ variables (`MASS::polr`, probit) | ch4.txt:71-156 | `sp.oprobit("y ~ ...", d)` | `oprobit y ...` | ✅ (polr's intercepts ζ = Stata cuts; slope signs equal) |
| ex4_4_tree_gdp | regression tree for GDP growth (`tree`) | ch4.txt:204-240 | `sp.ctree` is conditional inference, not CART | none | ⛔ |
| ex4_5_pm25_lm | linear model for PM2.5 with lags; Ljung–Box (400) | ch4.txt:241-275 | `sp.regress`; `sp.ljungbox(lags=400)` | `regress`; `wntestq e, lags(400)` | ✅ |
| ex4_6_pm25_tree | tree, CV pruning, MAE | ch4.txt:276-437 | none (CART) | none | ⛔ |

### ch05_nongaussian.py — Analysis of non-Gaussian time series

Original code: `rcommands_ch5.txt` (382 lines). Data: glarma's `Asthma` (R package data, not
posted), `taq-JBES2011`; `spy` is not created in this file — it is the SPY log return series of
Chapter 1 (`read("SPY0717")`, `diff(log(price))`); `sundaydemand` comes from the functional-AR
code's own data (not posted).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_asthma_lm | lm of asthma counts on seasonal regressors | ch5.txt:1-33 | `sp.regress` | `regress` | ⛔ data (glarma package data not in the module; add it pinned from CRAN glarma to make it ✅) |
| ex5_2_asthma_arima | seasonal MA(1)₇ with regressors, no mean | ch5.txt:34-50 | `sp.arima(z, order=(0,0,0), seasonal_order=(0,0,1,7), exog=X, trend="n")` | `arima z X..., mma(1,7) noconstant` | ⛔ data, as ex5_1_asthma_lm |
| ex5_3_glarma | GLARMA negative binomial | ch5.txt:51-100 | none | none | ⛔ |
| ex5_4_acm | autoregressive conditional mean models for counts (`ACMx`) | ch5.txt:101-113 | none | none | ⛔ |
| ex5_5_spy_garch_n | GARCH(1,1), normal, on SPY returns | ch5.txt:114-136 | `sp.garch(spy, p=1, q=1, vce="oim")` (returns ×100) | `arch spy, arch(1) garch(1) $tight` | ✅ (fGarch presample: book differs in the 3rd–4th digit) |
| ex5_6_spy_garch_t | GARCH(1,1), Student t | ch5.txt:137-161 | `sp.garch(..., dist="t")` | `arch ..., distribution(t)` | ✅ |
| ex5_7_spy_garch_sstd | skew-t GARCH, and with leverage (APARCH-type) | ch5.txt:162-223 | no skew-t, no APARCH | no skew-t in `arch` | ⛔ |
| ex5_8_spy_egarch | rugarch eGARCH(1,1) | ch5.txt:224-272 | `sp.garch(model="egarch")` | `arch spy, earch(1) egarch(1) technique(bhhh 20 nr 200) difficult` | ✅ StatsPAI vs Stata (rugarch's EGARCH parameterisation differs from Stata's: map before quoting the book) |
| ex5_9_fts | functional AR (`est_cfar`, sundaydemand) | ch5.txt:273-382 | none | none | ⛔ |

### ch06_state_space.py — State space models

Original code: `rcommands_ch6.txt` (343 lines). Data: simulated tracking (ch6.txt:1-48);
`data_example6_2_FF_example` (Fama–French, monthly 1946–2010).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1_track | linear tracking model: Kalman filter, smoother, `dlmMLE` of (q, r) on simulated data | ch6.txt:1-48 | `sp.kalman_filter(...)`; `sp.statespace(y, build, start)` | `sspace` with the same matrices | 🎲 data / ✅ given the draw |
| ex6_2_ff_ols | full-sample Fama–French regression | ch6.txt:69-92 | `sp.regress("y ~ x1 + x2 + x3 + x4", d)` | `regress y x1-x4` | ✅ |
| ex6_2_rolling | 3-year rolling regressions (by year) | ch6.txt:93-104 | `sp.rolling("y ~ ...", d, window=36, step=12)` | `rolling _b, window(36) ...` (step by 12: loop of `regress if`) | ✅ |
| ex6_2_tvbeta | time-varying-beta model by `dlmMLE` (random-walk coefficients) and smoothed betas | ch6.txt:105-160 | `sp.statespace(y, build, start)` (regression with random-walk states) | `sspace` with time-varying observation loadings is not allowed; use Mata Kalman filter, or `ucm` (no) | ✅ StatsPAI vs Mata likelihood at the same parameters; ⚠️ MLE |
| ex6_3_mixed | mixed-frequency and dynamic factor models (`buildMixedFreqSeq4`, `buildDFM3`) | ch6.txt:160-343 | none ready (custom build) | `dfactor` for the DFM part | ⛔ (out of scope) |

### ch07_nonlinear_ss.py — Nonlinear state space models

Original code: `rcommands_ch7.txt` (399 lines). Data: simulated passive sonar; `sp500`
(monthly S&P returns); `FF_example`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_ekf | extended Kalman filter for the sonar tracking model | ch7.txt:1-196 | none (EKF) | none | ⛔ |
| ex7_2_hmm3 | 3-regime Gaussian HMM (`dthmm` + `BaumWelch`) of S&P returns | ch7.txt:197-231 | `sp.mswitch(sp, states=3, model="dr", switch_variance=True)` | `mswitch dr sp, states(3) varswitch` | ✅ (EM vs Newton: compare at the maximum; start Stata near StatsPAI's estimate) |
| ex7_3_hmm2 | 2-regime HMM | ch7.txt:232-283 | `sp.mswitch(states=2, ...)` | `mswitch dr sp, varswitch` | ✅ |
| ex7_4_hmm_other | further HMM fits (`out4`) | ch7.txt:284-307 | as above | as above | ✅ |
| ex7_5_ff_hmm | regime-switching Fama–French regression (HMM on regression coefficients) | ch7.txt:308-399 | `sp.mswitch(y, x=X, states=k, model="dr", switch=[...], switch_variance=True)` | `mswitch dr y, states(k) switch(x1-x4) varswitch` | ✅ (HiddenMarkov's custom regression density: check the model matches) |

## Book-specific pitfalls

- **R built-in data.** `lynx` (ch1) and `faithful` (ch3) are in R's base `datasets` package and
  `Asthma` (ch5) is glarma package data; the data module fetches none of them. To make those rows
  checkable, add them to `nts_data.py` pinned (glarma from the GitHub mirror of CRAN at a release
  tag; `lynx`/`faithful` from the R sources at a release tag) and record the URLs; otherwise keep
  the rows ⛔.
- **Live downloads.** ch1 uses `quantmod::getSymbols` (IBM, MSFT): not posted, not reproducible.
- **Simulated data.** The book seeds R's RNG (`set.seed(1)` etc.). Draw in NumPy, write CSV, read
  in Stata; book numbers will not be reproduced.
- **TSA `tar`** chooses AR orders by MAIC by default and uses the CLS threshold from a trimmed
  grid; `sp.threshold` and Stata `threshold` fit the same regressors in both regimes. Compare the
  fixed-order CLS fit.
- **MSwM model form.** `msmFit` on an `lm` with lagged y is the dynamic-regression form (Stata
  `mswitch dr` with lags in `switch()`), not Hamilton's mean-adjusted `mswitch ar`. Choose the Stata
  model that matches; check the log likelihood first. Give Stata `from()` values near StatsPAI's
  maximum (3-state models have many local maxima).
- **GARCH.** fGarch and rugarch differ from Stata in the presample; compare StatsPAI with Stata and
  quote the book. Multiply returns by 100 (the `sp.garch` SE problem with tiny ω).
- **Large files.** `returns2012_cleaned` / `returns2013_cleaned` (1.7 M rows each) are only for the
  out-of-scope Chapter 6 mixed-frequency part: do not read them in CI.
- **SSC packages:** `bdstest` is not installed; no SSC package is needed for the ✅ rows.

## StatsPAI gaps found while planning

- No nonlinearity tests: Keenan, Tsay F, `F.test`, `thr.test`, `tlrt`, PRnd (only `sp.bds`).
- `sp.arima`: no subset lags / fixed coefficients.
- No smooth-transition (STAR/LSTAR) model; no TAR with different orders per regime or MAIC order
  selection.
- No lowess / loess; no R-style smoothing spline (`smooth.spline`); no LS-CV bandwidth for
  local-constant regression; no wavelets, `bruto`, SIR.
- No neural networks and no CART regression trees (only `sp.ctree`).
- No GLARMA or autoregressive conditional mean count models; no functional AR.
- `sp.garch`: no skew-t, no APARCH/leverage power term.
- No extended Kalman filter; no time-varying-loading state-space helper (custom `build` needed);
  no sequential Monte Carlo / particle filter.

## Suggested order

1. `ch02_parametric.py` (M): ARIMA, threshold, Markov switching — most ✅ rows.
2. `ch05_nongaussian.py` (S): GARCH rows (after pinning `Asthma` if wanted).
3. `ch07_nonlinear_ss.py` (M): HMM via `mswitch`.
4. `ch04_ml_trees.py` (S): lm and ordered probit.
5. `ch06_state_space.py` (M): rolling and time-varying betas.
6. `ch01_nonlinearity.py` (S), `ch03_nonparametric.py` (M).
