# Porting plan: Cryer and Chan, *Time Series Analysis with Applications in R*

Status: **done** (2026-12-08; refreshed for StatsPAI 1.62.0 on 2026-12-25). 12 chapter scripts
(ch03, ch05–ch15) and their do-files, 147 results: 145 ✅ (two GARCH fits against R), 2 ⚠️, no ❌, no 🎲. See
[`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md). Deviations from the plan below:

- Example ids follow the book's exhibit numbers and differ from the planned ids; there are more
  of them, since each ACF, test and forecast is its own id.
- R's simulated series are redrawn with NumPy and passed to Stata through `<cache>/sim/`.
- The hare ACF/PACF use 12 lags (Stata's `pac` limit at n = 31); the ADF tests use fixed lags
  0 and 8; the TAR threshold search uses 20% trimming (Stata refuses 10% and 15%); the 48-step
  CO₂ forecasts compare point forecasts only.
- With StatsPAI 1.48.0 these are covered and checked: subset ARMA (lag lists), CSS
  (`method="css"` / `"condition"`, Stata `arima, condition`), `ar()` (`sp.ar_yw`), `BoxCox.ar`
  (`sp.boxcox_ar`, so Chapter 5 has a script), the Bartlett bands (`sp.corrgram(se=True)`),
  `ARMAacf` / `ARMAspec` (`estat acplot`, `psdensity`), the flat Daniell kernel, Tsay's test,
  TAR with unequal orders (`sp.threshold(regime=)`), the SAS AR(1)–GARCH(3,1) with a regressor
  in the mean, and GARCH without sign restrictions (`constraints="positive_variance"`).
- Still not covered: `armasubsets`, `arimax`, `detectAO`/`detectIO`, `arima.boot`, `tlrt`, the
  MAIC order selection and the skeletons, simulations and forecasts of `tar()` (no StatsPAI
  function), and `eacf` (`sp.eacf` exists, Stata has no counterpart).

Cryer and Chan (2nd ed., Springer, 2008) teach ARIMA modelling, regression
with ARMA errors, GARCH, spectral analysis and threshold models with the R package TSA; the port
covers the numeric results of `chap3.R`–`chap15.R`.

## Scope

- Book's code: [`original/chapN.R`](original/), 15 R scripts (1918 lines) that reproduce the
  book's exhibits; the functions come from the CRAN package TSA (not copied).
- Data module: [`tsa_data.py`](tsa_data.py), `read(name)` for the 53 TSA data sets plus `hkrate`;
  ts objects keep R's time (index `time`, `df.attrs["frequency"]`).
- Planned scripts: 12 chapter scripts (ch03, ch05–ch15), 74 example ids: 50 checkable against
  Stata (✅), 2 approximate (⚠️), 5 Monte Carlo (🎲), 17 not comparable (⛔).
- Out of scope: `chap1.R`, `chap2.R`, `chap4.R` (plots and simulated paths only: no estimates);
  every `plot`, `win.graph`, `qqnorm` line; Exhibit numbers that only show a figure.

Helpers to copy (book-local `tsafit.py` and `stata/`):

- `books/shumway-stoffer-time-series/ssfit.py` (`Fit`, `scalars`, `acf_fit`, `ccf_fit`,
  `arima_fit`, `spec_fit`) and `stata/{pacf.ado, pccf.ado, parima.ado, pall.ado, pmatrix.ado,
  pnum.ado, ss_setup.do, ss_mvspec.do}`. The R command map there applies unchanged: `acf` →
  `sp.corrgram(x, lags)["AC"]` vs `corrgram`; `pacf` → `sp.corrgram(pac="yw")` vs `pacf.ado`;
  `ccf` → `sp.xcorr` vs `pccf.ado` (R's lag sign); `arima` → `sp.arima` vs `arima`; `spec` →
  `sp.periodogram` vs the Mata port of `mvspec`.
- `books/tsay-financial-data-r/stata/{parch.ado, ts_setup.do}` for GARCH and the tight optimizer
  global (`technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100)
  vce(oim)`).
- Stata reads the data from CSV: add `write_csv()` to `tsa_data.py` (`%.17g`, with `time`).

## Chapter plan

Script numbers = book chapter numbers = `chapN.R`.

### ch03_trends.py — Trends

Original code: `chap3.R` (86 lines). Data: `read("rwalk")` (60), `read("tempdub")` (144, monthly).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_rwalk | linear trend of the random walk (Exhibit 3.1) | chap3.R:3-5 | `sp.regress("rwalk ~ t", d)` | `regress rwalk t` | ✅ |
| ex3_3_month | seasonal means, no intercept (Exh. 3.3) | chap3.R:15-20 | `sp.regress("y ~ 0 + C(month)", d)` | `regress y ibn.month, noconstant` | ✅ |
| ex3_4_month | seasonal means with intercept (Jan base) (Exh. 3.4) | chap3.R:22-24 | `sp.regress("y ~ C(month)", d)` | `regress y i.month` | ✅ |
| ex3_5_cos | cosine trend, `harmonic(tempdub,1)` (Exh. 3.5) | chap3.R:27-30 | `sp.regress("y ~ cos1 + sin1", d)` (`sp.fourier_terms` or NumPy cos/sin of 2πt) | `regress y c1 s1` | ✅ |
| ex3_1_rstud_acf | ACF of studentized residuals (Exh. 3.12–3.13) | chap3.R:66-81 | `sp.corrgram` on residuals (check that StatsPAI returns studentized residuals; else compute) | `predict r, rstudent`; `corrgram r` | ✅ |

### ch05_nonstationary.py — Models for nonstationary series

Original code: `chap5.R` (47 lines). Data: `oil.price`, `explode.s`, `ima22.s`, `electricity`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_11_boxcox | `BoxCox.ar(electricity)`: profile likelihood of λ for an AR model | chap5.R:43 | `sp.boxcox_lambda` exists but profiles a regression, not an AR likelihood (check) | `boxcox` is for regression | ⛔ document |

### ch06_specification.py — Model specification

Original code: `chap6.R` (191 lines). Data: `ma1.1.s`, `ma1.2.s`, `ma2.s`, `ar1.s`, `ar2.s`,
`arma11.s`, `oil.price`, `rwalk`, `larain`, `color`, `hare`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1_acf_sim | sample ACF of `ma1.1.s`, `ma1.2.s`, `ma2.s`, `ar1.s`, `ar2.s`, `arma11.s` | chap6.R:4-51 | `sp.corrgram(x, lags=20)["AC"]` | `corrgram x, lags(20)` | ✅ |
| ex6_2_pacf_sim | sample PACF of `ar1.s`, `ar2.s`, `arma11.s` | chap6.R:37-54 | `sp.corrgram(x, lags=20, pac="yw")["PAC"]` | `pacf.ado` (Yule–Walker, R's convention) | ✅ |
| ex6_3_ma_band | `ci.type="ma"` bands (Bartlett) | chap6.R:18, 29 | `sp.corrgram` returns Bartlett se (check column) | `corrgram` SE (Bartlett) | ✅ |
| ex6_17_eacf | extended ACF table | chap6.R:57-62 | no StatsPAI function | no Stata command | ⛔ |
| ex6_4_oil_acf | ACF of oil price and of Δlog | chap6.R:65-79 | `sp.corrgram` | `corrgram` | ✅ |
| ex6_5_ar_rwalk | `ar(diff(rwalk))` AIC order and Yule–Walker coefficients | chap6.R:93 | `sp.corrgram(pac="yw")` gives the YW PACF only; AIC order selection by YW is a gap | Mata Durbin–Levinson | ⛔ StatsPAI gap (YW AR fit) |
| ex6_6_adf_rwalk | `ADF.test` (uroot), k = 0..8 and k = 0, ± trend | chap6.R:97-129 | `sp.unitroot(x, test="adf", trend="c"/"ct", lags=k)` | `dfuller x, lags(k)` / `dfuller x, trend lags(k)` | ✅ (fixed k; the book's "mode" lag selection is uroot-specific: use the lag it reports) |
| ex6_7_armasubsets | best subset ARMA (`armasubsets`) | chap6.R:134 | no StatsPAI function | no Stata command | ⛔ |
| ex6_8_larain_acf | ACF of log(larain), color, sqrt(hare) | chap6.R:150-191 | `sp.corrgram` | `corrgram` | ✅ |

### ch07_estimation.py — Parameter estimation

Original code: `chap7.R` (145 lines). Data: `ma1.1.s`, `ma1.2.s`, `ar1.s`, `ar1.2.s`, `ar2.s`,
`arma11.s`, `color`, `hare`, `oil.price`; `ma1.3.s`, `ma1.4.s` are simulated (`arima.sim`, no seed).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_mom_ma1 | method-of-moments MA(1) from r₁ | chap7.R:5-20 | NumPy from `sp.corrgram` r₁ | `corrgram` r₁, `display` | ✅ (simulated `ma1.3.s`/`ma1.4.s`: draw in NumPy → CSV) |
| ex7_2_yw | `ar(..., method="yw")` for ar1.s, ar1.2.s, ar2.s, color | chap7.R:23-63 | `sp.corrgram(pac="yw")` gives φ̂ for AR(1) only; AR(2) YW is a gap | Mata solve of the YW equations | ✅ AR(1); ⛔ AR(2) via StatsPAI |
| ex7_3_ols | `ar(..., method="ols")` | chap7.R:34-64 | `sp.regress("x ~ L_x", d)` (R's `ar.ols` demeans first: regress the demeaned series) | `regress x L.x` | ✅ (intercept convention: note) |
| ex7_4_mle | `ar(..., method="mle")` | chap7.R:35-65 | `sp.arima(x, order=(p,0,0))` | `arima x, ar(1/p) $tight` | ✅ (R's `ar.mle` uses a different variance divisor) |
| ex7_5_css | `arima(method="CSS")` for arma11.s, oil (0,1,1), ma1.4.s | chap7.R:22, 52, 74 | no pure CSS in `sp.arima` (`method="css_ml"` refines by ML) | `arima ..., condition` (conditional ML = CSS) | ⛔ StatsPAI gap; Stata ✅ alone |
| ex7_6_ml | `arima(method="ML")` arma11.s, log(oil) IMA(1,1) | chap7.R:53, 75 | `sp.arima(x, order=(1,0,1))`, `order=(0,1,1)` | `arima x, arima(1,0,1) $tight`; `arima D.lo, ma(1) noconstant` | ✅ (MA sign: R uses +θ, the book −θ; Stata +) |
| ex7_7_hare_ar3 | `arima(sqrt(hare), c(3,0,0))` | chap7.R:70, 79 | `sp.arima(np.sqrt(hare), order=(3,0,0))` | `arima sh, ar(1/3) $tight` | ✅ |
| ex7_8_boot | `arima.boot` bootstrap of the hare AR(3) | chap7.R:80-145 | `sp.bootstrap_series` (check what it resamples) + `sp.arima` | Stata reads the bootstrap series from CSV and loops `arima` (`mcrun.ado`) | 🎲 |

### ch08_diagnostics.py — Model diagnostics

Original code: `chap8.R` (79 lines). Data: `color`, `hare`, `oil.price`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_color_ar1 | AR(1) for color | chap8.R:6-8 | `sp.arima(color, order=(1,0,0))` | `arima color, ar(1) $tight` | ✅ |
| ex8_2_hare_fixed | AR(3) with φ₂ fixed at 0 | chap8.R:18 | no subset/fixed lags in `sp.arima` | `arima sh, ar(1 3)` | ⛔ StatsPAI gap; Stata alone |
| ex8_3_oil_ima | IMA(1,1) for log(oil) | chap8.R:31 | `sp.arima(lo, order=(0,1,1))` | `arima D.lo, ma(1) noconstant` | ✅ |
| ex8_4_resid_acf | residual ACF of color AR(1), hare AR(2) | chap8.R:50-58 | `sp.corrgram(res.resid)` | `predict e, residuals`; `corrgram e` | ✅ |
| ex8_5_lb | Ljung–Box from `tsdiag` (df = K − p − q) | chap8.R:6-60 | `sp.ljungbox(resid, lags=K, model_df=p+q)` | `wntestq e, lags(K)` (df not adjusted: compute the p-value with K−p−q) | ✅ |
| ex8_6_overfit | overfitting color with AR(2), ARMA(1,1), ARMA(2,1) | chap8.R:70-79 | `sp.arima` | `arima` | ✅ |

### ch09_forecasting.py — Forecasting

Original code: `chap9.R` (47 lines). Data: `color`, `tempdub`, `hare`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_color_fc | AR(1) forecasts and limits | chap9.R:6-12, 35-41 | `res.forecast(h)` | `arima ...`; `predict f, y dynamic(...)`, `predict mse, mse dynamic(...)` | ✅ |
| ex9_2_tempdub_xreg | regression on harmonics with white-noise errors via `arima(xreg=)` and forecasts | chap9.R:13-30 | `sp.arima(y, order=(0,0,0), exog=har)` | `arima y c1 s1` | ✅ |
| ex9_3_hare_fc | sqrt(hare) AR(3) forecasts | chap9.R:43-47 | `res.forecast(h)` | `predict, dynamic()` | ✅ |

### ch10_seasonal.py — Seasonal models

Original code: `chap10.R` (138 lines). Data: `read("co2")` (132, monthly 1994–2004).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_1_acf | ACF of co2, Δco2, ΔΔ₁₂co2 (36 lags) | chap10.R:66-90 | `sp.corrgram` | `corrgram` | ✅ |
| ex10_2_m1 | ARIMA(0,1,1)×(0,1,1)₁₂ (Exh. 10.9) | chap10.R:92 | `sp.arima(co2, order=(0,1,1), seasonal_order=(0,1,1,12))` | `arima co2, arima(0,1,1) sarima(0,1,1,12) noconstant $tight` | ✅ |
| ex10_3_m1_lb | residual ACF and Ljung–Box | chap10.R:96-110 | `sp.ljungbox(resid, lags=24, model_df=2)` | `wntestq` | ✅ |
| ex10_4_m2 | ARIMA(0,1,2)×(0,1,1)₁₂ overfit (Exh. 10.15) | chap10.R:124 | `sp.arima(..., order=(0,1,2), ...)` | `arima co2, arima(0,1,2) sarima(0,1,1,12) noconstant` | ✅ |
| ex10_5_fc | forecasts 24 and 48 months ahead | chap10.R:128-138 | `res.forecast(48)` | `predict, dynamic(tm(2005m1))` and `mse` | ✅ |
| ex10_6_acf_theory | theoretical seasonal ACFs (`ARMAacf`) | chap10.R:23-60 | no StatsPAI function | none | ⛔ |

### ch11_intervention.py — Time series regression models

Original code: `chap11.R` (220 lines). Data: `airmiles`, `co2`, `milk`, `electricity`,
`bluebird`, `boardings`; simulated series (`set.seed(12345)` at line 91).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex11_1_airmiles | `arimax` with transfer functions (9/11 intervention, pulse + decay) | chap11.R:13-17 | no transfer-function ARIMA | none (`arima` has no rational transfer function) | ⛔ |
| ex11_2_ao_detect | `detectAO`/`detectIO` | chap11.R:55-80 | no StatsPAI function | none | ⛔ |
| ex11_3_ao_xreg | AR(1)/ARMA(1,1) with an AO dummy as `xreg` | chap11.R:58, 64 | `sp.arima(y, order=(1,0,0), exog=ao)` | `arima y ao, ar(1) $tight` | ✅ (y simulated in the script: draw in NumPy → CSV) |
| ex11_4_co2_io | co2 SARIMA with an IO effect (`arimax` with `io=`) | chap11.R:81-84 | no StatsPAI function | none | ⛔ |
| ex11_5_ccf_sim | spurious CCF of simulated X, Y | chap11.R:89-115 | `sp.xcorr` | `pccf.ado` | 🎲 (NumPy draws) |
| ex11_6_prewhiten | prewhitened CCF of milk/electricity and bluebird | chap11.R:118-148 | AR fit with `sp.arima`, filter in NumPy, then `sp.xcorr` | `arima`, `predict` residual filter, `pccf.ado` | ✅ (R's `prewhiten` fits `ar()` by AIC/YW: fix the AR order to the one R picks) |
| ex11_7_bluebird_lm | `lm(sales ~ price)` and residual ACF/PACF | chap11.R:155-163 | `sp.regress("sales ~ price", d)` | `regress sales price` | ✅ |
| ex11_8_bluebird_arima | regression with ARMA(1,4) errors | chap11.R:168 | `sp.arima(sales, order=(1,0,4), exog=price)` | `arima sales price, ar(1) ma(1/4) $tight` | ✅ |
| ex11_9_bluebird_fixed | the same with θ₁ = θ₃ = 0 fixed | chap11.R:172-180 | no subset lags in `sp.arima` | `arima sales price, ar(1) ma(2 4)` | ⛔ StatsPAI gap |
| ex11_10_boardings | SARIMA(1,0,0)×(1,0,0)₁₂ with log price | chap11.R:193-197 | `sp.arima(lb, order=(1,0,0), seasonal_order=(1,0,0,12), exog=lp)` | `arima lb lp, ar(1) sar(1,12)` | ✅ |
| ex11_11_boardings_m2 | ARMA(1,3) with fixed θ₁ = θ₂ = 0 and an outlier | chap11.R:200-203 | subset lags: gap | `arima lb lp outlier, ar(1) ma(3) sar(1,12)` | ⛔ StatsPAI gap |

### ch12_garch.py — Heteroscedasticity models

Original code: `chap12.R` (184 lines). Data: `read("CREF")` → `r.cref = 100*diff(log(CREF))`;
`usd.hkd`, `hkrate`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex12_1_cref_acf | ACF/PACF of r, abs(r), r² | chap12.R:23-38 | `sp.corrgram` | `corrgram` | ✅ |
| ex12_2_mcleodli | McLeod–Li test (Ljung–Box on r²), lags 1..24 | chap12.R:42 | `sp.ljungbox(r**2, lags=range(1,25))` | `wntestq r2, lags(k)` loop | ✅ |
| ex12_3_jb | skewness, kurtosis, JB | chap12.R:49-59 | NumPy / `sp.sumstats` | `summarize r, detail`; `sktest` is different — compute JB from r(skewness), r(kurtosis) | ✅ scalar |
| ex12_4_garch_sim | `garch.sim` paths and their ACFs, `eacf` | chap12.R:64-100 | NumPy simulation; `sp.corrgram` | Stata reads draws | 🎲 (eacf ⛔) |
| ex12_5_garch_sim_fit | `tseries::garch` (2,2) and (1,1) on the simulated path | chap12.R:103-108 | `sp.garch(x, p=1, q=1, mean=False)` | `arch x, noconstant arch(1) garch(1)` | ✅ on shared draws |
| ex12_6_cref_garch11 | GARCH(1,1) on r.cref, zero mean (`tseries::garch`) | chap12.R:111 | `sp.garch(r, p=1, q=1, mean=False, vce="oim")` | `arch r, noconstant arch(1) garch(1) $tight` | ✅ (StatsPAI vs Stata; tseries uses a different presample and OPG SEs, so the book's numbers differ in the 3rd digit) |
| ex12_7_cref_gbox | generalized portmanteau on squared / absolute standardized residuals | chap12.R:122-142 | `sp.ljungbox(z**2, lags=..., model_df=...)` | `wntestq` on `predict, variance` standardised residuals | ✅ (statistic; `gBox`'s df adjustment differs — note) |
| ex12_8_cref_garch12 | GARCH(1,2) | chap12.R:133 | `sp.garch(r, p=2, q=1, mean=False)` (tseries `order=c(p,q)` = (GARCH, ARCH) — map carefully) | `arch r, noconstant arch(1) garch(1/2)` | ✅ |
| ex12_9_normality | Shapiro–Wilk and JB of the standardized residuals | chap12.R:145-146 | `scipy.stats.shapiro`; JB NumPy | `swilk z` (Stata's W differs slightly from R's for n>2000: note) | ✅ |
| ex12_10_hk_ar1_outlier | AR(1) with an outlier dummy, McLeod–Li | chap12.R:150-163 | `sp.arima(hkrate, order=(1,0,0), exog=outlier1)`; `sp.ljungbox` on e² | `arima hkrate outlier1, ar(1)`; `wntestq` | ✅ |
| ex12_11_hk_sas | SAS `proc autoreg` AR(1)+GARCH(3,1) | chap12.R:171-184 | `sp.garch` cannot take the outlier regressor in the mean | `arch hkrate outlier1, noconstant ar(1) arch(1/3) garch(1)` | ⛔ StatsPAI gap (mean regressors); Stata alone |

### ch13_spectral.py — Introduction to spectral analysis

Original code: `chap13.R` (174 lines). Data: simulated cosines, `star`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_1_pgram | `periodogram(y)` (TSA: no taper, no detrend) for the simulated sum of cosines and `star` | chap13.R:23-51 | `sp.periodogram(x, method="raw", taper=0, detrend=None)` (check the no-detrend value) | Mata port `ss_mvspec.do` with taper 0; or `pergram` after rescaling | ✅ |
| ex13_2_armaspec | theoretical ARMA spectra (`ARMAspec`) | chap13.R:67-113 | no StatsPAI function | none | ⛔ |
| ex13_3_spec_mc | MC of spectral estimates (means, variances, correlations) | chap13.R:130-174 | NumPy loop with `sp.periodogram` | Mata loop over the same draws | 🎲 |

### ch14_spectral_estimation.py — Estimating the spectrum

Original code: `chap14.R` (257 lines). Data: simulated AR series; `star`, `robot`, `flow`, `milk`,
`euph`, `tbone`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex14_1_daniell | `spec(kernel=kernel("daniell", m))` (flat Daniell, m = 5, 15) | chap14.R:9-41 | `sp.periodogram` offers modified Daniell only | Mata port (weights 1/(2m+1)) | ⛔ StatsPAI gap |
| ex14_2_spans | `spec(spans=...)` (modified Daniell) for robot/flow/milk/euph/star | chap14.R:45, 127-170 and the data examples to line 257 | `sp.periodogram(x, method="smoothed", spans=s, taper=0.1, fast=True)` | Mata port `ss_mvspec.do` | ✅ (TSA's `spec` defaults: `taper=0`, `detrend=FALSE`, `demean=TRUE` — not R's `spectrum` defaults; pass them) |
| ex14_3_taper | `spec.taper(p=.1, .5)` and tapered star spectra | chap14.R:83-104 | `sp.periodogram(taper=p)` | Mata port | ✅ |
| ex14_4_ar_spec | `spec(method="ar")` (AIC-chosen YW AR spectrum) | chap14.R:115, 138 | `sp.periodogram(method="ar", order=p)` with R's chosen p | Mata from `arima`/YW coefficients | ✅ with fixed p (AIC choice: note) |
| ex14_5_ci | confidence limits of the smoothed spectrum (df from the kernel) | chap14.R:104 | from `sp.periodogram` df if reported | Mata | ⚠️ check that StatsPAI reports df |

### ch15_threshold.py — Threshold models

Original code: `chap15.R` (188 lines). Data: `read("veilleux")`, `predator = veilleux[,1]`,
`predator.eq = window(predator, start=c(7,1))` (log taken); `read("spots")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex15_1_keenan_tsay | Keenan and Tsay nonlinearity tests | chap15.R:31-34 | no StatsPAI function (Keenan's test is a 2-step OLS: can be written with `sp.regress`) | `regress` two steps | ✅ as a two-step OLS F (Tsay ⛔) |
| ex15_2_qar_sim | quadratic AR / TAR simulations | chap15.R:38-56 | NumPy | — | ⛔ (figures) |
| ex15_3_tlrt | threshold likelihood ratio test (`tlrt`) for d = 1..5 | chap15.R:77-90 | no StatsPAI function | `threshold` reports SSR by threshold; no Chan LR statistic | ⛔ |
| ex15_4_tar_cls | TAR(4,4), d = 3, CLS (`tar(..., method="CLS")`) | chap15.R:108-113 | `sp.threshold("y ~ L1 + L2 + L3 + L4", data=d, threshold="L3", regime=[...], trim=0.1)` | `threshold y, threshvar(L3.y) regionvars(L(1/4).y)` (`trim(10)`) | ✅ (CLS = SSR minimisation in both; MAIC version ⛔) |
| ex15_5_tar_maic | `tar()` default (MAIC order selection), TAR(1,4), (1,1) | chap15.R:96-117 | different orders per regime: `sp.threshold` fits the same regressors in both regimes (check `regime=`) | `threshold` same restriction | ⚠️ / ⛔ |
| ex15_6_tar_sim_fc | `tar.sim`, `predict(n.ahead=60, n.sim=1000)` | chap15.R:126-188 | NumPy simulation from the fitted model | — | 🎲 (no Stata side: ⛔) |

## Book-specific pitfalls

- **MA sign.** The book writes MA(q) with minus signs; R and Stata use plus. The book's θ is
  minus R's (chap7.R:56, chap11.R:85). Compare StatsPAI with Stata (both plus), quote the book with
  the sign flipped.
- **TSA's `spec` and `periodogram`.** TSA masks `stats::spec` with defaults `taper=0`,
  `detrend=FALSE` (chap13.R:24). Do not copy the `spectrum()` defaults used in the Shumway–Stoffer
  port.
- **`ar()` estimators.** `ar(method="ols")` demeans and has its own intercept; `method="mle"` uses
  divisor n for σ². Check which numbers the book reports.
- **`arima(method="CSS")`.** Stata's `arima, condition` is the Stata counterpart. StatsPAI has no
  pure CSS: these are gaps, not mismatches.
- **Simulated data.** `ma1.3.s`, `ma1.4.s` (chap7.R:16-19), the CCF example (chap11.R:91),
  `garch.sim` (chap12.R:64-69) and the spectral MC are drawn without a reproducible R seed or with
  R's RNG: draw in NumPy with a seed, write CSV, read in Stata. The book's numbers will differ.
- **`tseries::garch` order.** `order=c(p, q)` is (GARCH, ARCH) — opposite of fGarch's
  `garch(1,1)` reading. `sp.garch(p=GARCH, q=ARCH)`; Stata `garch()`/`arch()`.
- **Fixed coefficients.** Many models fix some ARMA coefficients at 0 (`fixed=`). Stata handles
  them with lag lists (`ma(2 4)`); StatsPAI cannot yet.
- **Seasonal sample.** co2 is 1994–2004: forecasts beyond the sample need `tsappend` in Stata.

## StatsPAI gaps found while planning

- `sp.arima`: no subset lags / fixed coefficients (`ar=[1,3]`, R `fixed=`); no pure CSS
  estimation (`method="CSS"`, Stata `condition`).
- No ARMA theory functions: `ARMAacf`, ψ-weights, `ARMAspec`.
- No identification tools: extended ACF (`eacf`), best-subset ARMA (`armasubsets`), Yule–Walker
  AR fit with AIC order (`ar()`).
- No outlier detection (`detectAO`, `detectIO`) and no transfer-function / intervention ARIMA
  (`arimax`).
- `sp.garch`: no regressors in the mean equation.
- `sp.periodogram`: no flat Daniell kernel (only modified Daniell).
- No nonlinearity tests (Keenan, Tsay, Chan's threshold LR test `tlrt`); no TAR with different AR
  orders per regime or MAIC order selection; no TAR simulation/forecast.
- No Box–Cox λ profile for an AR model (`BoxCox.ar`).

## Suggested order

1. `ch03_trends.py` (S), `ch08_diagnostics.py` (S), `ch09_forecasting.py` (S) — OLS and ARIMA,
   settle `write_csv` and `parima.ado`.
2. `ch06_specification.py` (M), `ch07_estimation.py` (M), `ch10_seasonal.py` (S).
3. `ch12_garch.py` (M), `ch11_intervention.py` (M, many ⛔ rows).
4. `ch14_spectral_estimation.py` (M), `ch13_spectral.py` (M) — reuse `ss_mvspec.do`.
5. `ch15_threshold.py` (M), `ch05_nonstationary.py` (S, ⛔ only).
