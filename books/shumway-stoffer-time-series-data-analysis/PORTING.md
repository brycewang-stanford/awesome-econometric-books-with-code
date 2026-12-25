# Porting plan: Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*

Status: **done** (2026-12-08; refreshed with StatsPAI 1.62.0 on 2026-12-25): 7 chapter scripts (ch02–ch08), 145 results
compared with Stata 18: 145 ✅, no 🎲 (every simulation is drawn once in NumPy and read
by the do-files, so the Monte Carlo and bootstrap examples compare exactly). See
[`parity/PARITY.md`](parity/PARITY.md) and the [README](README.md). Deviations from the plan
below: the Stata arima options are `nrtolerance(1e-7)` rather than the sibling port's 1e-12; Example 4.30's
Stata fit is the best of 21 starts (Stata's default start reaches a lower maximum), with `vce(oim)` on both sides;
`ex8_11`'s 208-lag ACF is the ACF only (Stata's `pac`/`corrgram` stop at 100 lags); Example 8.10
leaves out `ssm`'s random `jitter`; Example 3.19 converts `ksmooth`'s bandwidth to a Gaussian
sd (0.3706506 b); Example 6.12 is covered by Example 3.18 (same filter); Example 7.11 is
compared including the AIC/BIC order choice (Levinson–Durbin in Mata); Example 7.13
(coherence), `arma.spec`, lowess, APARCH, ARFIMA, `ARMAtoMA`/`ARMAacf` are gaps; `stl` and
`auto.arima` run but are not compared.

Shumway and Stoffer (2nd ed., CRC, 2026; "tsda2") is the introductory
companion of *Time Series Analysis and Its Applications*; the port covers the numeric examples of
the authors' `Rcode.md` (Chapters 1–8), reusing the finished port of the larger book.

## Scope

- Book's code: [`original/Rcode.md`](original/Rcode.md) (1712 lines; tsda2 commit 908f8c2), one
  R block per example under `Example N.M` headings, using astsa ≥ 2.5 (`sarima`, `acf1`, `acf2`,
  `ccf2`, `mvspec`, `trend`, `ttable`, `ssm`, `sarima.sim`), fGarch, tseries, arfima, NTS.
- Data module: [`tsda_data.py`](tsda_data.py), `read(name)` for every astsa 2.5.11 data set
  (commit 8be6b78), indexed by R's time; `GNP`/`GDP` map to astsa's `GNP23`/`GDP23` files.
- Planned scripts: 7 chapter scripts (ch02–ch08), 73 example ids: 52 checkable against Stata
  (✅), 4 approximate (⚠️), 4 Monte Carlo (🎲), 13 not comparable (⛔).
- Out of scope: Chapter 1 (plots and simulated paths only, Examples 1.1–1.11); every `tsplot`,
  `QQnorm`, `tspairs`, `lag1.plot`; the "Elsewhere" section (Rcode.md:1561–1712).

**Reuse the finished port** [`books/shumway-stoffer-time-series/`](../shumway-stoffer-time-series/)
(5th ed. of the larger book). Many examples are the same computation on the same astsa data
(`rec` AR(2) by OLS/YW, Gauss–Newton MA(1) on `varve`, `cardox` SARIMA, Lynx–Hare regression,
`cmort` regressions, `djia` AR–GARCH, ADF/PP on `log(varve)`, the flu threshold model). Copy:

- `ssfit.py` (`Fit`, `scalars`, `vector`, `acf_fit`, `ccf_fit`, `arima_fit`, `spec_fit`) →
  `tsdafit.py`;
- `stata/{ss_setup.do, pacf.ado, pccf.ado, parima.ado, pall.ado, pmatrix.ado, pnum.ado,
  ss_mvspec.do}`; `ss_setup.do` holds the arima options that worked
  (`technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000) vce(opg)`);
  if `nrtolerance(1e-12)` stalls, use the Tsay setting `nrtolerance(1e-7)`;
- `books/tsay-financial-data-r/stata/{parch.ado, ts_setup.do}` for the GARCH examples (Chapter 8).
- The command map of the 5th-edition port: `acf1/acf2` → `sp.corrgram(x, lags)` vs `corrgram` /
  `pacf.ado`; `ccf2` → `sp.xcorr` vs `pccf.ado` (R's lag sign); `sarima` → `sp.arima` vs `arima`;
  `mvspec` → `sp.periodogram(method="raw"/"smoothed", spans, taper, fast=True)` vs the Mata port
  `ss_mvspec.do`; `nls` → `sp.nls` vs `nl`.
- Stata reads the series from CSV: add `write_csv()` to `tsda_data.py` (`%.17g`, with R's time).

## Chapter plan

Script numbers = book chapter numbers. Line numbers refer to `original/Rcode.md`.

### ch02_correlation.py — Correlation and stationary time series

Data: `soi`, `rec`; simulated series.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_27_acf | `acf1(soi, 6)` | Rcode.md:215-226 | `sp.corrgram(soi, lags=6)["AC"]` | `corrgram soi, lags(6)` | ✅ |
| sec2_1_large_sample | mean and sd of 1000 lag-1 sample ACFs (seed 101010) | Rcode.md:227-236 | NumPy loop with `sp.corrgram` | Mata loop on the same draws | 🎲 |
| ex2_29_coin | MA filter of coin tosses: ACF of y (n = 10, 100) | Rcode.md:237-254 | NumPy draw; `sp.corrgram` | `corrgram` on the CSV draw | ✅ given the draw |
| ex2_32_ccf | CCF of a lagged cosine pair | Rcode.md:255-266 | `sp.xcorr(y, x)` | `pccf.ado` | ✅ given the draw |
| ex2_33_soirec | ACF of soi and rec (48), CCF soi × rec | Rcode.md:267-276 | `sp.corrgram`, `sp.xcorr` | `corrgram`, `pccf.ado` | ✅ |
| ex2_34_detrend | CCF of two trending series, raw and detrended | Rcode.md:277-292 | `sp.xcorr`; detrend with `sp.regress` residuals | `regress` + `pccf.ado` | ✅ given the draw |

### ch03_regression.py — Time series regression and EDA

Data: `salmon`, `chicken`, `econ5`, `cmort`, `tempr`, `part`, `lap`, `Lynx`, `Hare`,
`gtemp_land`, `varve`, `soi`, `hor`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_trend | linear trend of salmon prices (`trend(results=TRUE)`) | Rcode.md:303-310 | `sp.regress("salmon ~ time", d)` | `regress salmon time` | ✅ |
| sec3_1_r2_sim | R² of x = t + w and t + 3w (seed 1984) | Rcode.md:315-325 | `sp.regress` on NumPy draws | `regress` on CSV draws | ✅ given the draw |
| ex3_2_econ5 | unemployment on time + econ5 regressors, with VIF | Rcode.md:330-337 | `sp.regress`; `sp.vif` | `regress`; `estat vif` | ✅ |
| ex3_2_growth | regression on growth rates; orthogonalised gnp (`gnpp`) | Rcode.md:339-350 | `sp.regress` (two steps); `sp.vif`; `sp.corrgram` of residuals | `regress`; `predict, resid`; `estat vif`; `corrgram` | ✅ |
| ex3_6_cmort | cmort on trend, temp, temp², part; VIF; ANOVA table | Rcode.md:358-382 | `sp.regress`; `sp.vif`; sequential SS with nested `sp.regress` fits | `regress`; `estat vif`; `anova` with continuous terms (`c.`) or nested `regress` | ✅ |
| ex3_7_co | adding `co` (from `lap`), centred temperature, partialled `cop` | Rcode.md:383-395 | `sp.regress` | `regress` | ✅ |
| ex3_8_lynx | L ~ L1 + L1:H1, residual ACF | Rcode.md:396-415 | `sp.regress("L ~ L1 + L1:H1", d)` | `regress L L1 c.L1#c.H1` | ✅ |
| ex3_12_detrend | ACF of detrended and differenced salmon | Rcode.md:416-429 | `sp.corrgram` | `corrgram` | ✅ |
| ex3_13_drift | mean of Δgtemp_land before/after 1980 | Rcode.md:430-442 | NumPy means | `summarize if` | ✅ |
| ex3_16_harm | x ~ 0 + cos + sin (seed 90210) | Rcode.md:466-480 | `sp.regress("x ~ 0 + z1 + z2", d)` | `regress x z1 z2, noconstant` | ✅ given the draw |
| ex3_17_nls | `nls(x ~ A cos(2πωt + φ))` | Rcode.md:481-499 | `sp.nls(..., start={"A":10,"omega":1/55,"phi":0})` | `nl (x = {A}*cos(2*_pi*{omega}*t + {phi})), initial(...)` | ✅ given the draw (as in the 5th-ed. port) |
| ex3_18_filter | 12-month moving average of soi | Rcode.md:500-513 | NumPy convolution (or `sp.tsfilter` if it has a symmetric MA) | `tssmooth ma soif = soi, weights(.5 1<11> .5)` scaled | ✅ |
| ex3_19_ksmooth | kernel smoother (`ksmooth`, normal, bandwidth 12) | Rcode.md:514-529 | `sp.lpoly(degree=0, kernel="gaussian", bandwidth=...)` (bandwidth scale differs from `ksmooth`'s quartile scaling) | `lpoly soi t, degree(0) kernel(gaussian) bwidth()` | ⚠️ after converting the bandwidth |
| ex3_20_lowess | `trend(soi, lowess=TRUE)`, `lowess` of Lynx/Hare | Rcode.md:530-545 | no StatsPAI lowess | `lowess` exists in Stata but differs from R's iterations | ⛔ StatsPAI gap |
| ex3_22_stl | `stl(hor, s.window=15)` and `decompose` | Rcode.md:546-569 | `sp.stl(x, period=12, seasonal=15)` (check arguments); `sp.classical_decompose` | none (`tsfilter` is not STL) | ⛔ Stata (StatsPAI alone) |

### ch04_arma.py — ARMA models

Data: `rec`, `varve`; simulated series.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_3_psi | ψ-weights of an AR(2) (`ARMAtoMA`) | Rcode.md:590-603 | no StatsPAI function | Mata recursion | ⛔ StatsPAI gap |
| ex4_10_redundant | ARMA(1,1) fitted to iid N(5,1) (seed 8675309) | Rcode.md:613-621 | `sp.arima(x, order=(1,0,1))` | `arima x, arima(1,0,1) $tight` | ✅ given the draw |
| ex4_11_roots | polyroot of AR and MA polynomials | Rcode.md:622-631 | `np.roots` | Mata `polyroots()` | ✅ (scalars) |
| ex4_12_psi_pi | ψ and π weights | Rcode.md:632-641 | gap | Mata | ⛔ StatsPAI gap |
| ex4_19_acf | theoretical ACF/PACF of an AR(2) (`ARMAacf`) | Rcode.md:642-654 | gap | Mata | ⛔ |
| ex4_22_ols | `ar.ols(rec, 2, demean=FALSE, intercept=TRUE)` and asymptotic se | Rcode.md:655-663 | `sp.regress("rec ~ L1 + L2", d)` | `regress rec L(1/2).rec` | ✅ (as in the 5th-ed. port, ch03; `ar.ols` se use divisor n) |
| ex4_25_yw | `ar.yw(rec, 2)`: mean, φ, se, σ² | Rcode.md:664-674 | `sp.corrgram(pac="yw")` gives the YW coefficients only through the PACF; φ by solving YW in NumPy from `sp.corrgram` ACs | `pacf.ado` + Mata solve | ✅ (as in the 5th-ed. port) |
| ex4_26_mc | MA(1) sample ACF exceedance probability (10000 reps) | Rcode.md:675-687 | NumPy loop | Mata on the same draws | 🎲 |
| ex4_28_gn | Gauss–Newton MA(1) for Δlog varve, by hand, 12 iterations; conditional SS grid | Rcode.md:688-734 | NumPy (the book's own algorithm) — the estimate itself: no CSS in `sp.arima` | Stata `arima D.lv, ma(1) noconstant condition` | ⛔ StatsPAI gap (CSS); NumPy vs Stata `condition` ✅ as a scalar check |
| ex4_29_ma1 | `sarima(diff(log(varve)), q=1, no.constant=TRUE)` | Rcode.md:735-741 | `sp.arima(dlv, order=(0,0,1), trend="n")` | `arima dlv, ma(1) noconstant $tight` | ✅ |
| ex4_30_overfit | ARMA(3,3) to white noise (seed 666) | Rcode.md:742-751 | `sp.arima(x, order=(3,0,3))` | `arima x, arima(3,0,3)` | ✅ given the draw (likelihood is flat: compare log likelihood first) |
| ex4_31_auto | `auto.arima` stepwise / full, `ar()` AIC | Rcode.md:752-771 | `sp.arima(x, auto=True)` | loop of `arima` + `estat ic` | ⚠️ chosen order only |
| ex4_33_ar | AR(1) and AR(2) to a simulated AR(1) | Rcode.md:772-781 | `sp.arima(x, order=(p,0,0), trend="n")` | `arima x, ar(1/p) noconstant` | ✅ given the draw |
| ex4_34_rec | AR(2) for rec and 24-step forecasts | Rcode.md:782-790 | `sp.arima(rec, order=(2,0,0))`; `res.forecast(24)` | `arima rec, ar(1/2)`; `predict, dynamic()` + `mse` | ✅ |
| ex4_42_period | root of 1 − 1.5z + .75z², its argument and period | Rcode.md:791-803 | `np.roots` | Mata | ✅ scalar |

### ch05_arima.py — ARIMA models

Data: `varve`, `gnp` (astsa `GNP23`), `USpop20`, `birth`, `hor`, `cardox`, `Lynx`, `Hare`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_2_ima | IMA(1,1) for log varve two ways | Rcode.md:815-823 | `sp.arima(lv, order=(0,1,1), trend="n")` | `arima D.lv, ma(1) noconstant` | ✅ |
| ex5_4_fc | ARIMA(1,1,0) forecasts on a simulated path | Rcode.md:831-845 | `sp.arima(y, order=(1,1,0)).forecast(50)` | `arima D.y, ar(1) noconstant`; `predict, y dynamic()` | ✅ given the draw |
| ex5_5_ewma | `HoltWinters(beta=FALSE, gamma=FALSE)` (EWMA, α by SSE) | Rcode.md:846-855 | `sp.ets(x, ...)` simple exponential smoothing (check that α is chosen by one-step SSE as R does) | `tssmooth exponential s = x` (chooses α by SSE) | ✅ (initial value: R starts at x₁; Stata's default `s0` is the mean of the first half — pass `s0(x[1])`) |
| ex5_6_gnp | MA(2) and AR(1) for GNP growth; ψ-weights | Rcode.md:856-881 | `sp.arima(dlg, order=(0,0,2))`, `(1,0,0)` | `arima dlg, ma(1/2)`; `arima dlg, ar(1)` | ✅ (ψ ⛔) |
| ex5_7_overfit | MA(3), AR(2) | Rcode.md:882-889 | `sp.arima` | `arima` | ✅ |
| ex5_8_ic | AIC/AICc/BIC of MA(2) vs AR(1) (astsa's per-observation IC) | Rcode.md:890-900 | from log likelihoods | `estat ic` → convert to astsa's scale (divide by n) | ✅ scalars |
| ex5_9_varve | ARIMA(0,1,1), (1,1,1) for log varve | Rcode.md:901-908 | `sp.arima(lv, order=(1,1,1), trend="n")` | `arima D.lv, ar(1) ma(1) noconstant` | ✅ |
| ex5_10_poly | degree-10 polynomial regression of US population and prediction | Rcode.md:909-935 | `sp.regress` on raw powers of t − 1960 | `regress` on `t^k` | ⚠️ ill-conditioned: compare fitted values, not coefficients |
| ex5_11_sar | theoretical seasonal ACF; simulated SAR | Rcode.md:936-956 | gap | Mata | ⛔ |
| ex5_12_acf | theoretical ACF of a seasonal ARMA; `acf2(diff(birth))` | Rcode.md:957-979 | gap; `sp.corrgram(diff(birth))` | `corrgram D.birth` | ⛔ theory, ✅ sample ACF |
| ex5_15_cardox | (0,1,1)×(0,1,1)₁₂ and (1,1,1)×(0,1,1)₁₂ for CO₂; 60-month forecasts | Rcode.md:993-1017 | `sp.arima(cardox, order=(1,1,1), seasonal_order=(0,1,1,12))`; `forecast(60)` | `arima cardox, arima(1,1,1) sarima(0,1,1,12) noconstant $tight`; `predict, dynamic()` | ✅ (as in the 5th-ed. port) |
| ex5_16_lynx_ar2 | lm of Lynx, then regression with AR(2) errors (`sarima(xreg=)`) | Rcode.md:1018-1032 | `sp.regress`; `sp.arima(L, order=(2,0,0), exog=[L1, LH1])` | `regress`; `arima L L1 LH1, ar(1/2)` | ✅ |

### ch06_spectral.py — Spectral analysis and filtering

Data: simulated sums of cosines; `fmri1`; `soi`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_2_regress | regression of 7 obs on sinusoids (exact fit) | Rcode.md:1072-1085 | `sp.regress` | `regress` | ✅ given the draw |
| ex6_4_pgram | scaled periodogram via FFT of the Example 6.1 series | Rcode.md:1086-1102 | `sp.periodogram(x, method="raw", taper=0, detrend=None)` | Mata port `ss_mvspec.do` (or `pergram`, rescaled) | ✅ |
| ex6_5_fmri | `mvspec` of six fMRI series | Rcode.md:1103-1113 | `sp.periodogram(x, method="raw", fast=True)` (astsa defaults: detrend, no taper) | Mata port | ✅ |
| ex6_7_armaspec | theoretical ARMA spectra (`arma.spec`) | Rcode.md:1114-1123 | gap | Mata | ⛔ |
| ex6_12_filter | difference and 12-month MA filters of soi; frequency responses | Rcode.md:1124-1146 | NumPy (`kernel("modified.daniell", 6)` weights) | `tssmooth ma` | ✅ filtered series; ⛔ frequency response (no function) |

### ch07_spectral_estimation.py — Spectral estimation

Data: `soi`, `rec`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_4_pgram | raw periodograms of soi and rec; χ² CIs | Rcode.md:1165-1201 | `sp.periodogram(x, method="raw", fast=True)` | Mata port `ss_mvspec.do` | ✅ |
| ex7_5_daniell | `mvspec(spans=9)` (modified Daniell) | Rcode.md:1202-1229 | `sp.periodogram(x, method="smoothed", spans=9, taper=0, fast=True)` | Mata port | ✅ |
| ex7_6_sawtooth | periodogram of a sawtooth | Rcode.md:1230-1239 | `sp.periodogram` | Mata port | ✅ |
| ex7_7_smoothed | `mvspec(spans=c(7,7), taper=.1)`, `details` (bandwidth, df) | Rcode.md:1240-1283 | `sp.periodogram(x, method="smoothed", spans=[7,7], taper=0.1, fast=True)` | Mata port | ✅ (as in the 5th-ed. port, ch04) |
| ex7_8_taper | tapered spectra | Rcode.md:1284-1304 | `sp.periodogram(taper=...)` | Mata port | ✅ |
| ex7_11_ar_spec | `spec.ic` AR spectrum by AIC/BIC | Rcode.md:1305-1325 | `sp.periodogram(method="ar", order=p)` at the order astsa picks; AIC table is a gap | Mata from `arima`/YW coefficients | ✅ given p; ⛔ order selection |
| ex7_13_coh | squared coherence soi × rec (Daniell, 9) and the F threshold | Rcode.md:1326-1342 | no StatsPAI coherence (and no flat Daniell) | Mata port extended to cross-spectra | ⛔ StatsPAI gap |

### ch08_additional.py — Additional topics

Data: `gnp`, `djia` (Close), `varve`, `gtemp_land`, `cmort`, `part`, `flu`; simulated (Sec. 8.6).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_arch | AR(1) for GNP growth, ACF of squared residuals; AR(1)–ARCH(1) (fGarch) | Rcode.md:1365-1377 | `sp.arima`; `sp.garch(gnpr, p=0, q=1, ar=1, vce="oim")` | `arch gnpr, ar(1) arch(1) $tight` | ✅ StatsPAI vs Stata (fGarch's presample differs: book differs in the 3rd–4th digit) |
| ex8_2_garch_t | AR(1)–GARCH(1,1) with t errors on DJIA returns | Rcode.md:1378-1391 | `sp.garch(djiar, p=1, q=1, ar=1, dist="t")` (returns in percent) | `arch djiar, ar(1) arch(1) garch(1) distribution(t) $tight` | ✅ (as in the 5th-ed. port, ch05) |
| ex8_3_aparch | AR(1)–APARCH(1,1), t | Rcode.md:1392-1410 | no APARCH in `sp.garch` | `arch djiar, ar(1) aparch(1) garch(1) distribution(t)` | ⛔ StatsPAI gap; Stata alone |
| ex8_5_unitroot | `adf.test(log(varve), k=0)`, default k, `pp.test` (tseries: trend, k = ⌊(n−1)^{1/3}⌋, PP lag ⌊4(n/100)^{1/4}⌋) | Rcode.md:1411-1420 | `sp.unitroot(lv, test="adf", trend="ct", lags=0/k)`, `test="pp", lags=l` | `dfuller lv, trend lags(k)`; `pperron lv, trend lags(l)` | ✅ (as in the 5th-ed. port; tseries reports Z_α for PP — use `pperron`'s Z(rho)) |
| ex8_6_arfima | `arfima(log(varve), order=c(0,0,0))`: d and residual checks | Rcode.md:1421-1442 | no StatsPAI ARFIMA | `arfima lv` (exact ML) | ⛔ StatsPAI gap; Stata alone (the `arfima` R package also uses exact ML: compare Stata with the book) |
| ex8_7_arfima_ma | ARFIMA(0,d,1) | Rcode.md:1443-1450 | gap | `arfima lv, ma(1)` | ⛔ StatsPAI gap |
| ex8_10_ssm | local level with drift on gtemp_land (`ssm`, φ fixed at 1) | Rcode.md:1451-1464 | `sp.statespace(y, build, start)` with x_t = α + x_{t−1} + w_t, y_t = x_t + v_t | `ucm y, model(rwdrift)` (random walk with drift plus noise), or `sspace (x L.x, state) (y x, noconstant)` with the state constant as α | ✅ (initial state: `ssm` uses a fixed prior; use the same in both or compare log likelihood with a diffuse start) |
| ex8_11_prewhite | CCF cmort × part, prewhitening (`pre.white`, differencing, AR fit) | Rcode.md:1465-1475 | AR fit with `sp.arima`, filter in NumPy, `sp.xcorr` | `arima`, filter, `pccf.ado` | ✅ (fix the AR order chosen by `pre.white`) |
| sec8_6_yw | YW AR(1) on simulated double-exponential data (seed 101010) | Rcode.md:1476-1490 | YW from `sp.corrgram` | Mata | ✅ given the draw |
| sec8_6_mc | finite-sample distribution of φ̂ (1000 reps) | Rcode.md:1491-1497 | NumPy loop | Mata on the same draws | 🎲 |
| sec8_6_boot | `ar.boot` (500 bootstrap replicates), quantile CIs | Rcode.md:1498-1520 | `sp.bootstrap_series` (check method: residual bootstrap of an AR) + YW | Mata loop on the same bootstrap draws | 🎲 |
| ex8_12_thr | two regressions split at Δflu_{t−1} < 0.04 | Rcode.md:1521-1531 | `sp.regress` on each regime | `regress if` | ✅ (as in the 5th-ed. port, ex5_9) |
| ex8_12_utar | `NTS::uTAR(diff(flu), p1=4, p2=4)` (estimated threshold) | Rcode.md:1533-1560 | `sp.threshold("d ~ L1 + L2 + L3 + L4", data=d, threshold="L1", trim=...)` | `threshold d, threshvar(L.d) regionvars(L(1/4).d)` | ⚠️ uTAR chooses the threshold by its own grid and trimming: compare StatsPAI with Stata, document the book |

## Book-specific pitfalls

- **astsa version.** The book needs astsa ≥ 2.5 (`sarima` in 2.4 had an error, Rcode.md:578);
  the data module pins 2.5.11. The 5th-edition port reads an older astsa through `ss_data.py` —
  do not mix the two modules; data such as `gnp` were revised (`GNP23`).
- **sarima.** astsa's `sarima` fits by `arima(method="CSS-ML")` with `no.constant` controlling the
  mean/drift. Stata `arima` and `sp.arima` maximise the exact likelihood: estimates agree to 4–5
  digits with the book, exactly with each other. astsa's IC are per observation (AIC/n).
- **Simulated data.** Most Chapter 2–5 examples simulate with R seeds (`set.seed(90210)` etc.).
  Draw in NumPy with the same seed number (the numbers will differ from the book), write CSV,
  read in Stata. Mark the comparison ✅ given the draw and say so in the notes.
- **`mvspec` defaults** (detrend = TRUE, taper = 0, `fast` padding) differ from R's `spectrum`
  (taper 0.1). Use the Mata port `ss_mvspec.do` from the 5th-ed. port; Stata's `pergram` does not
  detrend, taper or smooth.
- **tseries tests** (`adf.test`, `pp.test`) include a trend and use their own default lags; the
  5th-ed. port shows the mapping (`ch05_additional_time_domain.py`, lines 20–21).
- **fGarch vs Stata `arch`.** fGarch starts the variance recursion differently; book values differ
  from Stata in the 3rd–4th digit. Compare StatsPAI with Stata. Use returns in percent (the
  `sp.garch` SE problem with tiny ω).
- **`ssm`** (Example 8.10) fixes φ = 1 and estimates α, σ_w, σ_v with a fixed prior; match the
  initial state on both sides.
- **NTS `uTAR`** picks the threshold from a trimmed grid and refits each regime by OLS.

## StatsPAI gaps found while planning

- No theoretical ARMA functions: ψ/π weights (`ARMAtoMA`, `ARMAtoAR`), `ARMAacf`, `arma.spec`.
- No conditional-sum-of-squares ARMA estimation.
- No lowess and no `ksmooth`-style kernel smoother with R's bandwidth convention.
- No squared coherence / cross-spectrum; no flat Daniell kernel; no AIC/BIC table for AR spectra.
- `sp.garch`: no APARCH.
- No ARFIMA / long-memory estimation.

## Suggested order

1. `ch03_regression.py` (S) and `ch05_arima.py` (M): mostly ✅, reuse the 5th-ed. code.
2. `ch04_arma.py` (M): AR/ARMA fits, forecasts.
3. `ch08_additional.py` (M): GARCH, unit roots, state space, threshold.
4. `ch07_spectral_estimation.py` (M) and `ch06_spectral.py` (S): reuse `ss_mvspec.do`.
5. `ch02_correlation.py` (S).
