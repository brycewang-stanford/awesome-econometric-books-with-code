# Porting plan: Enders, *Applied Econometric Time Series*

Status: done (2026-12-08): 6 chapter scripts (Chapters 2–7), 272 results checked against Stata 18,
261 ✅ · 6 ⚠️ · 5 ❌ ([`parity/PARITY.md`](parity/PARITY.md)); ids are `secC_PAGE_...` after the
RATS program's page. Plan as written below. Enders (4th ed., Wiley, 2015) teaches ARMA, GARCH, unit roots, VAR/SVAR,
cointegration and nonlinear models with RATS; the port covers the 40 RATS example programs
`AETS4pNNN.RPF` (Chapters 1–7).

## Scope

- Book's code: [`original/TextExamples/AETS4pNNN.RPF`](original/TextExamples/), 40 RATS
  programs, one per book page NNN (CRLF line endings: read them with `tr -d '\r'`), and five RATS
  procedures (`dfunit.src`, `egtestresids.src`, `endersgranger.src`, `threshtest.src`,
  `cusumtests.src`). The programs also call RATS-library procedures not shipped here
  (`@bjident`, `@regcrits`, `@regcorrs`, `@bic`, `@uradf`, `@urauto`, `@erstest`, `@hegyqnew`,
  `@perron`, `@perronbreaks`, `@varlagselect`, `@lagselect`, `@johmle`, `@hpfilter`, `@baiperron`,
  `@apbreaktest`, `@startest`, `@regreset`, `@mcleodli`, `@archtest`, `@dmariano`,
  `@MVGARCHtoVECH`, `@MCVARDoDraws`): their definitions are in the RATS distribution, not here.
- Data module: [`aets_data.py`](aets_data.py), `read(name)` for the 25 Excel files (`CHAPTER`
  maps them to chapters). The RPF programs open the files under older names
  (`tourism_italy.xls` = `italy`, `nyse(returns).xlsx` = `nyse_returns`, `exrates(daily).xls` =
  `exrates_daily`); `rgdp` = `real`.
- Planned scripts: 7 chapter scripts, 105 example ids: 83 checkable against Stata (✅; five of
  them also have a bootstrap p-value that is only 🎲), 1 Monte Carlo (🎲), 21 not comparable (⛔).
- Out of scope: graphs (`graph`, `spgraph`, `scatter`), report-table formatting, `p013`, `p186`,
  `p375`, `p422` (simulated paths drawn for figures only: no estimates), `p446` (RATS `nnlearn`
  neural network: no StatsPAI or Stata function — list under Not covered).

Helpers to copy (book-local `aetsfit.py` and `stata/`):

- `books/tsay-financial-data-r/`: `tsfit.py` (`Fit`, `scalars`, `arch_fit` ordering `sp.garch`
  output as Stata's `arch` exports it) and `stata/{ts_setup.do, parch.ado, pgjr.ado, parima.ado,
  psumd.ado, pnum.ado, pall.ado}`. `pgjr.ado` maps `arch ... tarch(1)` onto `sp.garch(model="gjr")`
  (α = arch + tarch, γ = −tarch).
- `books/becketti-time-series-stata/`: `bkfit.py`, `stata/{plc.ado, pnl.ado, psum.ado,
  pmatrix.ado}` and its ch08 (VAR, SVAR, IRF, FEVD) and ch09 (Johansen, VECM, unit roots) as
  templates.
- `books/shumway-stoffer-time-series/stata/pacf.ado` (ACF + PACF export).
- `books/the-effect/stata/mcrun.ado` for bootstrap/MC draws read from CSV.
- Stata reads the Excel files directly (`import excel`) or a CSV written by a new
  `write_csv()` in `aets_data.py` (`%.17g`); prefer CSV so both sides see identical numbers.

Parity options for Stata `arima`/`arch` (from the finished time-series books): `global tight
technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)`;
`technique(nr)` gives OIM SEs (`sp.garch(vce="oim")`); EGARCH needs
`technique(bhhh 20 nr 200) difficult`; use returns in percent (the `sp.garch` SE problem with tiny
ω).

## Chapter plan

Chapters: 1 Difference equations; 2 Stationary time-series models; 3 Modeling volatility;
4 Models with trend; 5 Multiequation time-series models; 6 Cointegration and error-correction
models; 7 Nonlinear models and breaks. Script numbers = book chapters; the page number in the RPF
name identifies the example.

### ch01_difference_equations.py — Difference equations

Original code: `AETS4p013.RPF` (simulated AR paths, Fig. 1.2). No estimates.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex1_13_paths | AR(1) paths with a = 0.9, −0.5, 1.2, −1.2, 1 | AETS4p013.RPF:1-42 | NumPy | — | ⛔ figure only (keep as a short cell or skip) |

### ch02_stationary.py — Stationary time-series models

Original code: `AETS4p056.RPF`, `AETS4p070.RPF`, `AETS4p088(AllSpreadPrograms).RPF` (261 lines),
`AETS4p098.RPF`, `AETS4p106.RPF`. Data: `read("sim_2")` (y1, y2, y3; 100 obs);
`read("quarterly")` 1960Q1–2012Q4: spread `y = r5 − tbill`, `m1nsa`; `read("y_break")` (150).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_56_psi | impulse responses of ARMA(2,1) by polynomial division | AETS4p056.RPF | no StatsPAI ψ-weights | Mata recursion | ⛔ StatsPAI gap |
| ex2_70_acf | ACF/PACF of y1, y2 (20 lags) | AETS4p070.RPF:5-9 | `sp.corrgram(y, lags=20, pac="regression")` | `corrgram y, lags(20)` | ✅ |
| ex2_70_ar1 | AR(1), no constant, for y1 and y2 | AETS4p070.RPF:15, 21 | `sp.arima(y, order=(1,0,0), trend="n")` | `arima y1, ar(1) noconstant $tight` | ✅ (book: RATS CLS; see pitfalls) |
| ex2_70_arma | y1 AR(1)+MA(12); y2 ARMA(1,1), AR(2); y3 AR(2) | AETS4p070.RPF:17-30 | `sp.arima(order=(1,0,1))`, `(2,0,0)`; MA(12) alone is a subset lag | `arima ..., ar(1) ma(12) noconstant` | ✅ except AR(1)+MA(12) (⛔ StatsPAI gap) |
| ex2_70_q | Q statistics of residuals (24 lags), AIC/SBC | AETS4p070.RPF:16-31 | `sp.ljungbox(resid, lags=[8,16,24], model_df=k)`; IC scalars | `wntestq e, lags(k)`; IC from `e(rss)`-type scalars | ✅ |
| ex2_88_acf | spread ACF/PACF and Q (12 lags) | AETS4p088:15 | `sp.corrgram(y, lags=12)` | `corrgram y, lags(12)` | ✅ |
| ex2_88_ar7 | AR(7), AR(6), AR(2) on 1961Q4– | AETS4p088:31-50 | `sp.arima(y.loc["1961Q4":], order=(p,0,0))` | `arima y if tin(1961q4,), ar(1/p) $tight` | ✅ |
| ex2_88_subset | AR(1,2,7), ARMA(2,[1,7]) | AETS4p088:52, 67 | no subset lags in `sp.arima` | `arima y, ar(1 2 7)`; `arima y, ar(1/2) ma(1 7)` | ⛔ StatsPAI gap; Stata alone |
| ex2_88_arma | ARMA(1,1), ARMA(2,1) | AETS4p088:57, 62 | `sp.arima(order=(1,0,1))`, `(2,0,1)` | `arima y, arima(1,0,1)` | ✅ |
| ex2_88_split | ARMA(2,[1,7]) on two subsamples (Chow-type F) | AETS4p088:87-94 | gap (subset lags) | `arima ..., ar(1/2) ma(1 7)` by sample | ⛔ StatsPAI gap |
| ex2_88_fc | rolling one-step forecasts of AR(7) vs ARMA(2,[1,7]); Granger–Newbold and Diebold–Mariano | AETS4p088:96-170 | AR(7) rolling with `sp.arima` + `res.forecast(1)`; `sp.dm_test` | `arima` in a loop; DM by `regress d` with `newey` | ✅ AR(7) and DM on AR(7)-vs-AR(2) pairs; ⛔ for the subset model |
| ex2_98_m1 | ACF of Δlog M1 and Δ₄Δlog M1 | AETS4p098.RPF:17-21 | `sp.corrgram` | `corrgram` | ✅ |
| ex2_98_sarima | (1,0,0)(0,0,1)₄, (1,0,0)(1,0,0)₄, (0,0,1)(0,0,1)₄ on sdlx | AETS4p098.RPF:22-28 | `sp.arima(sdlx, order=(1,0,0), seasonal_order=(0,0,1,4))` etc. | `arima sdlx, ar(1) mma(1,4)`; `sar(1,4)`; `ma(1) mma(1,4)` | ✅ |
| ex2_98_fc | 12-step forecasts of the multiplicative model in levels | AETS4p098.RPF:29-34 | `sp.arima(lx, order=(1,1,0), seasonal_order=(0,1,1,4)).forecast(12)` | `arima lx, arima(1,1,0) sarima(0,1,1,4) noconstant`; `predict, y dynamic()` | ✅ |
| ex2_106_ols | AR(1) on y_break, full sample | AETS4p106.RPF:3-4 | `sp.regress("y ~ L1", d)` | `regress y L.y` | ✅ |
| ex2_106_rls | recursive coefficients and ±2 se | AETS4p106.RPF:5-21 | `sp.rolling("y ~ L1", d, window=k, recursive=True)` | `rolling _b _se, recursive window(k): regress y L.y` | ✅ |
| ex2_106_cusum | CUSUM test | AETS4p106.RPF:22 | `sp.cusum_test(d, "y", ["L1"])` | `estat sbcusum` | ✅ |
| ex2_106_dummy | break dummies at t > 100; F test | AETS4p106.RPF:23-30 | `sp.regress("y ~ L1 + d100 + d100_L1", d)`; Wald | `regress y L.y d100 c.d100#c.L.y`; `test` | ✅ |
| ex2_106_thresh | Hansen sup-F test, bootstrap p (100 reps) | AETS4p106.RPF:31-32 | `sp.threshold(..., n_boot=100)` | no Stata bootstrap sup-F; `estat sbsingle` (supWald, Andrews p) for a break in time | ✅ statistic vs `estat sbsingle`; 🎲 p-value |

### ch03_volatility.py — Modeling volatility

Original code: `AETS4p134(AllExamplesUsingOIL).RPF` (134 lines), `AETS4p135.RPF`,
`AETS4p136.RPF`, `AETS4p158.RPF`, `AETS4p169.RPF`, `AETS4p173.RPF`. Data: `read("oil")` weekly
spot price → `rate = 100*Δlog(spot)`; `read("real")` → `dly = Δlog(rgdp)`; `read("quarterly")`
spread; `read("nyse_returns")` daily `rate`; `read("exrates_daily")` (euro, pound, sw; forward-fill
missing, `sw = 1/sw`, log differences).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_134_stats | summary statistics of the oil returns | p134:10 | `sp.sumstats` | `summarize rate, detail` | ✅ |
| ex3_134_arma | ARMA models with subset lags (`ar=‖1,3‖`, `ma=‖1,3‖`, AR(1)+MA(3)) | p134:38-41 | gap | `arima rate, ar(1 3)`, `ma(1 3)`, `ar(1) ma(3)` | ⛔ StatsPAI gap |
| ex3_134_archlm | LM test: û² on 4 lags | p134:52-56 | `sp.regress("u2 ~ L1+...+L4", d)`; TR² | `regress u2 L(1/4).u2`; `estat archlm, lags(4)` after `regress` | ✅ |
| ex3_134_garch | GARCH(1,1), t-GARCH, IGARCH, GARCH-M, GJR, EGARCH with an MA(1) mean | p134:60-121 | `sp.garch` has no MA mean term | `arch rate, ma(1) arch(1) garch(1) $tight` (+ `distribution(t)`, `archm`, `tarch(1)`, `earch(1) egarch(1)`) | ⛔ StatsPAI gap (MA mean); Stata alone. Add a variant with constant-only mean (`sp.garch(rate, p=1, q=1)` vs `arch rate, arch(1) garch(1)`) ✅ |
| ex3_134_leverage | sign-bias regressions of ẑ² on lagged ẑ and sign dummies | p134:96-114 | `sp.regress` | `regress` | ✅ (after a matching GARCH: use the constant-mean variant) |
| ex3_135_archlm | AR(1) of Δlog GDP, û² on 4 lags | p135:9-11 | `sp.regress` | `regress` | ✅ |
| ex3_135_garch_break | ARCH(1) with a variance dummy (post-1984) and AR(1)/AR(2) mean | p135:13-25 | `sp.garch` has no variance regressors | Stata `arch ..., het()` is multiplicative, not RATS's additive form | ⛔ both; document |
| ex3_136_garch | ARMA(2,[1,7]) mean with GARCH(1,1), ARCH(2), ARCH(3), GARCH(2,1), GARCH(1,2) | p136:28-72 | gap (subset MA in mean) | `arch y, ar(1/2) ma(1 7) arch(1) garch(1)` etc. | ⛔ StatsPAI gap; Stata alone |
| ex3_136_lm | LM tests on û² (7 lags) and on standardized ẑ² | p136:21-47 | `sp.regress` | `regress`, `test` | ✅ |
| ex3_158_arma | MA(1), MA(2), AR(1), AR(2) on NYSE returns with SBC | p158:42-48 | `sp.arima(rate, order=...)` | `arima rate, ar()`/`ma()` | ✅ |
| ex3_158_garch | AR(2)-GARCH(1,1), normal and t | p158:60, 67 | `sp.garch(rate, p=1, q=1, ar=2, dist="normal"/"t", vce="oim")` | `arch rate, ar(1/2) arch(1) garch(1) [distribution(t)] $tight` | ✅ (RATS regresses on `rate{1 2}`; Stata/StatsPAI use AR disturbances — same fit, different constant: c = μ(1−φ₁−φ₂)) |
| ex3_158_igarch | IGARCH (`i=drift`) variants and GARCH-M | p158:75-85 | no IGARCH constraint; `in_mean=True` for GARCH-M | `constraint 1 [ARCH]L.arch + [ARCH]L.garch = 1`; `arch ..., constraints(1)`; `archm` | ⛔ IGARCH (StatsPAI gap); ✅ GARCH-M if `in_mean` matches Stata's `archm` (σ² vs σ: check `in_mean` meaning) |
| ex3_158_arch12 | ARCH(12) with AR(2) mean | p158:82 | `sp.garch(rate, p=0, q=12, ar=2)` | `arch rate, ar(1/2) arch(1/12)` | ✅ |
| ex3_158_tests | sign-bias / LM regressions on ẑ² | p158:87-108 | `sp.regress` | `regress` | ✅ |
| ex3_158_tgarch | GJR (t) and EGARCH (t) with AR(2) mean | p158:110-112 | `sp.garch(..., model="gjr", dist="t")`, `model="egarch"` | `arch rate, ar(1/2) arch(1) tarch(1) garch(1) distribution(t)` (`pgjr.ado`); `earch(1) egarch(1)` with `technique(bhhh 20 nr 200) difficult` | ✅ (EGARCH parameterisation: check `sp.garch` against Stata's `earch`/`egarch` form) |
| ex3_169_uni | constant-mean GARCH(1,1) for the euro, pound, franc | p169:34-54 | `sp.garch(x, p=1, q=1)` | `arch dleu, arch(1) garch(1) $tight` | ✅ (percent returns: multiply by 100 on both sides) |
| ex3_169_lm | LM tests (5 lags) | p169:38-53 | `sp.regress` | `regress`, `test` | ✅ |
| ex3_169_mv | multivariate GARCH: CCC, DVECH, BEKK, DCC | p169:56-76 | no StatsPAI function | `mgarch ccc`, `mgarch dvech`, `mgarch dcc` (no BEKK) | ⛔ StatsPAI gap; Stata alone |
| ex3_173_bekk | BEKK and volatility impulse responses | p173 | none | none | ⛔ |

### ch04_trends.py — Models with trend

Original code: `AETS4p186.RPF`, `AETS4p210(AllExamplesWithRGDP).RPF`, `AETS4p219.RPF`,
`AETS4p226.RPF`, `AETS4p234.RPF`, `AETS4p245.RPF`, `AETS4p254.RPF`. Data: `read("rgdp")`,
`read("laglength")` (y, 200), `read("quarterly")` m1nsa, `read("break")` (y1, 100),
`read("panel")` (8 countries' real exchange rates, 1980Q1–2008Q1), `read("real")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_186_sim | random walk, drift, trend-stationary paths | AETS4p186.RPF | NumPy | — | ⛔ figure |
| ex4_210_cubic | cubic trend of RGDP and 24-step forecasts | p210:13-17 | `sp.regress("rgdp ~ t + t2 + t3", d)` + prediction | `regress rgdp t t2 t3`; `predict` | ✅ |
| ex4_210_acf | ACF/PACF of residuals and of Δlog RGDP | p210:24-34 | `sp.corrgram` | `corrgram` | ✅ |
| ex4_210_ar1 | AR(1) of Δly, residual Q | p210:36-37 | `sp.regress`; `sp.ljungbox` | `regress`; `wntestq` | ✅ |
| ex4_210_df | DF regression with trend, F tests φ₃, φ₂ | p210:40-42 | `sp.regress("dly ~ trend + L_ly + L_dly", d)`; Wald | `regress D.ly trend L.ly LD.ly`; `test` | ✅ |
| ex4_210_gts | general-to-specific lag choice (drop last lag at 5%) | p210:43-55 | loop of `sp.regress` | loop of `regress` | ✅ (chosen lag and final regression) |
| ex4_210_uradf | `@uradf(det=trend)` ADF | p210:56 | `sp.unitroot(ly, test="adf", trend="ct", lags=k)` | `dfuller ly, trend lags(k)` | ✅ |
| ex4_210_ers | ERS DF-GLS with trend, 1 lag | p210:62 | `sp.unitroot(ly, test="dfgls", trend="ct", lags=1)` | `dfgls ly, maxlag(1)` (row 1) | ✅ |
| ex4_219_lags | ADF regressions with 1–4 lags, SBC and F tests | p219:7-19 | `sp.regress` | `regress D.y t L.y L(1/k)D.y`; `test` | ✅ |
| ex4_226_hegy | HEGY seasonal unit-root tests (`@hegyqnew` and by hand) | p226:9-24 | the HEGY regression by hand with `sp.regress` + F tests ✅; no `sp` HEGY function | `regress y4 time L.y1 L.y2 L(1/2).y3 L(1/10).y4`; `test` (SSC `hegy4` not installed) | ✅ the by-hand regressions (p226:11-24); ⛔ `@hegyqnew` |
| ex4_234_perron | Perron test with a known break at 50 (crash/level shift) | p234:15-17 | `sp.regress("y ~ dummy + trend + pulse + L_y", d)`; `t`-test on ρ = 1 | `regress y dummy trend pulse L.y`; `test L.y = 1` | ✅ |
| ex4_234_df | DF regressions on the break series | p234:11-12 | `sp.regress` | `regress` | ✅ |
| ex4_234_breaks | `@perron`, `@perronbreaks` (unknown break date) | p234:19-20 | `sp.zivot_andrews` is a related test, not the same | none (`zandrews` SSC not installed) | ⛔ |
| ex4_245_adf | ADF for each country's log real exchange rate (lags 5,6,3,1,3,1,1,3) | p245:15-23 | `sp.unitroot(lx, test="adf", trend="c", lags=k)` | `dfuller lx, lags(k) regress` | ✅ |
| ex4_245_corr | residual correlation France–Germany | p245:28-33 | `sp.regress` + NumPy corr | `regress`, `correlate` | ✅ |
| ex4_245_demeaned | ADF on cross-sectionally demeaned series | p245:35-41 | `sp.unitroot` | `dfuller` | ✅ |
| ex4_245_ips | panel test (`@urauto`: average of the t-statistics, IPS-type) | p245:43-55 | no StatsPAI panel unit-root test | `xtunitroot ips` (with `lags()`, needs a panel layout) | ⛔ StatsPAI gap; Stata alone (note RATS's `@urauto` is not IPS exactly) |
| ex4_254_hp | HP filter (λ = 1600) of RGDP, consumption, investment | p254:7-10 | `sp.tsfilter(x, method="hp", smooth=1600)` | `tsfilter hp c = x, smooth(1600)` | ✅ |

### ch05_multiequation.py — Multiequation time-series models

Original code: `AETS4p260.RPF`, `AETS4p277.RPF`, `AETS4p309.RPF`, `AETS4p323.RPF`,
`AETS4p331.RPF`. Data: `read("terrorism")` (domestic, transnational) 1970Q1–2010Q4;
`read("italy")` (slitaly, attkit) 1971Q1–1988Q4; `read("enders_holt")` (pe, ex, r, pg) monthly
1974–2011; `read("exrates")` (Canada ex rate and PPIs) 1973Q1–.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_260_ar2 | AR(2) of transnational incidents | p260:5 | `sp.regress` | `regress trans L(1/2).trans` | ✅ |
| ex5_277_ccf | cross-correlations slitaly × attkit | p277:4-5 | `sp.xcorr` | `xcorr` (lag sign!) | ✅ |
| ex5_277_tf | transfer-function models (RATS `inputs=`, numerator/denominator lags) | p277:6-24, 26 | no StatsPAI transfer-function ARIMA | `arima` cannot fit rational lags | ⛔ |
| ex5_277_armax | AR(2) with `attkit{1}` regressor | p277:25 | `sp.arima(slitaly, order=(2,0,0), exog=attkit_L1)` | `arima slitaly L.attkit, ar(1/2)` | ✅ |
| ex5_277_ols | three OLS distributed-lag regressions | p277:27-32 | `sp.regress` | `regress` | ✅ |
| ex5_309_lagselect | univariate and VAR lag selection (AIC/SBC/GTOS) from 1979Q4 | p309:18-31 | `sp.varsoc(d, ["dom","trans"], maxlag=4)` | `varsoc dom trans if tin(1979q4,), maxlag(4)` | ✅ (RATS SBC uses T·ln det Σ + n ln T: compare criteria after converting) |
| ex5_309_df | DF regressions and ERS for dom/trans | p309:21-27 | `sp.regress`; `sp.unitroot(test="dfgls", lags=2/1)` | `regress`; `dfgls, maxlag()` | ✅ |
| ex5_309_var | VAR(3) with constant, FEVD (12 steps), IRF | p309:35-47 | `sp.var(d, lags=3)`; `res.fevd(12)`; `sp.irf` | `var dom trans, lags(1/3)`; `irf create`; `irf table fevd oirf` | ✅ |
| ex5_309_mcbands | Monte Carlo IRF bands (2000 draws) | p309:50-56 | `sp.irf(..., ci="...", reps=2000, seed=...)` | `irf create, bs reps(2000)` | 🎲 |
| ex5_323_var | VAR(4) of pe, ex, r, pg; lag selection AIC (12) | p323:9-18 | `sp.varsoc(maxlag=12)`; `sp.var(lags=4)` | `varsoc, maxlag(12)`; `var pe ex r pg, lags(1/4)` | ✅ |
| ex5_323_svar | over-identified B-model (`cvmodel`, two restriction patterns), LR test vs just-identified | p323:20-40 | `sp.svar(var, B=G)` with NaN for free entries | `svar pe ex r pg, lags(1/4) beq(G)`; LR from `e(ll)` | ✅ |
| ex5_323_irf | FEVD and IRF from the structural factor, 24 steps | p323:42-43 | `sp.irf(svar_res, periods=24)` | `irf table sirf sfevd` | ✅ |
| ex5_331_df | DF regressions for real and nominal rates | p331:12-13 | `sp.regress` | `regress` | ✅ |
| ex5_331_lags | VAR lag selection; VAR(3) and VAR(1) AIC/SBC; Sims LR test (`ratio, mcorr=7`) | p331:15-43 | `sp.varsoc`; `sp.var`; LR from log det | `varsoc`; `var`; `lrtest` with the small-sample correction computed by hand | ✅ |
| ex5_331_bq | Blanchard–Quah long-run restriction: FEVD and IRF | p331:51-63 | `sp.svar(var, long_run=C)` | `svar dlogr dlogex, lags(1/3) lreq(C)` | ✅ |

### ch06_cointegration.py — Cointegration and error-correction models

Original code: `AETS4p364.RPF`, `AETS4p375.RPF`, `AETS4p389.RPF`, `AETS4p397.RPF`. Data:
`read("coint6")` (y, z, w; 100); `read("quarterly")` r10, tbill 1960Q1–2012Q4.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_364_df | `@dfunit(lags=0,4, det=constant)` for y, z, w | p364:5-9 | `sp.unitroot(x, test="adf", trend="c", lags=k)` | `dfuller x, lags(k)` | ✅ |
| ex6_364_eg | three EG regressions and `@egtestresids(lags=0,4)` | p364:10-21 | `sp.regress`; `sp.unitroot(e, test="adf", trend="n", lags=k)`; `sp.engle_granger` | `regress`; `dfuller e, noconstant lags(k)` | ✅ (statistic; EG critical values from MacKinnon: compare the statistic only) |
| ex6_364_ecm | VECM with the w-equation as error-correction term, 2 lags | p364:22-30 | `sp.regress` per equation with the lagged ECT (VECM with a given β = OLS equation by equation) | `regress D.y L.ect LD.y LD.z LD.w` (each equation) | ✅ |
| ex6_375_sim | simulated cointegrated VARs (figures) | AETS4p375.RPF | NumPy | — | ⛔ figure |
| ex6_389_lagsel | AIC lag choice (max 6) | p389:9 | `sp.varsoc(d, ["y","z","w"], maxlag=6)` | `varsoc y z w, maxlag(6)` | ✅ |
| ex6_389_johansen | Johansen trace/λmax with restricted constant (`det=rc`) | p389:12 | `sp.johansen(d, ["y","z","w"], lags=p, trend="rc")` | `vecrank y z w, lags(p) trend(rconstant) [max]` | ✅ |
| ex6_389_vecm | VECM with the normalised vector | p389:13-36 | `sp.vec(d, lags=p, rank=1, trend="rc")` | `vec y z w, lags(p) rank(1) trend(rconstant)` | ✅ |
| ex6_389_restr | LR tests: zero intercept in the CI vector; β restrictions (H matrices) | p389:40-60 | `sp.johansen_lrtest(..., rank=1, trend="rc", beta=H)` | `vec ..., bconstraints()` + `lrtest`, or Mata | ✅ |
| ex6_397_eg | EG tests r10 ~ tbill and reverse, BIC lag choice | p397:9-31 | `sp.regress`; `sp.unitroot(e, test="adf", trend="n", lags="bic", max_lags=4/8)` | `regress`; `dfuller e, noconstant lags(k)` at the chosen k | ✅ |
| ex6_397_johansen | GTOS lag selection (max 8), then Johansen with one levels lag and restricted constant (`@johmle(lags=1, det=rc)`) | p397:35-38 | `sp.varsoc(maxlag=8)`; `sp.johansen(d, ["r10","tbill"], lags=1, trend="rc")` (check that `lags` counts levels lags, as RATS and Stata do) | `varsoc r10 tbill, maxlag(8)`; `vecrank r10 tbill, lags(1) trend(rconstant)` (no lagged differences) | ✅ |
| ex6_397_ecm | bivariate ECM with lagged differences 0–6 (cmom loop, lag selection) | p397:60-97 | `sp.regress` loop | `regress` loop | ✅ |

### ch07_nonlinear.py — Nonlinear models and breaks

Original code: `AETS4p422.RPF`, `AETS4p432.RPF`, `AETS4p433.RPF`, `AETS4p436.RPF`,
`AETS4p446.RPF`, `AETS4p449.RPF`, `AETS4p457.RPF`, `AETS4p464.RPF`, `AETS4p468.RPF`,
`AETS4p470.RPF`, `AETS4p472.RPF`, `AETS4p473.RPF`; procedure `threshtest.src`,
`endersgranger.src`. Data: `y_break`, `unrate` (monthly 1960:1–2013:6), `taylor`
(ffr_q, pi, rt_ygap; 1979Q2–2007Q3), `lstar` (250), `granger` (r_short, r_10; 1958Q1–1994Q1),
`terrorism`, `lstarbreak` (250), `terror_types` (casualities 1968Q1–2000Q4).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_422_sim | AR, GAR, bilinear, TAR simulated paths | AETS4p422.RPF | NumPy | — | ⛔ figure |
| ex7_432_dummies | y_break regressions with level/slope dummies; F test | p432:14-21 | `sp.regress`; Wald | `regress`; `test` | ✅ |
| ex7_432_ap | Andrews–Ploberger / sup-F over break dates 15..135 (RSS profile) | p432:22-29 | `sp.chow_test` in a loop or `sp.structural_break(max_breaks=1)` | `estat sbsingle, all trim(10)` after `regress y L.y` | ✅ (supWald / expWald / aveWald statistics) |
| ex7_433_ar | AR(1–4, 12) for Δunrate, SBC, residual Q | p433:5-12 | `sp.regress` with lag columns; `sp.ljungbox` | `regress dur L(1/4).dur L12.dur`; `wntestq` | ✅ |
| ex7_433_reset | RESET with fitted powers 2–4 (`@reset(h=4)`) | p433:13-20 | `sp.reset_test(d, "dur", lags, powers=...)` (check that `powers` counts like Stata `ovtest`) | `estat ovtest` (powers 2–4) | ✅ |
| ex7_433_mcleodli | McLeod–Li (2 lags) and ARCH regressions | p433:21-26 | `sp.ljungbox(e**2, lags=2)`; `sp.regress` | `wntestq e2, lags(2)`; `regress` | ✅ |
| ex7_433_thresh | Hansen threshold test with thresholds Δu_{t−1..3}, 10000 bootstrap reps | p433:28-41 | `sp.threshold("dur ~ ...", data=d, threshold="dur_L1", trim=0.1, n_boot=10000)` | `threshold dur, threshvar(L.dur) regionvars(L(1/4).dur L12.dur) trim(10)` (estimate and SSR; no bootstrap test) | ✅ threshold and SSR; 🎲 bootstrap p |
| ex7_433_tar | TAR at 0.07 with regime-split regressors; F; grid search of the threshold | p433:42-137 | `sp.regress` on the constructed regressors; grid loop | `regress` loop | ✅ |
| ex7_436_taylor | Taylor rule OLS and long-run response (nlcom) | p436:4-7 | `sp.regress`; `sp.nlcom` | `regress`; `nlcom _b[pi]/(1-_b[L.ffr_q])` | ✅ |
| ex7_436_thresh | threshold tests on π_{t−1,2}, gap_{t−1,2}; split-sample regressions | p436:8-23 | `sp.threshold(..., trim=0.15)`; `sp.regress` by regime | `threshold ffr_q, threshvar(L2.pi) regionvars(pi rt_ygap L.ffr_q) trim(15)`; `regress if` | ✅ threshold/regressions; 🎲 bootstrap p |
| ex7_446_nn | neural network (`nnlearn`) | AETS4p446.RPF | none | none | ⛔ |
| ex7_449_lstar | Teräsvirta LSTAR test (`@startest`, d = 1, 2) | p449:10-11 | `sp.regress` auxiliary regression + Wald | `regress` + `test` | ✅ |
| ex7_449_nlls | LSTAR(1) by NLS (two steps: linear part, then all) | p449:12-24 | `sp.nls(lambda d, phi10, phi11, phi20, phi21, gamma, c: ..., data=d, start=...)` | `nl (y = {a0}+{a1}*L.y + ({b0}+{b1}*L.y)/(1+exp(-{g}*(L.y-{c}))))` | ✅ (logistic scaling: RATS `%logistic(x,1)` = 1/(1+e^−x)) |
| ex7_457_girf | TAR generalized impulse responses by MC | AETS4p457.RPF | NumPy simulation | — | ⛔ (figure; MC with no Stata side) |
| ex7_464_eg | ADF on the spread (AIC lag), RESET | p464:6-10 | `sp.unitroot(spread, test="adf", lags="aic", max_lags=4)`; `sp.reset_test` | `dfuller`; `estat ovtest` | ✅ |
| ex7_464_tar | Enders–Granger TAR and M-TAR unit-root tests (attractor = constant) | p464:11-12, `endersgranger.src` | OLS of Δs on I·(s−τ) and (1−I)·(s−τ) with `sp.regress`; Φ F test | `regress` with the constructed regressors; `test` | ✅ (τ estimated by grid in the procedure: fix τ = 1.64 as the book does) |
| ex7_464_ecm | asymmetric ECM for Δlong, Δshort | p464:13-30 | `sp.regress` | `regress` | ✅ |
| ex7_468_thresh | threshold test with time as threshold variable (5000 reps) | p468:6-7 | `sp.threshold(threshold="t", n_boot=5000)` | `estat sbsingle` (break in time) | ✅ statistic; 🎲 p |
| ex7_468_bp | Bai–Perron multiple breaks (max 5, minspan 8) | p468:8-9 | `sp.structural_break(d, "y", ["L1"], max_breaks=5, min_segment=8/150)` | no built-in multiple-break command (SSC `xtbreak` not installed) | ⛔ Stata; StatsPAI alone |
| ex7_470_bp | Bai–Perron on transnational terrorism (all coefficients vs `nfix=2` partial change) | AETS4p470.RPF | `sp.structural_break(..., break_vars=["const"])` for partial breaks | none | ⛔ Stata |
| ex7_472_lstar | breaks in lstarbreak, polynomial-in-time test, logistic trend by NLS | p472:11-30 | `sp.structural_break`; `sp.regress`; `sp.nls` | `regress`; `test`; `nl` | ✅ (NLS and OLS rows); ⛔ the Bai–Perron row |
| ex7_473_tar | TAR for casualties: AR(3), threshold test (10000 reps), split at 38, regime models | p473:12-135 | `sp.regress`; `sp.threshold` | `regress`; `threshold casualities, threshvar(L.casualities) regionvars(L(1/3).casualities) trim(15)` | ✅ (estimates); 🎲 bootstrap p |

## Book-specific pitfalls

- **RATS `BOXJENK` default is conditional least squares**, not exact ML (the `MAXL` option gives
  ML). The book's ARMA numbers are CLS. Stata's `arima, condition` reproduces them; StatsPAI has
  only exact ML (and `css_ml`). Compare StatsPAI ML with Stata ML (✅) and report the book/CLS
  values as context; file the missing CLS option as a gap.
- **Subset lags.** Many of Enders' models use lag lists (`ar=‖1,2,7‖`, `ma=‖1,7‖`,
  `%mvgavge{1 7}`). Stata handles them (`ar(1 2 7)`, `ma(1 7)`); `sp.arima` and `sp.garch` cannot
  (`order=([1,3],0,0)` raises a TypeError). These are the main StatsPAI gaps of the book.
- **Sample alignment.** Enders fixes the start (`1961:4`, `1979:4`, `1962:3`) so all models in a
  table use the same observations. Use `if tin(1961q4,)` in Stata and the same rows in Python.
- **Information criteria.** Enders/RATS: AIC = T ln(SSR) + 2n, SBC = T ln(SSR) + n ln T (single
  equation); for VARs T ln det Σ + 2N or + N ln T. Compute them as scalars from the same SSR/Σ on both
  sides; Stata's `estat ic` uses −2 ln L.
- **RATS GARCH defaults.** RATS initialises the variance with the sample variance of the OLS
  residuals and regresses on the listed regressors (`rate{1 2}` in the mean, not AR disturbances).
  Stata `arch` and `sp.garch(presample="stata")` share their own presample; the book's numbers
  differ in the 3rd–4th digit. Reparameterise the mean constant when comparing AR means.
- **Bootstrap p-values.** `@threshtest(nreps=...)` (Hansen) bootstraps; the seed is RATS's. Report
  statistics as ✅ and p-values as 🎲 (StatsPAI `n_boot` vs NumPy draws; Stata has no bootstrap
  threshold test).
- **Excel formats.** `y_break`, `sim_2`, `lstar` are Excel 5 files that need `xlrd` (in
  `requirements.txt` now). Stata `import excel` reads them; prefer the CSV route.
- **Missing values in daily FX data** are forward-filled in p169/p173
  (`%if(%valid(x), x, x{1})`); do the same before differencing.
- **`exrates_daily` Swiss franc** is inverted (`sw = 1/sw`).
- **SSC packages:** none required for the ✅ rows. `zandrews`, `hegy4`, `xtbreak` are not
  installed; the rows that would need them are ⛔.

## StatsPAI gaps found while planning

- `sp.arima`: no subset AR/MA lag lists; no conditional-least-squares (CLS/CSS) estimation; no
  transfer-function (rational distributed lag) inputs.
- `sp.garch`: no MA terms or subset lags in the mean; no exogenous regressors in the mean or
  variance equation; no IGARCH (sum-to-one) constraint.
- No multivariate GARCH (CCC, DCC, DVECH, BEKK).
- No ψ-weights / impulse response of a univariate ARMA.
- No panel unit-root test (IPS-type) and no seasonal unit-root test (HEGY).
- No Perron (1989/1997) break unit-root tests beyond `sp.zivot_andrews`.
- No bootstrap Hansen sup-F threshold test returned with the `sp.threshold` fit (check `n_boot`
  output: if it gives a p-value, this gap is closed).
- No neural-network time-series model (RATS `nnlearn`).

## Suggested order

1. `ch04_trends.py` (M): OLS/ADF/DF-GLS/HP — mostly ✅, sets up CSV and dates.
2. `ch06_cointegration.py` (S–M): EG, Johansen, VECM (Becketti templates).
3. `ch05_multiequation.py` (M): VAR, SVAR B-model, Blanchard–Quah.
4. `ch02_stationary.py` (M): ARMA (ML vs CLS note), rolling forecasts, CUSUM.
5. `ch07_nonlinear.py` (L): threshold, LSTAR NLS, Enders–Granger, breaks.
6. `ch03_volatility.py` (L): GARCH variants; many Stata-only rows.
7. `ch01_difference_equations.py` (S, figure only).
