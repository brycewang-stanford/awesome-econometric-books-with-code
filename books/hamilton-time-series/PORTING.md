# Porting plan: Hamilton, *Time Series Analysis*

Status: done (2026-12-08): 9 chapter scripts, 93 checked results (88 ✅ · 3 ⚠️ · 2 ❌); ch03 and ch15 not written (see README, Not covered). Hamilton (Princeton, 1994) is the graduate time-series text; the port covers
the 16 RcompHam94 demo scripts (the book's numbered examples that the R companion reproduces).

## Scope

- Book's code: [`original/RcompHam94/demo/pN.R`](original/RcompHam94/demo/), one R script per
  book page N (pp. 4, 5, 15, 50, 51, 55, 112, 167, 376, 410, 448, 489, 582, 647, 660, 697), 1153
  lines; `doc/pN.H` explains each. Hamilton's own RATS code is not available (see README, Gaps).
- Data module: [`ham_data.py`](ham_data.py), `read(name)` for `coninc`, `fedfunds`, `gnp1996`,
  `gnpdata`, `gnptbill`, `indprod`, `ppp`. The zooreg series carry R's time as the index
  (`1951.0, 1951.25, ...`); `gnp1996`/`indprod` have a date column.
- Planned scripts: 11 chapter scripts, 43 example ids: 38 checkable against Stata (✅),
  1 approximate (⚠️), 1 Monte Carlo (🎲), 3 not comparable (⛔).
- Out of scope: plots; pp. 4, 5, 15 (dynamic multipliers of a made-up difference equation: pure
  arithmetic, put the numbers in `ch01` as NumPy scalars only if cheap); p. 51 (6 lines, a plot).
- Script numbers = book chapter numbers (pages map to chapters: p. 50–55 ch3, p. 112 ch4, p. 167
  ch6, p. 376 ch13, p. 410 ch14, p. 448 ch15, p. 489 ch17, p. 582 ch19, p. 647 ch20, p. 660
  ch21, p. 697 ch22).

Helpers to copy (book-local `hamfit.py` and `stata/`):

- `books/shumway-stoffer-time-series/ssfit.py` (`Fit`, `scalars`, `vector`, `acf_fit`) and
  `stata/{pacf.ado, pmatrix.ado, pnum.ado, pall.ado}`: ACF and Yule–Walker PACF exported in the
  same layout on both sides.
- `books/tsay-financial-data-r/stata/{parch.ado, parima.ado, ts_setup.do}`: `arch`/`arima`
  export and the optimizer settings (`global tight technique(nr) nrtolerance(1e-7)
  tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)`).
- `books/becketti-time-series-stata/stata/{plc.ado, pnl.ado, psum.ado}` for `lincom`/`nlcom`
  results (Wald F of the DF regressions, implied roots).
- Monte Carlo: `books/the-effect/stata/mcrun.ado`.

Stata reads the series from CSV: add `write_csv()` to `ham_data.py` (`%.17g`, with a `t` column
for R's time) and `tsset` a quarterly/monthly date in each do-file.

## Chapter plan

### ch03_stationary_arma.py — Stationary ARMA processes (pp. 50, 55)

Original code: `p50.R` (60 lines), `p55.R` (59 lines). Data: simulated (`rnorm`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_50_sim | simulated white noise, MA(1), AR(1) paths (Fig. 3.1–3.2) and their sample moments | p50.R:1-60 | NumPy draws; `sp.corrgram(x, lags=20)["AC"]` | Stata reads the draws: `corrgram x, lags(20)` | ✅ (draws shared via CSV) |
| ex3_55_acf | theoretical ACF of the ARMA examples (Fig. 3.3–3.4) | p55.R:1-59 | no StatsPAI function (ARMAacf) | no Stata command (Mata `polyroot`/recursion) | ⛔ document; NumPy only |

### ch04_forecasting.py — Sample ACF and PACF of GNP growth (p. 112)

Original code: `p112.R` (49 lines). Data: `read("gnp1996")`, `Quarter` 1947-01-01..1988-10-01,
`y = diff(log(GNPH))` (167 obs).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_112_acf | sample autocorrelations, lags 1–20, demeaned, divisor T | p112.R:3-12, 42-43 | `sp.corrgram(y, lags=20)["AC"]` | `corrgram y, lags(20)` (AC column) | ✅ |
| ex4_112_pacf | PACF by solving the Yule–Walker equations Γ_m α = γ | p112.R:13-24, 45-46 | `sp.corrgram(y, lags=20, pac="yw")["PAC"]` | `pac y, yw lags(20)` via `pacf.ado` | ✅ |

### ch06_spectral.py — Spectral analysis of industrial production (p. 167)

Original code: `p167.R` (63 lines). Data: `read("indprod")`, `Month` 1947-01..1989-11,
`IPMFG6`; level, `100*diff(log)`, `100*diff(log, 12)`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_167_raw | sample spectrum of the level from all T−1 autocovariances [6.2.5] | p167.R:8-25 | `sp.periodogram(x, method="raw", taper=0, detrend=None)` (check the argument for no detrending) | `pergram x, generate(p)` rescaled; or the Mata port `books/shumway-stoffer-time-series/stata/ss_mvspec.do` | ✅ (scale: Hamilton divides by 2π; `pergram` reports log of a standardised periodogram — compare after converting) |
| ex6_167_bartlett | Bartlett-window estimate, q = 12, of growth and yearly growth | p167.R:12-16, 26-27 | no StatsPAI function (only modified Daniell smoothing) | Mata (weights 1 − j/(q+1)) | ⛔ StatsPAI gap |
| ex6_167_daniell | `spectrum(span=10/6/20)` (modified Daniell, R default taper 0.1, detrend) | p167.R:46-53 | `sp.periodogram(x, method="smoothed", spans=10, taper=0.1, detrend="linear", fast=True)` | Mata port `ss_mvspec.do` | ✅ |

### ch13_kalman.py — Kalman filter MLE: income and consumption (p. 376)

Original code: `p376.R` (125 lines: `kalman()` at 1-45, model at 46-77, `optim` at 78-81,
smoother at 82-125). Data: `read("coninc")`, `YGR = diff(log(GYD82))`, `CGR = diff(log(GC82))`,
both demeaned (170 obs).

Model: common AR(1) factor c_t and two idiosyncratic AR(1) states; `y_i = g_i c_t + s_i + r_i e`.
10 parameters (`phic, phi1, phi2, g1, g2, sigc, sig11, sig22, r11, r22`), stationary initial
covariance (p. 381).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_376_mle | ML estimates and log likelihood | p376.R:46-81 | `sp.statespace(Y, build, start, vce="hessian")` with the build of p376.R:56-71 | `sspace` with the same state and observation equations (`(c L.c, state noconstant) (s1 L.s1, state noconstant) ... (y1 c s1, noconstant) ...`), `covstate(diagonal) covobserved(diagonal)`; or `dfactor (y1 y2 = , ar(1) noconstant) (f = , ar(1))` if the observation noise is dropped | ✅ (signs of g and the factor are identified only up to sign: normalise) |
| ex13_376_smooth | smoothed common factor | p376.R:82-125 | `res.smoothed_states` (check the attribute) | `predict c_s, states smethod(smooth) equation(c)` | ✅ |
| ex13_376_r | measurement noise r11, r22 | — | as above | as above | ⚠️ likely at the boundary (0): note, compare log likelihood |

### ch14_gmm.py — GMM for a Student t (p. 410)

Original code: `p410.R` (63 lines). Data: `Y <- rt(500, 10)` (no seed).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex14_410_ml | ML of ν by `optimize` | p410.R:1-5 | no StatsPAI t-distribution MLE (use `scipy.stats.t.fit` with loc/scale fixed, or `sp.gmm` with the score) | `mlexp (lnt(`nu', y)...)` — write `mlexp (lngamma((`nu'+1)/2) - lngamma(`nu'/2) - .5*ln(_pi*`nu') - (`nu'+1)/2*ln(1+y^2/`nu'))` | ✅ on NumPy draws written to CSV |
| ex14_410_mom | method of moments ν = 2μ₂/(μ₂−1) | p410.R:6-8 | NumPy | `summarize` then `display` | ✅ |
| ex14_410_gmm | two-step GMM with moments E[Y²], E[Y⁴] (`optimize` over ν, W = I then S⁻¹) | p410.R:10-63 | `sp.gmm(moment_fn, theta0=[10])` (two-step) | `gmm (y^2 - {nu}/({nu}-2)) (y^4 - 3*{nu}^2/(({nu}-2)*({nu}-4))), winitial(identity) twostep` | ✅ on shared draws |
| ex14_410_mc | repeat over draws (sampling distribution) | — | — | — | 🎲 only if the port adds an MC; otherwise skip |

### ch15_long_memory.py — GPH (p. 448)

Original code: `p448.R` (9 lines). Data: `read("gnptbill")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex15_448_gph | `fdGPH` d estimates for log GNP and the T-bill rate | p448.R:5-8 | no StatsPAI function (GPH / fractional d) | no built-in (`arfima` is ML, a different estimator; SSC `gphudak` not installed) | ⛔ StatsPAI gap → document |

### ch17_unit_roots.py — Dickey–Fuller and Phillips–Perron tests (p. 489)

Original code: `p489.R` (155 lines). Data: `read("gnptbill")`, 1947Q1–1989Q1; `i` = T-bill rate,
`y = 100*log(GNP)`; `tt` = 1..T.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex17_3_case1 | `i_t = ρ i_{t−1}` (Case 1), ρ̂, se, T(ρ̂−1), t | p489.R:22-29 | `sp.regress("i ~ 0 + L_i", d)` | `regress i L.i, noconstant` | ✅ |
| ex17_4_case2 | Case 2 with constant | p489.R:30-46 | `sp.regress("i ~ L_i", d)` | `regress i L.i` | ✅ |
| ex17_1_df_urdf | `ur.df` none/drift, lags 0, on `i` | p489.R:47-57 | `sp.unitroot(i, test="adf", trend="n"/"c", lags=0)` | `dfuller i, noconstant lags(0)` / `dfuller i, lags(0)` | ✅ |
| ex17_5_case4 | Case 4 on GNP: `y ~ 1 + L(y) + tt`, F test (ρ=1, δ=0) | p489.R:63-76 | `sp.regress("y ~ L_y + tt", d)`; F via `sp.test` / Wald on the result | `regress y L.y tt` then `test (L.y = 1) (tt = 0)` | ✅ |
| ex17_5_urdf | `ur.df(y, type="trend", lags=0)` | p489.R:77-78 | `sp.unitroot(y, test="adf", trend="ct", lags=0)` | `dfuller y, trend lags(0)` | ✅ |
| ex17_6_pp_case2 | PP Z_ρ, Z_t by hand, q = 4 Newey–West (Case 2, T-bill) | p489.R:80-98 | `sp.unitroot(i, test="pp", trend="c", lags=4)` | `pperron i, lags(4)` | ✅ |
| ex17_6_urpp | `ur.pp(type="Z-tau", model="constant"/"trend", use.lag=4)` | p489.R:99-103 | `sp.unitroot(..., test="pp", trend="c"/"ct", lags=4)` | `pperron i, lags(4)`; `pperron y, trend lags(4)` | ✅ |
| ex17_7_adf_tbill | ADF with 4 lagged differences, constant; F test | p489.R:106-118 | `sp.regress("i ~ D_i_L1 + ... + L_i", d)`; `sp.unitroot(i, test="adf", trend="c", lags=4)` | `regress D.i L(1/4)D.i L.i`; `dfuller i, lags(4) regress` | ✅ |
| ex17_8_adf_gnp | ADF with 4 lags, constant + trend; F (ρ=1, δ=0) | p489.R:119-134 | as above with `trend="ct"` | `dfuller y, trend lags(4) regress`; `test` | ✅ |
| ex17_2_urdf4 | `ur.df(lags=4)` drift/trend | p489.R:135-139 | `sp.unitroot(..., lags=4)` | `dfuller ..., lags(4)` | ✅ |

### ch19_cointegration.py — Purchasing power parity and consumption (p. 582)

Original code: `p582.R` (142 lines). Data: `read("ppp")` 1973:1–1989:10, `pstar`, `p`, `ner`
(100·log relative to the first month), `rer = p − ner − pstar`; `read("coninc")` (lines 85-142).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex19_2_adf | ADF, 12 lagged differences, constant + trend, for p, pstar, ner, rer; F test | p582.R:12-40 | `sp.unitroot(x, test="adf", trend="ct", lags=12)`; F via `sp.regress` + Wald | `dfuller x, trend lags(12) regress`; `test` | ✅ |
| ex19_2_pp_rer | PP on rer with q = 12 | p582.R:41-58 | `sp.unitroot(rer, test="pp", trend="c", lags=12)` | `pperron rer, lags(12)` | ✅ |
| ex19_1_ar13 | AR(13) by OLS for rer and its impulse response | p582.R:59-68 | `sp.regress` on 13 lags; IRF by recursion in NumPy | `regress rer L(1/13).rer`; IRF in Mata | ✅ (coefficients); IRF ✅ as a NumPy-vs-Mata scalar list |
| ex19_3_coint | cointegrating regression p ~ 1 + ner + pstar | p582.R:70 | `sp.regress("p ~ ner + pstar", d)` | `regress p ner pstar` | ✅ |
| ex19_3_resid_pp | PP test (no constant) on the residuals, q = 12 | p582.R:71-84 | `sp.unitroot(u, test="pp", trend="n", lags=12)` | `pperron u, noconstant lags(12)` | ✅ (critical values are Engle–Granger, not DF: report the statistic only) |
| ex19_2_coninc_eg | c ~ 1 + y, residual ADF with 6 lags | p582.R:85-115 | `sp.regress`; `sp.unitroot(u, test="adf", trend="n", lags=6)`; also `sp.engle_granger` | `regress c y`; `dfuller u, noconstant lags(6)` | ✅ |
| ex19_3_dols | dynamic OLS c ~ 1 + y (+ tt) + Δy leads/lags −4..4, and the corrected se | p582.R:116-142 | `sp.regress` with lead/lag columns; long-run variance `sp.lrvar` | `regress c y F(-4/4).D.y` (± tt); `newey`-type correction in Mata | ✅ (coefficients); ⚠️ the AR-based se correction (lines 120-140) as a scalar |

### ch20_johansen.py — Johansen ML on PPP (p. 647)

Original code: `p647.R` (79 lines). Data: `read("ppp")` 1973:2–1989:10, (p, ner, pstar).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex20_3_eig | Johansen eigenvalues by hand (auxiliary regressions, K = 12, unrestricted constant) | p647.R:3-30 | `sp.johansen(d, ["p","ner","pstar"], lags=12, trend="c")` (check whether `lags` counts levels lags as `ca.jo` K and Stata `lags()`; Becketti's port used the Stata convention) | `vecrank p ner pstar, lags(12) trend(constant) max` | ✅ |
| ex20_3_cajo | `ca.jo(type="eigen", ecdet="none", K=12)` statistics | p647.R:37-39 | same | `vecrank ..., lags(12) max` | ✅ |
| ex20_3_beta | first cointegrating vector normalised on p | p647.R:42-50 | `sp.vec(d, [...], lags=12, rank=1, trend="c")` β | `vec p ner pstar, lags(12) rank(1)` (`_ce1` coefficients) | ✅ |
| ex20_4_lr_h1 | LR test of β restricted to H (D matrices) | p647.R:51-79 | `sp.johansen_lrtest(d, [...], rank=1, lags=12, trend="c", beta=H)` | no `vec` command for β = Hφ with free φ; Mata reduced-rank regression, or `vec, bconstraints()` when H fixes elements | ✅ via `vec ..., bconstraints()` where expressible, else Mata |

### ch21_arch.py — ARCH model of the federal funds rate (p. 660)

Original code: `p660.R` (170 lines). Data: `read("fedfunds")`, 1955:1–2000:12, `FFED`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex21_1_ar1 | AR(1) for the rate by OLS | p660.R:103 | `sp.regress("y ~ L_y", d)` | `regress y L.y` | ✅ |
| ex21_1_lm | regression of û² on 4 lags; F tests on lags 3–4 and 2–4; TR² | p660.R:104-121 | `sp.regress("u2 ~ L(1..4)", d)`; Wald | `regress u2 L(1/4).u2`; `test L3.u2 L4.u2`; `estat archlm, lags(4)` after the AR(1) | ✅ |
| ex21_1_arch2 | AR(1) mean + ARCH(2) by ML (`optim`), QML sandwich SEs [21.1.21] | p660.R:122-133, 15-48 | `sp.garch(y, p=0, q=2, ar=1, vce="oim")` and `vce="robust"` if offered (check) | `arch y, ar(1) arch(1/2) $tight` and `vce(robust)` | ✅ StatsPAI vs Stata; the book's numbers differ (R starts h at ζ for the first m obs and has an exogenous-regressor mean `y ~ 1 + L.y`: convert c = μ(1−φ)) |
| ex21_1_gmm | GMM estimation of the same ARCH (moment vector of p. 664) | p660.R:134-170 | `sp.gmm(moment_fn, theta0)` | `gmm` with the same moment conditions (two-step) | ✅ |

### ch22_markov_switching.py — Hamilton (1989) GNP model (p. 697)

Original code: `p697.R` (111 lines: filter 1-65, `optim` 66-75, smoothing 76-111). Data:
`read("gnpdata")`, 1951Q1–1984Q2; `g = 100*diff(log(GNP))`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex22_4_ols | AR(4) start values by OLS | p697.R:66 | `sp.regress("g ~ L(1..4)", d)` | `regress g L(1/4).g` | ✅ |
| ex22_4_ms | two-state MS-AR(4) with switching mean (μ₁, μ₂, φ₁..φ₄, σ, p₁₁, p₂₂), log likelihood | p697.R:1-75 | `sp.mswitch(g, states=2, model="ar", ar=4, vce="oim", starts=5, seed=...)` | `mswitch ar g, ar(1/4)` with `from()` near StatsPAI's maximum | ✅ (the R likelihood conditions on the first 4 observations like Stata; check the log likelihood first) |
| ex22_4_prob | filtered/smoothed recession probabilities | p697.R:76-111 | result's smoothed probabilities (check attribute) | `predict pr, pr smethod(smooth)` | ✅ |

## Book-specific pitfalls

- **Time index.** ham_data keeps R's time (`1951.25` = Q2). Build Stata dates from the CSV
  (`gen q = yq(floor(t), round(4*(t-floor(t)))+1)`), never from row numbers, because `window()`
  subsets are by date.
- **Sample windows.** Each demo picks its own window (p489: 1947Q1–1989Q1; p582: 1973:1–1989:10;
  p647: 1973:2–1989:10; p660: 1955:1–2000:12; p697: 1951Q1–1984Q2). Use the same rows on both
  sides; differences and lags lose the first observations inside the window (dynlm), not before it.
- **PP tests.** Hamilton's by-hand Z statistics (p489.R:80-98) use the Newey–West Bartlett weights
  with q = 4, as Stata's `pperron, lags(4)` does. `ur.pp(use.lag=4)` agrees. `sp.unitroot(test="pp")`
  must be given `lags=4` explicitly.
- **DF F tests.** The φ₃ statistic (ρ = 1, δ = 0) is a plain Wald F on the DF regression; use
  `test` in Stata after `dfuller ..., regress` (or `regress` directly) and the same restrictions in
  StatsPAI. There is no `sp.unitroot` output for it.
- **Johansen lags.** `ca.jo(K=12)` = 12 lags in levels = Stata `lags(12)`; check `sp.johansen`'s
  `lags` meaning before comparing (one of the two may count lags in differences).
- **ARCH starting values.** RcompHam94 maximises with `optim` (Nelder–Mead) from crude starts; it
  may stop early. Compare StatsPAI with Stata; report the book's numbers only as context.
- **mswitch.** Stata's `mswitch` finds a local maximum from its default starts on this model; pass
  `from()` with StatsPAI's multistart solution, as in the Shumway–Stoffer port.
- **GMM draws.** `rt(500, 10)` has no seed: draw in NumPy with a fixed seed, save to CSV, read in
  Stata. The book's numbers cannot be reproduced.
- **Spectra.** R `spectrum()` tapers 10% and detrends by default; Stata's `pergram` does neither.
  Use the Mata port of `mvspec` from the Shumway–Stoffer book (`ss_mvspec.do`) as the Stata side.

## StatsPAI gaps found while planning

- No theoretical ACF / ψ-weights of an ARMA (R `ARMAacf`, `ARMAtoMA`).
- `sp.periodogram` smooths only with the modified Daniell kernel: no Bartlett (or other lag)
  window estimate.
- No long-memory tools: GPH (`fdGPH`), ARFIMA.
- No maximum-likelihood fit of a univariate distribution (Student t degrees of freedom).
- `sp.garch`: no exogenous regressors in the mean equation (only `ar=`), so a regression mean such
  as `y ~ 1 + x` with ARCH errors cannot be fitted.

## Suggested order

1. `ch17_unit_roots.py` (S): OLS and DF/PP, all ✅, settles the date handling.
2. `ch19_cointegration.py` (M): same tools plus DOLS.
3. `ch04_forecasting.py` (S), `ch20_johansen.py` (M).
4. `ch21_arch.py` (M), `ch22_markov_switching.py` (M: mswitch starts).
5. `ch13_kalman.py` (M: state-space build and sign normalisation), `ch14_gmm.py` (S),
   `ch06_spectral.py` (M), `ch03_stationary_arma.py` (S), `ch15_long_memory.py` (S, ⛔ only).
