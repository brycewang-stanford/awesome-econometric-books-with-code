# Porting plan: Daníelsson, *Financial Risk Forecasting*

Status: **done** (2026-12-08): 9 chapter scripts, 54 results compared — 51 ✅ · 2 ⚠️ · 1 ❌
(all three from `sp.garch`'s stationarity constraint in 13 of 94 rolling windows). Daníelsson
(Wiley, 2011) forecasts market risk (volatility, VaR, ES, backtests, EVT) with short R/MATLAB
listings; the port covers the R listings of Chapters 1–9.

Where the port departs from this plan:

- Ids: `ex1_5_acf2` (ACF of y²), `ex2_1_*_ll` (log likelihoods), `ex2_3_gjr` + `ex2_3_aparch_d2`,
  `ex3_3_ewma_head`/`_tail`, `ex5_25_var`/`_ll`, `ex7_9_bond_sim8`, `ex8_5_garch_var`/`_ll`/`_persist`,
  `ex8_13_<model>` (one id per model with the four test numbers), `ex8_17_nes` (both models).
- The GARCH models of Chapters 5 and 8 are fitted to the returns in percent on both sides.
- The rolling GARCH is fitted on every 50th window (94 fits): `sp.garch` takes 0.35 s per fit, the
  full 4676-window loop half an hour. The GARCH violation ratio and coverage tests are not computed.
- Stata fits each window on its own (`keep`), not with `arch ... in t1/t2` (different presample),
  and keeps the better of an NR and a BHHH→NR fit (NR stops at a lower local maximum in one window).
- ES by integration: Stata uses Mata `Quadrature()` from −40 instead of −∞.
- DCC: Stata's `mgarch dcc` finds no feasible start on these data, so there is no reference for it.

## Scope

- Book's code: [`original/`](original/) holds the listings of Chapters 1–9 and the appendix in
  four languages (`chNN.R`, `chNN.m`, `chNN.py`, `chNN.jl`), with a `# ---- Listing n.m/n.m+1`
  comment before each listing. **Port the R files** (the book's own code; R and MATLAB listings
  are pairs with the same numbers). `chNN.py` is a useful cross-check for NumPy idioms, but it is
  empty for Listings 3.5–3.10.
- Data module: [`frf_data.py`](frf_data.py), `read("index")` (5677 prices, column `Index`) and
  `read("stocks")` (5677 × 3, columns `A`, `B`, `C`). Both are simulated prices published by the
  author; every listing works with log returns `diff(log(price))`, so N = 5676.
- Planned scripts: 9 chapter scripts (`ch01`–`ch09`), about 51 example ids in 43 table rows.
  47 ids can be checked against Stata (✅; simulations use draws exported from Python); 4 are ⛔
  (APARCH, GO-GARCH, DCC, t MLE: StatsPAI gaps, Stata can compute 3 of them).
- Out of scope: the appendix (`appendix.R`, an introduction to R: printing, sequences, loops);
  plots (`plot`, `qqPlot`, `matplot`); timing code (`Sys.time()`).
- Most numbers in this book are plain arithmetic on returns (sorting, `sd`, `qnorm`, EWMA
  recursions). StatsPAI has no VaR/ES/backtest functions, so those are computed with NumPy/SciPy in
  the script and compared as scalars (`pnum`/`psc` in Stata). Use StatsPAI wherever it has the
  estimator: `sp.sumstats`, `sp.corrgram`, `sp.ljungbox`, `sp.pwcorr`, `sp.garch` (and
  `GARCHResult.forecast` / `.value_at_risk`).

Helpers to copy, not to rewrite: `books/tsay-financial-data-r/tsfit.py` (`Fit`, `scalars`,
`arch_fit` that orders `sp.garch` output as Stata's `arch` exports it, `ln(nu-2)` for the t
degrees of freedom) and `books/tsay-financial-data-r/stata/{pnum,parch,pall}.ado`. Put them in a
book-local `frffit.py` and `stata/`.

## Chapter plan

Book chapters: 1 financial markets, prices and risk; 2 univariate volatility; 3 multivariate
volatility; 4 risk measures; 5 implementing risk forecasts; 6 analytical VaR for options and
bonds; 7 simulation methods for VaR; 8 backtesting and stress testing; 9 extreme value theory.
Script numbers = book chapter numbers.

The Stata side needs the returns as Python computes them: add `write_csv()` to `frf_data.py`
writing `index.csv` / `stocks.csv` (prices) to `<cache>/csv/` with `%.17g`, and build the returns
in each do-file (`gen double y = ln(Index) - ln(Index[_n-1])`).

### ch01_financial_markets.py — prices, returns and stylised facts

Original code: `original/ch01.R` (35 lines). Data: `read("index")`, `read("stocks")`.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex1_3_stats | mean, sd, min, max, skewness, kurtosis of y | ch01.R:6-14 | `sp.sumstats(df, vars=["y"], stats=["mean","sd","min","max","skewness","kurtosis"], output="numeric")` | `summarize y, detail` | ✅ |
| ex1_3_jb | Jarque–Bera statistic (`tseries::jarque.bera.test`) | ch01.R:15 | none (compute `n*(S^2/6+(K-3)^2/24)` from ex1_3_stats) | same formula from `r(skewness)`, `r(kurtosis)`, `r(N)` | ✅ scalar |
| ex1_5_acf | ACF of y and y², lags 1–20 | ch01.R:21-22 | `sp.corrgram(y, lags=20)` (AC column) | `corrgram y, lags(20)` → `r(AC)` | ✅ |
| ex1_5_lb | Ljung–Box Q(20) of y | ch01.R:23 | `sp.ljungbox(y, lags=20)` | `wntestq y, lags(20)` → `r(stat)`, `r(p)` | ✅ |
| ex1_5_lb2 | Ljung–Box Q(20) of y² | ch01.R:24 | `sp.ljungbox(y**2, lags=20)` | `wntestq y2, lags(20)` | ✅ |
| ex1_9_cor | correlation matrix of the 3 stock returns | ch01.R:33-35 | `sp.pwcorr(df, vars=["A","B","C"], output=...)` | `correlate A B C` → `r(C)` | ✅ (3 scalars) |

QQ plots (ch01.R:26-30) are not covered (plots).

### ch02_univariate_volatility.py — ARCH and GARCH

Original code: `original/ch02.R` (24 lines). Data: `y = 100*diff(log(Index))`, then demeaned
(`y = y - mean(y)`), and every model has **no mean** (`include.mean = FALSE`).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1_garch | GARCH(1,1), normal | ch02.R:6-8 | `sp.garch(y, p=1, q=1, mean=False, vce="oim")` | `arch y, noconstant arch(1) garch(1)` + NR options | ✅ |
| ex2_1_arch | ARCH(1), normal | ch02.R:9-11 | `sp.garch(y, p=0, q=1, mean=False, vce="oim")` | `arch y, noconstant arch(1)` | ✅ |
| ex2_1_garch_t | GARCH(1,1), Student t | ch02.R:12-15 | `sp.garch(y, mean=False, dist="t", vce="oim")` | `arch y, noconstant arch(1) garch(1) distribution(t)` | ✅ (t df as `ln(nu-2)` via `arch_fit`) |
| ex2_3_aparch | APARCH(1,1), δ estimated | ch02.R:18-20 | no StatsPAI function | `arch y, noconstant aparch(1) pgarch(1)` | ⛔ StatsPAI gap |
| ex2_3_aparch_d2 | APARCH(1,1) with δ = 2 fixed | ch02.R:21-24 | `sp.garch(y, mean=False, model="gjr")` — APARCH with δ=2 is GJR reparametrised: α_gjr = α(1−γ)², γ_gjr = 4αγ | `arch y, noconstant arch(1) tarch(1) garch(1)` | ✅ for the GJR form and the log likelihood; report the APARCH (α, γ) by the mapping in a note |

### ch03_multivariate_volatility.py — EWMA, GOGARCH, DCC

Original code: `original/ch03.R` (47 lines). Data: returns of stocks `A` and `B`, each demeaned
(ch03.R:1-7).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_3_ewma | EWMA (λ = 0.94) covariance recursion and correlation; book prints head/tail of `EWMArho` | ch03.R:9-20 | none (NumPy recursion, starting from `cov(y)`) | the same recursion in a `forvalues` loop or Mata | ✅ scalars (first 6 and last 6 values) |
| ex3_5_gogarch | GO-GARCH (rmgarch) | ch03.R:22-31 | no StatsPAI function | none built in | ⛔ |
| ex3_7_dcc | DCC(1,1) with GARCH(1,1) margins; correlation path | ch03.R:33-42 | no StatsPAI function | `mgarch dcc (A B = , noconstant), arch(1) garch(1)` | ⛔ StatsPAI gap (Stata can) |

### ch04_risk_measures.py — VaR and ES of the standard normal

Original code: `original/ch04.R` (7 lines).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1 | VaR = −Φ⁻¹(p), ES = φ(Φ⁻¹(p))/p for p ∈ {0.5, 0.1, 0.05, 0.025, 0.01, 0.001} | ch04.R:1-7 | none (SciPy `norm`) | `invnormal()`, `normalden()` | ✅ (12 scalars) |

### ch05_implementing_risk_forecasts.py — HS, normal, t, EWMA and GARCH VaR/ES

Original code: `original/ch05.R` (94 lines). Data: `y = diff(log(stocks))` (5676 × 3), p = 0.01,
portfolio value 1000; `y1 = y[,1]`, weights w = (0.3, 0.2, 0.5).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_3_hs | univariate historical-simulation VaR: `-sort(y1)[ceiling(n*p)]*1000` | ch05.R:7-12 | none (NumPy) | `sort y1`, take obs `ceil(_N*0.01)` | ✅ |
| ex5_5_hs_port | HS VaR of the portfolio | ch05.R:14-19 | none | `gen yp = 0.3*A+0.2*B+0.5*C` then as above | ✅ |
| ex5_7_es_hs | HS ES: mean of the `op` smallest | ch05.R:21-23 | none | `summarize y1 in 1/op` after sorting | ✅ |
| ex5_9_normal | normal VaR with `sd(y1)` | ch05.R:25-28 | `sp.sumstats` for sd | `summarize`, `invnormal(0.01)` | ✅ |
| ex5_11_port_normal | portfolio normal VaR, σ_p = √(w'Σw) | ch05.R:30-33 | none | `correlate A B C, covariance` → `r(C)`, Mata | ✅ |
| ex5_13_t | Student-t VaR from `QRM::fit.st` (ML of location, scale, ν) | ch05.R:35-42 | no StatsPAI function for a t MLE | `mlexp` with the t log density (location-scale) | ⛔ StatsPAI gap (Stata can) |
| ex5_15_es_normal | normal ES | ch05.R:44-47 | none | `normalden(invnormal(.01))/.01` | ✅ |
| ex5_17_es_int | ES by numerical integration (`integrate`) | ch05.R:49-53 | none (`scipy.integrate.quad`) | closed form −σφ(q)/p (same number) | ✅ (note: tolerance of `integrate`, expect ≤1e-8) |
| ex5_19_ma | MA normal VaR (window 20) for the last 6 days | ch05.R:55-63 | none (pandas `rolling(20).std()`) | loop over the last 6 windows | ✅ (6 scalars) |
| ex5_21_ewma | EWMA VaR from the variance recursion | ch05.R:65-72 | none | `forvalues` / Mata recursion | ✅ |
| ex5_23_ewma_port | three-asset EWMA covariance → portfolio VaR | ch05.R:74-81 | none | Mata recursion | ✅ |
| ex5_25_garch | GARCH(1,1) (no mean) on y1, one-step σ²_{T+1}, VaR | ch05.R:83-94 | `sp.garch(y1, mean=False, vce="oim")`, `.forecast(1)` | `arch y1, noconstant arch(1) garch(1)`, `predict double h, variance dynamic(.)` / build σ²_{T+1} = ω+αε_T²+βσ_T² | ✅ (estimates + VaR scalar) |

### ch06_analytical_var_options.py — Black–Scholes

Original code: `original/ch06.R` (15 lines).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_3 | call, put, delta call/put, gamma for X=90, P=100, r=0.05, σ=0.2, T=0.5 | ch06.R:1-15 | none (SciPy) | `normal()`, `normalden()` | ✅ (5 scalars) |

### ch07_simulation_var.py — Monte Carlo VaR for bonds and options

Original code: `original/ch07.R` (144 lines). R draws with `set.seed(12)`, `set.seed(1)` and
`MASS::mvrnorm`; NumPy cannot reproduce R's draws. Follow the repo rule: **draw once in Python
with a fixed seed, write the draws to the cache (`.dta` via `pandas.to_stata` is fine for 10⁷
rows), and let Stata read them**; the results are then identical, not Monte Carlo. The book's own
numbers will differ in the simulation digits; say so in the first markdown cell.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_5_bond | bond price from the yield curve | ch07.R:12-22 | none | `forvalues` sum | ✅ |
| ex7_9_bond_sim | simulated bond prices (S = 8 and S = 50000), mean-corrected | ch07.R:24-52 | none | same draws read from CSV | ✅ (mean, sd, 1% quantile of SP) |
| ex7_11_bs | Black–Scholes call (P0=50, X=40) | ch07.R:59-66 | none | as ex6_3 | ✅ |
| ex7_13_bs_sim | Monte Carlo call price, S = 10⁶ | ch07.R:68-78 | none | same draws | ✅ |
| ex7_17_var | simulated VaR of a stock, S = 10⁷, `q[p*S]` | ch07.R:87-98 | none | same draws, `sort`, index `p*S` | ✅ |
| ex7_19_opt_var | simulated option VaR | ch07.R:100-108 | none | same draws | ✅ |
| ex7_21_port | VaR of stock + call + put (Example 7.3) | ch07.R:110-119 | none | same draws | ✅ |
| ex7_25_two_asset | two-asset VaR from bivariate normal draws | ch07.R:121-137 | none | same draws | ✅ |
| ex7_27_two_asset_opt | two assets with an option | ch07.R:139-144 | none | same draws | ✅ |

Listing 7.3 (printing random numbers) and 7.15 (density plots) are not covered.

### ch08_backtesting.py — VaR backtests (EWMA, MA, HS, GARCH) and ES backtest

Original code: `original/ch08.R` (120 lines). Data: `y = diff(log(Index))` (5676), estimation
window WE = 1000, p = 0.01, so 4676 forecast days.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_3_init | EWMA variance after the burn-in (`s11` after t = 2..WE) | ch08.R:5-15 | none | loop | ✅ |
| ex8_7_vr_ewma, ex8_7_vr_ma, ex8_7_vr_hs | violation ratio and sd of the VaR series for EWMA, MA (window sd), HS | ch08.R:17-46 | none (NumPy rolling) | Mata loop over t | ✅ (2 scalars each) |
| ex8_7_vr_garch | VR and VaR sd of the rolling GARCH(1,1) | ch08.R:31-36, 41-46 | `sp.garch(window, mean=False)` refitted 4676 times | `arch` in a loop (4676 fits, long: pass `timeout_ms`) | ✅, see pitfalls |
| ex8_13_bern_ewma … ex8_13_bern_garch, ex8_13_ind_ewma … ex8_13_ind_garch (one per model of ex8_7) | Bernoulli coverage (Kupiec) and independence (Christoffersen) LR statistics and p-values, 4 models | ch08.R:50-96 | none (NumPy port of `bern_test`, `ind_test`) | same formulas in Mata | ✅ (4 × 4 scalars) |
| ex8_17_nes | normalised ES backtest, EWMA and HS | ch08.R:98-120 | none | Mata | ✅ (2 scalars) |

### ch09_extreme_value.py — Hill estimator

Original code: `original/ch09.R` (5 lines). `y` is the index returns of Listing 8.1 (the
listing does not load data itself).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_hill | Hill tail index with CT = 100 | ch09.R:1-5 | no StatsPAI function (NumPy) | `sort y`, `summarize` of `ln(y/y[101])` in 1/100 | ✅ (note as StatsPAI gap) |

## Book-specific pitfalls

- **Scale of the returns.** Chapter 2 fits GARCH to `100*returns` (demeaned); Chapters 5 and 8
  fit it to raw returns (variance ~1e-4). Stata `arch` and `sp.garch` may both converge poorly at
  the raw scale: check the log likelihood on both sides; if needed, fit on `100*y` on both sides
  and rescale ω by 1e-4 (the VaR is unchanged) — and say so in a note.
- **rugarch versus Stata.** rugarch starts the variance recursion at the sample mean of ε² and
  reports its own ("robust") SEs next to the plain ones. The repo compares with Stata
  (`sp.garch(presample="stata")` is the default, `vce="oim"` with `technique(nr)`), so the book's
  printed estimates differ in the 3rd–4th digit. Explain this once in each GARCH chapter.
  `solver = "hybrid"` only changes how rugarch searches.
- **Stata `arch` options** (repo-wide lessons): `technique(nr) nrtolerance(1e-7) tolerance(1e-12)
  ltolerance(1e-14) iterate(100)`; with `technique(nr)` the SEs are OIM.
- **Moments.** `moments::skewness`/`kurtosis` (Listing 1.3) are population moments and the
  kurtosis is *raw* (≈ 3 for a normal), as Stata's `summarize, detail`. `tseries::jarque.bera.test`
  uses the same moments. `sp.sumstats(..., stats=["skewness","kurtosis"])` also reports raw
  kurtosis (checked on StatsPAI 1.47.0: ≈ 3.006 for 20 000 normal draws).
- **HS indexing.** R is 1-based: `ys[op]` with `op = ceiling(n*p)` is `ys[op-1]` in NumPy; in Stata
  the `op`-th observation after `sort`.
- **Listing 8.15 reuses `s11`.** The ES backtest continues the EWMA variance from where the VaR
  backtest loop stopped (it is not reset to the burn-in value). Reproduce this exactly and say so.
- **Rolling GARCH cost.** 4676 refits run in CI too (`tools/compare.py` executes the script). If
  that is too slow, compute the full rolling GARCH in a helper that caches the forecasts to
  `<cache>/sim/garch_var.csv` *written by Python* (never a Stata file), or compare every 10th
  window and say so. Keep EWMA/MA/HS on all 4676 days.
- **Simulations (Ch. 7):** draw in Python, export, Stata reads (see the chapter). Do not compare
  against R's printed numbers.
- The data are simulated prices published without a version; `frf_data.py` takes the current
  files (last changed May 2023). If the author changes them, all numbers move together.

## StatsPAI gaps found while planning

- No APARCH in `sp.garch` (`model` is `garch`, `gjr`, `egarch`); Stata has `aparch()`.
- No multivariate GARCH (DCC, GO-GARCH); Stata has `mgarch dcc`.
- No maximum-likelihood fit of a Student-t (location-scale) distribution (`QRM::fit.st`).
- No VaR/ES helpers beyond `GARCHResult.value_at_risk`: historical simulation, normal/t ES,
  EWMA (RiskMetrics) variance, and the Kupiec/Christoffersen backtests are hand-written here.
- No Hill estimator / EVT tail-index function.
- No Jarque–Bera test (`sp.sktest` is the D'Agostino-type test of Stata's `sktest`).

## Suggested order

1. ch04, ch06 (S): closed forms, set up `frffit.py` and the do-file skeleton.
2. ch01 (S): descriptive statistics, ACF, Ljung–Box with StatsPAI.
3. ch02 (M): the GARCH fits; reuse Tsay's `arch_fit`/`parch`.
4. ch05 (M): VaR/ES variants; GARCH one-step forecast.
5. ch03, ch09 (S): EWMA correlation, Hill.
6. ch07 (M): simulations with draws exported to Stata.
7. ch08 (L): rolling backtests; the GARCH loop is the slow part.
