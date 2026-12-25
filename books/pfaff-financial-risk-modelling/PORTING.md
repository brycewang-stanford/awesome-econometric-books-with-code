# Porting plan: Pfaff, *Financial Risk Modelling and Portfolio Optimization with R* (2nd ed.)

Status: done (2026-12-08, StatsPAI 1.47.0; refreshed with StatsPAI 1.48.0 on
2026-12-09, which added Chapter 7's GEV and GPD fits): 72 compared; on StatsPAI 1.64.0
(2026-12-26) 71 ✅, 1 ⚠️, no ❌ (see `parity/PARITY.md` and the book's README). Where the port departs
from the plan below:

- Example ids are split finer than planned (one id per series or per table:
  `ex3_2_ccf_<pair>[_abs]`, `ex9_1_garch_<index>`, `ex10_5_<index>`,
  `ex13_11_garch_<currency>`, `ex6_2_var_nor/var_emp/es_nor/es_emp`,
  `ex11_3_wbeta/wtd/select/equity_*`), hence 68 ids instead of 37.
- `ex13_1_adf`/`dadf`: `ur.df(selectlags = "AIC")` with the default
  `lags = 1` always uses one lagged difference, so the port fixes
  `lags=1` (`dfuller, lags(1)`) instead of selecting by AIC.
- `ex13_2_*`: compared with `sigma_df="unbiased"` (Stata's divisor T − d);
  R's `vec2var` uses T, StatsPAI's default.
- `ex11_5_risk`: the portfolio returns use the intended `RALB @ w`, not
  the book's recycled `rowSums(RALB * w / 100)`.
- `ex13_15_arima`: the Stata reference keeps the best of 41 starts per window
  (`stata/arimams.ado`; R and Stata's default start stop at lower maxima),
  and `sp.arima(boundary="adopt")` accepts a maximum with an MA unit root
  as Stata does.
- Chapters 7, 12 and 14 got README "Not covered" entries, no script.

Pfaff's book covers return distributions, extreme value theory, GARCH, copulas,
robust and risk-optimal portfolio optimisation and tactical asset allocation. The port covers the
listings that estimate something StatsPAI and Stata can both compute: autocorrelations, GARCH-t,
Kendall's tau, betas, descriptive statistics, unit-root and cointegration tests, VECM and ARIMA
forecasts. Most of the book is optimisation or distribution fitting with no StatsPAI or Stata
counterpart; that part is listed as not covered, with the reason.

## Scope

- Book's code: [`original/inst/BookEx/`](original/inst/BookEx/), 70 R listings `C<ch>R<n>.R`
  for Chapters 2–14 and one Stan model (`C14S1.stan`), as shipped in FRAPO 0.4-2; the listing
  index is `original/man/BookEx.Rd`. Listing files are short (8–54 lines), so the tables cite
  `C<ch>R<n>` with line numbers. Several listings continue the previous one (they use its objects);
  run them in order inside one chapter script.
- Data module: [`frapo_data.py`](frapo_data.py), `read("<name>")` for the names in the README
  table (`siemens`, `EuStockMarkets`, `NYSESW`, `StockIndex`, `SPISECTOR`, `INDTRACK6`, `SP500`,
  `DJ.df`, `DowJones30`, `StockIndexAdjD`, `ESCBFX`, `MultiAsset`, `EuroStoxx50`, `bmw`, `nyse`, ...).
- Planned scripts: 7 (`ch03`, `ch06`, `ch08`, `ch09`, `ch10`, `ch11`, `ch13`), 55 example
  ids; 37 checkable against Stata (✅), 0 Monte Carlo (🎲), 18 ⛔ listed in the
  scripts as "Not covered" next to the parts that are checked. Chapters 7, 12 and 14 have no
  checkable estimate (see below); give each a short "Not covered" section in the README instead of
  a script, or a script with only the data preparation if the porting agent prefers.
- Out of scope, with reasons:
  - Ch. 2 (`C2R1`: installing FRAPO, help pages). Ch. 4 and 5 have no listings.
  - **Ch. 7, extreme value theory** (`C7R1`–`C7R4`: `evir::gev`, `ismev::gev.fit`/`rlarg.fit`,
    `fExtremes::gpdFit`, `gpdRiskMeasures`, point process and declustering): no StatsPAI function
    for GEV/GPD/r-largest order statistics; no Stata command installed (`extreme`, `gpdfit`,
    `gevfit` not found by `which` on this machine; a GEV/GPD likelihood could be written with
    `mlexp`, but that is a hand-rolled reference, not a command). StatsPAI gap.
  - **Ch. 12, risk-optimal portfolios** (`C12R1`–`C12R10`: `fPortfolio` minimum-variance and
    CVaR portfolios by `solveRglpk`/`quadprog`, FRAPO `PMaxDD`, `PAveDD`, `PCDaR` linear
    programs, risk-surface plots): every number depends on QP/LP solutions; StatsPAI has no
    portfolio optimiser and Stata no QP solver. The Gaussian VaR/ES and Sharpe ratios of
    `C12R7` are simple formulas but are computed on the back-test returns of those portfolios, so
    they cannot be checked without the weights.
  - **Ch. 14, probabilistic utility** (`C14R1`–`C14R9`, `C14S1.stan`): Metropolis–Hastings by
    hand, `adaptMCMC::MCMC`, `MCMCpack`, `mcmc`, Stan. StatsPAI's `sp.mcmc` has regression
    samplers and diagnostics, no generic sampler for a user log density; MCMC draws are not
    comparable across programs except as 🎲, and Stata's `bayesmh` with a user evaluator would be a
    separate project. Leave out.
  - Plots (`seriesPlot`, `qqnormPlot`, `dotchart`, `surfacePlot`, ...).

## Data preparation shared by several chapters

- `EuStockMarkets` is an R `ts` (daily, frequency 260, start 1991.496); `read()` keeps the
  decimal-year index. Chapters 3 and 9 use only differences, so the index does not matter there.
  Chapter 13 aggregates to month ends with `aggregate(Assets, as.yearmon, tail, 1)`: month =
  `floor(12 * t + 1e-4)`, keep the last observation. That gives **87 months (Jun 1991 – Jul 1998)**
  and **61 months up to Jun 1996** (`AssetsMsub`) — checked with `read()`.
- `returnseries(x, method="discrete", trim=TRUE)` (FRAPO) = `100 * (p/p.shift() - 1)` with the
  first row dropped; `percentage=FALSE` drops the factor 100. `diff(log(x)) * 100` is the log
  return in percent.
- Write every price table a do-file needs to `<cache>/csv/` with `%.17g` (add `write_csv()` to
  `frapo_data.py`); `EuStockMarkets` needs an integer row id (or the month) as well, since Stata
  cannot use the decimal-year index as a `tsset` variable.

## Chapter plan

Script numbers are the book's chapter numbers (= the `C<ch>` prefix of the listings).

### ch03_financial_data.py — financial market data (stylised facts)

Original code: `C3R1.R` (32 lines), `C3R2.R` (32 lines).
Data: `read("siemens")` (6146 daily log returns, ×100 in the listing, no NAs);
`read("EuStockMarkets")` columns DAX, CAC, FTSE, log returns ×100 (N = 1859).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_acf | ACF of Siemens returns, lags 1–20 | C3R1:14-15 | `sp.corrgram(d, "SieRet", lags=20)` (`AC`) | `corrgram SieRet, lags(20)` | ✅ |
| ex3_1_pacf | PACF of returns, lags 1–20 (R: Durbin–Levinson = Yule–Walker) | C3R1:16-17 | `sp.corrgram(..., pac="yw")` | `corrgram SieRet, lags(20) yw` | ✅ |
| ex3_1_acf_abs | ACF of absolute returns | C3R1:19, 25-26 | `sp.corrgram` | `corrgram` | ✅ |
| ex3_1_pacf_abs | PACF of absolute returns | C3R1:27-28 | `sp.corrgram(pac="yw")` | `corrgram, yw` | ✅ |
| ex3_1_top100 | 100th largest absolute return (volatility-clustering threshold) | C3R1:20 | none (pandas sort) | `gsort`, `_n` | ✅ scalar |
| ex3_2_ccf | cross-correlations, lags −20…20, for the 3 pairs, returns and absolute returns | C3R2:11-22 | `sp.xcorr(x, y, lags=20)` | `xcorr x y, lags(20) table` | ✅ (check the lag sign: R's `ccf(x, y)` at lag k is cor(x[t+k], y[t])) |
| ex3_2_rollcor | 250-day rolling correlations of the 3 pairs; report first, last, min, max | C3R2:24-31 | none (pandas `rolling(250).corr`) | Mata loop | ✅ scalars |

### ch06_return_distributions.py — suitable distributions for returns

Original code: `C6R1.R` (45), `C6R2.R` (43), `C6R3.R` (37), `C6R4.R` (34), `C6R5.R` (28).
Data: `read("DowJones30")` column HWP, log returns ×100 (C6R1); `read("SP500")` column QCOM,
weekly discrete losses in percent, 264 obs (C6R4); `read("INDTRACK3")` (C6R5).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1_ghd | GHD, HYP and NIG fits (`ghyp::fit.ghypuv`), AIC ranking, LR tests | C6R1:9-45 | no StatsPAI function | no Stata command | ⛔ |
| ex6_1_normal | normal reference: mean and sd of HWP returns | C6R1:19 | `sp.sumstats` | `summarize` | ✅ |
| ex6_2_var | VaR of GHD/HYP/NIG vs normal for p = 0.001…0.05 | C6R2:1-43 | normal part only: `scipy.stats.norm.ppf` | `invnormal()` | ✅ normal part; ⛔ GHD part |
| ex6_3_shape | shape triangle (ξ, χ) of HYP fits for 1–40-day returns | C6R3 | no StatsPAI function | none | ⛔ |
| ex6_4_var_nor | rolling 99% normal VaR, 104-week windows (161 windows) | C6R4:5-19 | none (pandas: `mean + sd * z`) | Mata loop | ✅ scalars (a few windows + summary) |
| ex6_4_var_gld | rolling GLD VaR by L-moments (`lmomco::pargld`) | C6R4:11-15 | no StatsPAI function | none | ⛔ |
| ex6_5_gld | GLD fits to INDTRACK3 constituents (`fBasics::gldFit`) | C6R5 | no StatsPAI function | none | ⛔ |

ex6_4_var_nor: R's `sd()` divides by n−1, as `summarize`.

### ch08_volatility.py — modelling volatility

Original code: `C8R1.R` (28 lines). Data: `read("NYSESW")` (4003 daily closes, 1990–2005),
losses `-100 * diff(log(p))`, N = 4002.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_tgarch | GARCH(1,1) with standardised-t errors, constant mean, full sample | C8R1:7-9 | `sp.garch(loss, p=1, q=1, dist="t", vce="oim")` | `arch loss, arch(1) garch(1) distribution(t) technique(nr) ...` | ✅ |
| ex8_1_es | one-step σ forecast and the 99% ES formula of `ESgarch` on the full-sample fit | C8R1:10-14 | `res.forecast(1)`, `res.nu`; formula in NumPy | `predict, variance` one step ahead + formula with `invt()`/`tden()` | ✅ |
| ex8_1_es_roll | ES from rolling fits, windows of 1001 obs (`fapply`, 3002 windows) | C8R1:16-21 | `sp.garch` in a loop | `parch`-style loop | ✅ on a subset (every 250th window, 13 fits) |

### ch09_dependence.py — modelling dependence

Original code: `C9R1.R` (27 lines), `C9R2.R` (37 lines).
Data: `read("EuStockMarkets")`, losses `-100 * diff(log(p))`, 4 columns, N = 1859 (C9R1);
`read("DJ.df")` columns GM, UTX, discrete returns in percent (C9R2; `DATE` column, see pitfalls).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_garch | t-GARCH(1,1) for DAX, SMI, CAC, FTSE losses (4 fits) | C9R1:8-9 | `sp.garch(dist="t")` | `arch ..., distribution(t)` | ✅ |
| ex9_1_fcst | one-step σ forecasts and shape (ν) of the 4 fits | C9R1:10-12 | `res.forecast(1)`, `res.nu` | `predict, variance dynamic(.)`, `e(b)` | ✅ |
| ex9_1_resid | standardised residuals: mean, sd, first 3 values per series | C9R1:13-14 | residuals / conditional sd | `predict, residuals` / `variance` | ✅ |
| ex9_1_tcop | t copula fitted by Kendall's tau (`QRM::fit.tcopula`) | C9R1:16-17 | no StatsPAI function | none | ⛔ |
| ex9_1_es95 | 95% ES of a 4-asset portfolio by copula simulation (10⁵ draws) | C9R1:18-27 | no StatsPAI function | none | ⛔ |
| ex9_2_tau | Kendall's tau GM–UTX | C9R2:5-7, 25-26 (`itau`) | `sp.ktau(d, "GM", "UTX")` (tau-b) | `ktau GM UTX` (`r(tau_b)`) | ✅ |
| ex9_2_itau | Clayton θ = 2τ/(1−τ), Gumbel θ = 1/(1−τ) | C9R2:25-26 | arithmetic | arithmetic | ✅ |
| ex9_2_mix | Clayton–Gumbel mixture copula by ML (`optim`, L-BFGS-B) | C9R2:9-37 | no StatsPAI function | none | ⛔ |

`edf()` pseudo-observations (C9R2:7) are rank/n; nothing to compare after the tau.

### ch10_robust_portfolios.py — robust portfolio optimisation

Original code: `C10R1.R`–`C10R10.R`. Only `C10R5` has a checkable estimate.
Data: `read("StockIndex")` (240 month-end prices, 6 indices), discrete returns ×100, N = 239.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_5_stats | `summary()` (min, quartiles type 7, mean, max), skewness, excess kurtosis per index | C10R5:6-12 | `sp.sumstats(stats=[...], percentile_method="linear")`; kurtosis − 3 | `summarize, detail` + Mata type-7 quantiles | ✅ |
| ex10_1_sim | Monte Carlo of 8 robust covariance estimators under 3 DGPs (copulas) | C10R1-C10R3 | no StatsPAI function (MCD, M, MM, MVE, OGK, SDE, S estimators) | none built in | ⛔ |
| ex10_4_minvar | long-only minimum-variance back-test by `quadprog` with robust Σ | C10R4-C10R6 | no StatsPAI function | no QP solver | ⛔ |
| ex10_7_socp | robust (SOCP) mean-variance portfolios by `cccp` | C10R7-C10R10 | no StatsPAI function | none | ⛔ |

### ch11_diversification.py — diversification reconsidered

Original code: `C11R1.R` (46), `C11R2.R` (11), `C11R3.R` (42), `C11R4.R` (18), `C11R5.R` (33),
`C11R6.R` (50).
Data: `read("SPISECTOR")` (2216 × 10 incl. a date column, 17 NAs) for C11R1–2;
`read("INDTRACK6")` (291 × 458: S&P 500 index in column 1, 457 constituents; no dates) for
C11R3–5; `read("MultiAsset")` for C11R6.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex11_1_cov | covariance matrix of SPI sector returns (after `interpNA`) | C11R1:6-8 | pandas `.cov()` | `correlate, covariance` | ✅ |
| ex11_1_port | GMV, most-diversified, minimum-tail-dependence and ERC weights, marginal risk contributions | C11R1:10-18 | no StatsPAI function | no QP solver | ⛔ |
| ex11_2_risk | SD, modified ES, diversification and concentration ratios of those portfolios | C11R2 | depends on ex11_1_port | — | ⛔ |
| ex11_3_beta | betas of 457 stocks on the index, first 260 weeks | C11R3:6-10 | `sp.regress("A ~ RM")` per stock (slope = cov/var) | `regress A RM` in a loop, or Mata cov/var | ✅ (report all 457 as scalars, or summary + a few) |
| ex11_3_tau | Kendall's tau of each stock with the index | C11R3:11 | `sp.ktau` per stock (tau-b) | `ktau A RM` loop | ✅ |
| ex11_3_lambda | Clayton lower tail dependence λ_L = 2^(−1/θ), θ = 2τ/(1−τ) | C11R3:13-14 | arithmetic (no copula functions needed) | arithmetic | ✅ |
| ex11_3_weights | low-β and low-λ_L selections (below median), inverse-log weights, overlap % | C11R3:16-24 | pandas | Mata | ✅ |
| ex11_3_equity | out-of-sample equity lines, weeks 260–290 (final values) | C11R3:26-42 | pandas `cumprod` | `gen ... sum()`-style | ✅ |
| ex11_5_risk | SD and Gaussian 95% ES of the two portfolios, diversification and concentration ratios | C11R5:1-14 | NumPy formulas (FRAPO `dr`, `cr` are √(w'Σw) ratios) | Mata | ✅ |
| ex11_5_km | annualised return, information ratio, up/down capture vs. benchmark | C11R5:15-33 | NumPy (PerformanceAnalytics definitions) | Mata | ✅ (follow the PerformanceAnalytics formulas, note them) |
| ex11_6_cvar | CVaR-budget portfolios by `DEoptim` | C11R6 | no StatsPAI function | none | ⛔ |

### ch13_tactical_allocation.py — tactical asset allocation

Original code: `C13R1.R`–`C13R19.R`. Checkable: `C13R1`, `C13R2`, `C13R11` (GARCH part),
`C13R14`, `C13R15`.
Data: `read("EuStockMarkets")` aggregated to 87 month ends (C13R1–2, see above);
`read("StockIndexAdjD")` (5202 daily) and `read("ESCBFX")` (3427 daily) made weekly on Wednesdays
and converted to EUR (C13R14); `read("ESCBFX")` weekly returns (C13R10–13).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_1_adf | ADF with drift, lag by AIC (max 1), levels of DAX, SMI, CAC, FTSE to Jun 1996 (N = 61) | C13R1:10-14 | `sp.unitroot(d, "DAX", test="adf", trend="c", lags="aic", max_lags=1)` | `dfuller DAX if ..., lags(k)` with k chosen on the common sample (see pitfalls) | ✅ |
| ex13_1_ers | DF-GLS, constant, `lag.max = 4` (fixed, no selection) | C13R1:15 | `sp.unitroot(test="dfgls", trend="c", lags=4)` | `dfgls DAX, maxlag(4) notrend` (row for lag 4) | ✅ (check that `ur.ers` uses the same lag count as `dfgls` lag 4) |
| ex13_1_dadf | ADF of differences, no deterministic terms (`ur.df` default `type="none"`), AIC, max 1 lag | C13R1:17 | `sp.unitroot(test="adf", trend="n", lags="aic", max_lags=1)` | `dfuller D.DAX, noconstant lags(k)` | ✅ |
| ex13_1_ders | DF-GLS of differences | C13R1:18 | `sp.unitroot(test="dfgls", lags=4)` | `dfgls D.DAX, maxlag(4) notrend` | ✅ |
| ex13_1_jo | Johansen max-eigenvalue test, K = 2, unrestricted constant; eigenvalues and statistics | C13R1:20-21 | `sp.johansen(d, ["DAX","SMI","CAC","FTSE"], lags=1, trend="c", test="max")` | `vecrank DAX SMI CAC FTSE, lags(2) trend(constant) max` | ✅ |
| ex13_2_vec | VECM, rank 1, one-step forecasts with 50% bands, expanding windows (27 windows: months 61…87) | C13R2:6-23 | `sp.vec(d, vars, lags=1, rank=1, trend="c").forecast(1, alpha=0.5)` | `vec ..., rank(1) lags(2) trend(constant)` + `fcast compute f_, step(1)`, `level(50)` | ✅ (point forecasts; bands depend on the Σ divisor: check `sigma_df`) |
| ex13_2_re | return expectations from the band rule (`PView`/`NView`) | C13R2:12-21 | NumPy | Mata | ✅ |
| ex13_3_bl | Black–Litterman posterior and back-test (`BLCOP`) | C13R3-C13R6 | no StatsPAI function | none | ⛔ |
| ex13_7_copop | copula opinion pooling with a skewed-t market (`mvFit(method="st")`, `COPPosterior`) | C13R7-C13R9 | no StatsPAI function (multivariate skew-t fit) | none | ⛔ |
| ex13_11_garch | GARCH(1,1) (normal) one-step σ forecasts of the FX returns, first back-test window | C13R11:1-6 | `sp.garch(fx, p=1, q=1)`, `.forecast(1)` | `arch fx, arch(1) garch(1)` | ✅ (first window only; later windows also fine but slow) |
| ex13_12_ep | entropy pooling back-test (skewed-t simulation, `set.seed(i + 12345)`) | C13R10-C13R13 | no StatsPAI function | none | ⛔ |
| ex13_14_weekly | Wednesday-weekly EUR prices: counts, first/last values | C13R14:5-31 | pandas | `merge` + carry forward | ✅ scalars |
| ex13_15_arima | ARIMA(1,1,1) one-step forecasts of log prices × 100 in rolling 260-week windows | C13R15:1-15 | `sp.arima(y, order=(1,1,1))` + `.forecast(1)` | `arima y, arima(1,1,1) noconstant` + `predict, y dynamic(.)` | ✅ on a subset of windows (all 6 series, every 50th window) |
| ex13_16_gpd | GPD-based ES per asset (`evir::gpd`, PWM) | C13R16 | no StatsPAI function | none | ⛔ |
| ex13_17_lp | allocation by linear program (`Rglpk`) | C13R17-C13R19 | no StatsPAI function | Mata `LinearProgram()` possible, not a command | ⛔ |

## Book-specific pitfalls

- **Package versions.** The listings were written for FRAPO 0.4-x with fGarch, fPortfolio and
  timeSeries of 2016; several functions changed since (`returnseries` spelled `method="discret"` in
  C6R5 relies on partial matching). The book's printed numbers may not be reproducible with
  current R; compare StatsPAI with Stata, and only mention the book's numbers where they match.
- **fGarch vs Stata `arch`.** `garchFit` estimates (μ, ω, α, β, shape) with a standardised t
  (variance 1) and starts the variance recursion at the sample variance of the residuals
  (`init.rec="mci"`); Stata uses its own presample. Use `presample="stata"` in `sp.garch` and Stata
  `arch` with `technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100)`,
  then compare StatsPAI with Stata; Stata reports the t degrees of freedom through `lndfm2`
  (ln(ν−2)): transform as in [`../tsay-financial-data-r/tsfit.py`](../tsay-financial-data-r/tsfit.py)
  (`arch_fit`) and its `stata/parch.ado`. `sp.garch` calls the ARCH order `q` and the GARCH order
  `p`.
- **One-step σ forecast.** `predict(gfit, n.ahead=1)[3]` is the standard deviation; Stata
  `predict, variance` gives the variance: take the square root.
- **ES formula.** C8R1's ES uses the *unstandardised* t density with `qt(p, df)`:
  `σ · dt(q)/(1−p) · (ν + q²)/(ν − 1)`. Apply exactly this formula on both sides; do not use a
  standardised-t quantile.
- **Rolling GARCH cost.** 3002 t-GARCH fits per side (C8R1) are too slow for CI on the Stata side;
  compare every 250th window and say so. Do not read Stata output in the script.
- **Unit-root defaults in urca.** `ur.df(type="drift", selectlags="AIC")` uses the default
  `lags = 1` as the maximum and estimates every candidate on the common sample that drops
  `lags + 1` observations, and keeps that sample for the chosen lag. `dfuller` has no lag
  selection: run `dfuller` with `lags(0)` and `lags(1)` on that common sample, choose by AIC
  computed from the auxiliary regression (`regress D.y L.y [LD.y]`), then report the chosen one.
  Check `sp.unitroot(lags="aic")` does the same (its help says it "searches 0 .. max_lags on the
  common sample those regressions allows"). `ur.df` on differences defaults to `type="none"`.
  `ur.ers` defaults: `type="DF-GLS"`, `model="constant"`, `lag.max=4`.
- **Johansen.** `ca.jo(K=2, type="eigen", ecdet="none", spec="transitory")`: K = 2 levels lags
  = one lagged difference → `sp.johansen(lags=1)` and Stata `vecrank, lags(2)`; `ecdet="none"`
  = unrestricted constant = Stata `trend(constant)`. `spec="transitory"` changes the VECM
  parameterisation, not the eigenvalues or test statistics.
- **VECM forecasts.** `vec2var(vec, r=1)` + `predict(n.ahead=1, ci=0.5)` forecasts levels; Stata
  `fcast compute` after `vec` does the same. The 50% bands use the residual covariance; R's
  `vec2var` divides by T, Stata's `vec` by T as well (check), `sp.vec(...).forecast(sigma_df=...)`
  has an option for it.
- **ARIMA(1,1,1).** R's `arima` with d = 1 has no constant; use Stata `noconstant` and no trend in
  `sp.arima` (`trend=None`; check that it does not add a drift). R's default is CSS-ML; both final
  estimates are exact ML, so only optimiser tolerance differs. `sp.arima` defaults to
  `vce="opg"`: irrelevant for forecasts, but say which one if SEs are shown.
- **Weekly Wednesday series (C13R14).** `interpNA(..., method="before")` fills a missing
  Wednesday with an adjacent observed value; check on the data which one (previous or next) by
  comparing a holiday Wednesday, and do the same in Stata. FX conversion: index / EUR rate for
  SP500 (USD), N225 (JPY), FTSE100 (GBP), HSI (HKD).
- **SPISECTOR NAs (C11R1).** 17 missing values; `interpNA(method="before")` then `trim=TRUE`.
  Apply the same fill before the covariance; leading NAs are dropped.
- **DJ.df dates.** The `DATE` column is stored with a time-of-day offset; round with
  `.dt.round("D")` before using it as a date.
- **INDTRACK6** has no dates (row numbers only); C11R3 uses rows 1–260 in sample and 260–290 out of
  sample (row 260 is in both).
- **Kendall's tau.** R `cor(method="kendall")` is tau-b; Stata `ktau` reports tau-a and tau-b;
  compare tau-b.
- **Moments.** PerformanceAnalytics `kurtosis()` defaults to excess kurtosis; `sp.sumstats` and
  Stata `summarize, detail` give raw kurtosis (≈ 3 for a normal): subtract 3.
- **Quantiles.** R's `summary()` uses type 7; compute type 7 in Mata on the Stata side.
- Write the sign convention of losses (`-1 * returns`) into each example's markdown cell; most
  chapters work with losses, not returns.

## StatsPAI gaps found while planning

- No EVT: GEV and GPD fits, r-largest order statistics, Hill estimator, mean residual life,
  declustering, GPD risk measures (Ch. 7, C13R16).
- No GHD/HYP/NIG or generalised lambda distribution fits (Ch. 6).
- No copulas: fit by ML or by Kendall's tau inversion, simulation, tail dependence (Ch. 9, C11R3).
- No robust covariance estimators (MCD, M, MM, MVE, OGK, Stahel–Donoho, S) (Ch. 10).
- No portfolio optimisation: minimum variance with constraints (QP), CVaR and drawdown (LP),
  most-diversified, equal risk contribution, SOCP robust portfolios (Ch. 10–12).
- No VaR/ES helpers (Gaussian, modified/Cornish–Fisher, historical), diversification/concentration
  ratios, or performance measures (information ratio, capture ratios, drawdowns).
- No Black–Litterman, copula opinion pooling or entropy pooling (Ch. 13).
- No multivariate skew-t fit (`mvFit(method="st")`).
- Possibly: `sp.unitroot(test="dfgls")` with a fixed lag as in `ur.ers` — check the lag
  convention against `dfgls` before filing.

## Suggested order

1. Data helper (`write_csv()`, month-end aggregation of `EuStockMarkets`, weekly Wednesday
   series) — S.
2. ch03 (S): `sp.corrgram`, `sp.xcorr`.
3. ch13 part 1 (M): unit roots, Johansen, VECM forecasts; part 2 (M): ARIMA forecasts subset,
   GARCH FX forecasts.
4. ch08, ch09 (M): t-GARCH with `sp.garch(dist="t")`; reuse the tsay helpers.
5. ch11 (S–M): betas, Kendall's tau, tail dependence arithmetic, portfolio statistics.
6. ch06, ch10 (S): the normal VaR and descriptive statistics; the rest documented as not covered.
