# Porting plan: Pfaff, *Analysis of Integrated and Cointegrated Time Series with R*

Status: **done** (2026-12-08; refreshed with StatsPAI 1.48.0 on 2026-12-09). 8 chapter scripts,
118 compared results: 117 ✅ · 0 ⚠️ · 1 ❌
(see [`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md)). Deviations from the plan
below: the simulated examples are exact comparisons on shared NumPy draws, not 🎲 (no Monte Carlo
error); the restricted UK models and the Danish Johansen model are fitted without their dummies on both
sides (listing 8-1's tests use them since StatsPAI 1.48.0); H3.2 and
H5.2 are checked against a closed-form Mata solution because Stata's `vec, bconstraints()` does not
converge; the SVAR A-model is started from a grid in Stata; Shapiro–Wilk uses `sp.swilk`, the OLS-CUSUM
of Chapter 2 `sp.cusum_test(method="ols")`; ERS P-test, Schmidt–Phillips, HEGY, Phillips–Ouliaris,
SVEC, `bh6lrtest`, `cajolst`, multivariate ARCH/portmanteau, fluctuation and instantaneous-causality
tests are not covered (no StatsPAI function).

Pfaff (2nd ed., Springer, 2008) covers ARMA, VAR/SVAR, unit-root tests and
cointegration (Engle–Granger, Johansen, VECM, SVEC) with his packages urca and vars; the port
covers the 51 listings `Rcode-<chapter>-<n>.R`.

## Scope

- Book's code: [`original/inst/book-ex/Rcode-C-N.R`](original/inst/book-ex/), 51 R listings for
  Chapters 1–8 (urca 1.3-4). Listings are short (3–40 lines) and build on each other within a
  chapter (e.g. `varsimest` from 2-1 is used in 2-2..2-7; `H1` from 8-1 in 8-2..8-6).
- Data module: [`urca_data.py`](urca_data.py), `read(name)` for urca's `Raotbl1`–`Raotbl7`,
  `UKconinc`, `UKconsumption`, `UKpppuip`, `denmark`, `ecb`, `finland`, `npext`, `nporg`, and vars'
  `Canada` (quarterly 1980Q1–2000Q4, 84 × 4).
- Planned scripts: 8 chapter scripts, 66 example ids: 30 checkable against Stata (✅), 2
  approximate (⚠️), 11 on simulated data (🎲: NumPy draws shared with Stata, so the estimates are
  checkable but not the book's numbers), 23 not comparable (⛔).
- Out of scope: plots (`plot`, `fanchart`, `plot(stability(...))` pictures); `args()`,
  `methods()`, `class()` calls.

Helpers to copy (book-local `pffit.py` and `stata/`):

- `books/becketti-time-series-stata/`: `bkfit.py` and `stata/{bk_setup.do, plc.ado, pnl.ado,
  psum.ado, pmatrix.ado, pnum.ado, pall.ado}`. Its ch08 (VAR: `sp.var`, `sp.varsoc`, `sp.svar`,
  `sp.irf`, `granger_test`, `lm_test`, `normality_test`, `stability`) and ch09 (cointegration:
  `sp.johansen`, `sp.vec`, `sp.unitroot`) are the templates; read its README for the known ❌
  (`dfgls` common sample; `veclmar` after a `lags(1)` VECM).
- `books/shumway-stoffer-time-series/stata/{parima.ado, pacf.ado}` and `ssfit.py` for Chapter 1.
- `books/the-effect/stata/mcrun.ado` for simulated data read from CSV.
- Stata reads the data from CSV: add `write_csv()` to `urca_data.py` (`%.17g`, with the time
  column) and `tsset` quarterly/annual dates in each do-file.

## Chapter plan

Script numbers = book chapter numbers = the `C` in `Rcode-C-N.R`.

### ch01_univariate_stationary.py — Univariate analysis of stationary time series

Original code: `Rcode-1-1.R` … `Rcode-1-4.R`. Data: simulated (1-1, 1-2);
`read("npext")["unemploy"]` 1890–1988, NAs dropped (1-3, 1-4).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex1_1_acf | ACF/PACF of a simulated AR(1), φ = 0.9 | Rcode-1-1.R:1-10 | NumPy draw; `sp.corrgram(y, pac="yw")` | `corrgram y` / `pacf.ado` on the CSV draw | 🎲 data, ✅ given the draw |
| ex1_2_ar2 | ML AR(2) on a simulated recursion, roots and moduli | Rcode-1-2.R:1-12 | `sp.arima(y, order=(2,0,0), trend="n")`; roots with `np.roots` | `arima y, ar(1/2) noconstant $tight`; `estat aroots` | ✅ on shared draw |
| ex1_3_arma20 | ARMA(2,0) for unemployment: coefficients, logLik, AIC | Rcode-1-3.R:12-16 | `sp.arima(y, order=(2,0,0))` | `arima y, ar(1/2) $tight`; `estat ic` | ✅ |
| ex1_3_diag | Ljung–Box (20), Shapiro–Wilk of the residuals | Rcode-1-3.R:17-18, 31-32 | `sp.ljungbox(res, lags=20)`; `scipy.stats.shapiro` | `wntestq e, lags(20)`; `swilk e` | ✅ |
| ex1_3_arma30_lr | ARMA(3,0) and LR test vs ARMA(2,0) | Rcode-1-3.R:20-25 | `sp.arima(order=(3,0,0))`; LR from log likelihoods | `arima`; `lrtest` | ✅ |
| ex1_3_arma11 | ARMA(1,1) | Rcode-1-3.R:26-33 | `sp.arima(order=(1,0,1))` | `arima y, arima(1,0,1)` | ✅ |
| ex1_3_auto | `auto.arima(max.p=3, max.q=3, ic="aic")` | Rcode-1-3.R:35-37 | `sp.arima(y, auto=True, max_p=3, max_q=3)` (check the IC option) | loop of `arima` + `estat ic` | ⚠️ the chosen order only |
| ex1_4_fc | 10-step forecasts and ±2 se of ARMA(1,1) | Rcode-1-4.R:1-20 | `res.forecast(10)` | `predict f, dynamic(1989)`; `predict mse, mse dynamic(1989)` after `tsappend, add(10)` | ✅ |

### ch02_var_svar.py — Multivariate analysis of stationary time series

Original code: `Rcode-2-1.R` … `Rcode-2-11.R`. Data: simulated with dse1 (2-1: VAR(2) with
trend; 2-8: SVAR A-model; 2-9: SVAR B-model), 500 obs, R's RNG with `seed=123456`.

The dse1 draws cannot be reproduced in Python. Simulate the same VAR(2) in NumPy with a fixed
seed (A polynomial and TREND as in Rcode-2-1.R:3-9), write CSV, and fit on both sides.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1_varselect | `VARselect(lag.max=3, type="const")` | Rcode-2-1.R:20-22 | `sp.varsoc(d, ["y1","y2"], maxlag=3, trend="c")` | `varsoc y1 y2, maxlag(3)` | 🎲 data, ✅ given draw (VARselect uses a common sample and Σ/T: like Stata) |
| ex2_1_var2 | VAR(2) with constant | Rcode-2-1.R:23-25 | `sp.var(d, ["y1","y2"], lags=2, trend="c")` | `var y1 y2, lags(1/2)` | 🎲 / ✅ |
| ex2_2_serial | Portmanteau test (16 lags, asymptotic) | Rcode-2-2.R:2-3 | no multivariate portmanteau in StatsPAI (`lm_test` is LM) | no built-in (`varlmar` is LM; `wntestmvq` SSC not installed) | ⛔ StatsPAI gap |
| ex2_2_arch | multivariate ARCH-LM (5 lags) | Rcode-2-2.R:6-8 | no StatsPAI function | no built-in | ⛔ |
| ex2_2_norm | multivariate JB, skewness, kurtosis | Rcode-2-2.R:10-12 | `res.normality_test()` | `varnorm, jbera skewness kurtosis` | ✅ (both standardise the residuals with the Cholesky factor of Σ̂; check the divisor of Σ̂) |
| ex2_3_stability | OLS-CUSUM and fluctuation tests | Rcode-2-3.R:1-4 | no StatsPAI function (`stability()` is the eigenvalue check) | none | ⛔ |
| ex2_3_roots | moduli of the companion eigenvalues (printed by `summary`) | Rcode-2-1.R:25 | `res.stability()` | `varstable` | ✅ |
| ex2_4_causality | Granger (F) and instantaneous causality, cause y2 | Rcode-2-4.R:1 | `res.granger_test(...)` | `vargranger` (χ²) and `test` for F; instantaneous causality: Wald on Σ off-diagonal — no built-in | ✅ Granger; ⛔ instantaneous (gap on both) |
| ex2_5_predict | 25-step forecasts with 95% bands | Rcode-2-5.R:2-3 | `res.forecast(25)` | `fcast compute f_, step(25)` | ✅ |
| ex2_6_irf | non-orthogonal IRF y1→y2, cumulative orthogonal IRF y2→y1, 10 steps, no bootstrap | Rcode-2-6.R:1-8 | `sp.irf(res, periods=10, orthogonal=False)`; `orthogonal=True, cumulative=True` | `irf create`; `irf table irf`, `irf table coirf` | ✅ |
| ex2_7_fevd | FEVD, 10 steps | Rcode-2-7.R:1 | `res.fevd(10)` | `irf table fevd` | ✅ |
| ex2_8_svarA | SVAR A-model, direct ML, VAR(2) with no constant | Rcode-2-8.R | `sp.svar(sp.var(d, lags=2, trend="n"), A=Amat)` (NaN = free) | `svar y1 y2, lags(1/2) noconstant aeq(A)` | 🎲 data, ✅ given draw |
| ex2_9_svarB | SVAR B-model, scoring | Rcode-2-9.R | `sp.svar(var, B=Bmat)` | `svar ..., beq(B)` | 🎲 / ✅ |
| ex2_10_irf_svar | IRF of the A-model y1 → y2 | Rcode-2-10.R:2-3 | `sp.irf(svar_result, ...)` (check that `sp.irf` takes an SVAR result) | `irf table sirf` | ✅ |
| ex2_11_fevd_svar | FEVD of the B-model, 5 steps | Rcode-2-11.R:2 | SVAR FEVD | `irf table sfevd` | ✅ |

### ch03_nonstationary.py — Non-stationary time series

Original code: `Rcode-3-1.R` … `Rcode-3-4.R`. Data: simulated (`set.seed(123456)`), fracdiff.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_sim | random walk, drift, trend paths | Rcode-3-1.R | NumPy | — | ⛔ (figure) |
| ex3_2_longmem | ACF/spectrum of a fractionally integrated vs AR(1) series | Rcode-3-2.R | NumPy fracdiff simulation; `sp.corrgram` | `corrgram` on the draw | 🎲 |
| ex3_3_rs | rescaled-range estimate of H and d | Rcode-3-3.R | NumPy (no StatsPAI R/S function) | Mata | ⛔ StatsPAI gap (scalar NumPy only) |
| ex3_4_gph | GPH regression on the periodogram | Rcode-3-4.R | `sp.periodogram(method="raw")` + `sp.regress` | `pergram`-based Mata + `regress` | 🎲 (draw) — GPH itself is a gap |

### ch04_cointegration.py — Cointegration

Original code: `Rcode-4-1.R` … `Rcode-4-4.R`. Data: simulated.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_spurious | spurious regression of two trending random walks, R², DW | Rcode-4-1.R | `sp.regress("y1 ~ y2", d)`; DW from residuals | `regress y1 y2`; `estat dwatson` | 🎲 data / ✅ |
| ex4_2_ecm | EG two-step: long-run lm, ECM lm | Rcode-4-2.R | `sp.regress` (two steps) | `regress` (two steps) | 🎲 / ✅ |
| ex4_3_cajo | `ca.jo` default (eigen, ecdet none, K=2) on 3 simulated series | Rcode-4-3.R | `sp.johansen(d, ["y1","y2","y3"], lags=2, trend="c", test="maxeig")` | `vecrank y1 y2 y3, lags(2) max` | 🎲 / ✅ |
| ex4_4_vec2var | VECM r = 2 in levels: normality, serial, ARCH, predict, irf, fevd | Rcode-4-4.R | `sp.vec(d, lags=2, rank=2)` + its `forecast`, `irf`, `fevd`, `lm_test` | `vec ..., lags(2) rank(2)`; `vecnorm`, `veclmar`, `fcast`, `irf` | 🎲 / ✅ (portmanteau and ARCH ⛔) |

### ch05_unit_roots.py — Testing for the order of integration

Original code: `Rcode-5-1.R` … `Rcode-5-5.R`. Data: `read("Raotbl3")` `lc` 1966Q4–1991Q2;
`read("nporg")` `gnp.r`, `gnp.n`, `bnd`, `wg.n` (NAs dropped, annual).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_adf | `ur.df(lc, lags=3, type="trend"/"drift")` and on Δlc: τ, φ statistics | Rcode-5-1.R | `sp.unitroot(lc, test="adf", trend="ct"/"c", lags=3)`; φ₂, φ₃, φ₁ via `sp.regress` + Wald | `dfuller lc, trend lags(3) regress`; `test` | ✅ |
| ex5_2_pp | `ur.pp(type="Z-tau", lags="long")` (l = ⌊12(n/100)^¼⌋) | Rcode-5-2.R | `sp.unitroot(lc, test="pp", trend="ct"/"c", lags=l)` | `pperron lc, trend lags(l)` | ✅ |
| ex5_3_dfgls | `ur.ers(type="DF-GLS", model="trend", lag.max=4)` on log real GNP and its difference | Rcode-5-3.R:4-5, 8-9 | `sp.unitroot(gnp, test="dfgls", trend="ct", lags=4)` | `dfgls gnp, maxlag(4)` (row for 4 lags) | ✅ (statistic at a fixed lag; see Becketti's ❌ on the common sample when comparing all lags) |
| ex5_3_ptest | ERS point-optimal P-test | Rcode-5-3.R:6-7, 10-11 | no StatsPAI function | no Stata command | ⛔ |
| ex5_4_sp | Schmidt–Phillips τ and ρ tests | Rcode-5-4.R | no StatsPAI function | none | ⛔ |
| ex5_5_kpss | `ur.kpss(type="mu", use.lag=8)` on bnd, `type="tau"` on log wg.n | Rcode-5-5.R | `sp.unitroot(x, test="kpss", trend="c"/"ct", lags=8)` | `kpss bnd, maxlag(8) notrend` / `kpss wg, maxlag(8)` (SSC `kpss`, installed) — take the lag-8 row | ✅ |

### ch06_breaks_seasonal.py — Further considerations

Original code: `Rcode-6-1.R` … `Rcode-6-3.R`. Data: simulated (6-1); `nporg` (6-2); `UKconinc`
`incl` 1955Q1–1984Q4 (6-3).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1_sim | random walk with a level shift | Rcode-6-1.R | NumPy | — | ⛔ (figure) |
| ex6_2_za_wgn | Zivot–Andrews, intercept break, 7 lags, log nominal wages | Rcode-6-2.R:3-4 | `sp.zivot_andrews(wg, model="intercept", lags=7)` | `zandrews wg, break(intercept) lagmethod(input) maxlags(7)` (SSC `zandrews`: **not installed**, `ssc install zandrews`) | ✅ |
| ex6_2_za_wgr | Zivot–Andrews, both, 8 lags, log real wages | Rcode-6-2.R:5-6 | `sp.zivot_andrews(wr, model="both", lags=8)` | `zandrews wr, break(both) lagmethod(input) maxlags(8)` | ✅ (trimming: urca uses 0.15, as `trim=0.15`; check the break-date convention, urca reports the index of the last pre-break obs) |
| ex6_3_hegy | HEGY seasonal unit-root tests (uroot) | Rcode-6-3.R | no StatsPAI function | SSC `hegy4` not installed | ⛔ |

### ch07_single_equation.py — Single-equation methods

Original code: `Rcode-7-1.R` … `Rcode-7-3.R`. Data: `Raotbl3` `lc`, `li`, `lw`, window
1967Q2–1991Q2.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_lr | three long-run regressions (each variable on the others) | Rcode-7-1.R:13-16 | `sp.regress("lc ~ li + lw", d)` etc. | `regress lc li lw` | ✅ |
| ex7_1_eg | `ur.df(resid, lags=1, type="none")` on each residual; Jarque–Bera | Rcode-7-1.R:23-28 | `sp.unitroot(e, test="adf", trend="n", lags=1)`; JB NumPy; `sp.engle_granger(d, ["lc","li","lw"], lags=1)` as a cross-check | `dfuller e, noconstant lags(1)`; JB from `summarize, detail` | ✅ (statistic; DF critical values do not apply — note) |
| ex7_2_ecm | ECMs for Δlc and Δli with the lagged residual | Rcode-7-2.R | `sp.regress("lc_d ~ ect1 + lc_d1 + li_d1 + lw_d1", d)` | `regress D.lc L.e LD.lc LD.li LD.lw` | ✅ |
| ex7_3_po | Phillips–Ouliaris Pu and Pz | Rcode-7-3.R:12-15 | no StatsPAI function | none | ⛔ |

### ch08_multiple_equation.py — Multiple-equation methods (Johansen, VECM, SVEC)

Original code: `Rcode-8-1.R` … `Rcode-8-17.R`. Data: `read("UKpppuip")` (p1, p2, e12, i1, i2;
doilp0, doilp1) 1972Q1–1987Q2; `read("denmark")` (LRM, LRY, IBO, IDE); `read("Canada")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_trace | `ca.jo(trace, K=2, season=4, dumvar=oil dummies)` on UKpppuip | Rcode-8-1.R | `sp.johansen` has no seasonal dummies or exogenous dummies | `vecrank` has `sindicators()` but no other exogenous variables; full model in Mata (reduced-rank regression after partialling out) | ⛔ StatsPAI gap (see variant below) |
| ex8_1_trace_nodum | the same without dummies (variant, so the code path is tested) | — | `sp.johansen(d, [...5 vars], lags=2, trend="c", test="trace"/"maxeig")` | `vecrank p1 p2 e12 i1 i2, lags(2) [max]` | ✅ (not the book's numbers) |
| ex8_2_norm | normalised β, α = Π(β′)⁻¹ | Rcode-8-2.R | from the variant above | `vec ..., rank(2)` | ⚠️ variant only |
| ex8_3_alr | `alrtest` (restrictions on α), r = 2 | Rcode-8-3.R | `sp.johansen_lrtest(..., rank=2, loading=A)` | `vec ..., aconstraints()` LR via `lrtest` | ⛔ for the book's model (dummies); ✅ on the variant |
| ex8_4_blr | `blrtest` β = Hφ | Rcode-8-4.R | `sp.johansen_lrtest(..., beta=H)` | `vec ..., bconstraints()`; `lrtest` | ⛔ for the book's model (dummies); ✅ on the variant |
| ex8_5_bh5 | `bh5lrtest` (one known vector) | Rcode-8-5.R | `sp.johansen_lrtest(..., beta_known=b)` | Mata | ⛔ for the book's model (dummies); ✅ on the variant |
| ex8_6_bh6 | `bh6lrtest` (r₁ known vectors in a subspace) | Rcode-8-6.R | no StatsPAI option | none | ⛔ |
| ex8_7_denmark | `ca.jo(eigen, ecdet="const", K=2, spec="longrun", season=4)` | Rcode-8-7.R:1-6 | no seasonal dummies in `sp.johansen` | `vecrank LRM LRY IBO IDE, lags(2) trend(rconstant) sindicators(q2 q3 q4) max` | ⛔ StatsPAI gap; Stata alone |
| ex8_7_lst | Lütkepohl–Saikkonen–Trenkler test (`cajolst`) | Rcode-8-7.R:7 | none | none | ⛔ |
| ex8_9_adf | `ur.df` on each Canada series and differences (lags 0–4, trend/drift/none) | Rcode-8-9.R | `sp.unitroot(x, test="adf", trend=..., lags=k)` | `dfuller x, [trend or noconstant] lags(k)` | ✅ |
| ex8_10_varselect | `VARselect(lag.max=8, type="both")` | Rcode-8-10.R | `sp.varsoc(Canada, maxlag=8, trend="ct")` | `varsoc prod e U rw, maxlag(8) exog(t)` | ✅ |
| ex8_11_var | VAR(1), (2), (3) with constant and trend | Rcode-8-11.R:2-4 | `sp.var(Canada, lags=p, trend="ct")` | `var prod e U rw, lags(1/p) exog(t)` | ✅ |
| ex8_11_norm | multivariate JB | Rcode-8-11.R | `res.normality_test()` | `varnorm, jbera` | ✅ |
| ex8_11_serial | portmanteau (16 lags, asymptotic and adjusted) | Rcode-8-11.R:5-16 | gap | none | ⛔ |
| ex8_11_arch | multivariate ARCH (5) | Rcode-8-11.R | gap | none | ⛔ |
| ex8_12_trace | `ca.jo(trace, ecdet="trend", K=3/2, spec="transitory")` | Rcode-8-12.R | `sp.johansen(Canada, lags=3, trend="rt", test="trace")` | `vecrank prod e U rw, lags(3) trend(rtrend)` | ✅ (spec "transitory" vs "longrun" changes Γ, not the eigenvalues) |
| ex8_13_cajorls | VECM with r = 1, normalised β, α and its se, β se | Rcode-8-13.R | `sp.vec(Canada[["rw","prod","e","U"]], lags=3, rank=1, trend="rt")` | `vec rw prod e U, lags(3) rank(1) trend(rtrend)` | ✅ (α se: R uses Σ/N; Stata ML too — check; β se as in Stata's `_ce1`) |
| ex8_14_svec | SVEC with long- and short-run zero restrictions, bootstrap | Rcode-8-14.R | no StatsPAI function | no Stata command (`svar` is for stationary VARs) | ⛔ |
| ex8_15_svec_lr | over-identification LR test of the SVEC | Rcode-8-15.R | gap | none | ⛔ |
| ex8_16_irf | SVEC IRF of U, 48 steps, bootstrap | Rcode-8-16.R | gap | none | ⛔ |
| ex8_17_fevd | SVEC FEVD of U | Rcode-8-17.R | gap | none | ⛔ |

## Book-specific pitfalls

- **Listings depend on each other.** 2-2..2-7 use `varsimest` from 2-1; 8-2..8-6 use `H1` from
  8-1; 8-13..8-17 the `vecm` of 8-13/8-14 (note the column order changes: `rw, prod, e, U` in 8-13,
  `prod, e, U, rw` in 8-14). Keep the order in both Stata and StatsPAI.
- **Simulated data (Chapters 1–4).** urca's listings use R's RNG (`set.seed(123456)`, dse1
  `rng=list(seed=...)`). Draw in NumPy, save, read in Stata; the book's printed numbers are not
  reproducible. Mark the data step 🎲 and the estimates ✅ (both sides see the same draw).
- **`ur.df` lags** are lagged differences, as Stata `dfuller, lags()`. `type="none"/"drift"/"trend"`
  = `noconstant` / default / `trend`. The φ statistics are F tests on the test regression.
- **`ur.pp(lags="long")`** = ⌊12 (n/100)^{1/4}⌋; `"short"` = ⌊4 (n/100)^{1/4}⌋. Compute and pass
  it; urca centres the trend (t − n/2), which changes the intercept, not Z-tau.
- **`ur.ers` lag.max** fixes the lag (no selection). Compare only the reported lag with
  `dfgls, maxlag()`; Stata's `dfgls` uses a common sample across lags (Becketti ❌).
- **Johansen deterministic terms.** urca `ecdet="none"` = Stata `trend(constant)` =
  `sp.johansen(trend="c")`; `"const"` = `rconstant` = `"rc"`; `"trend"` = `rtrend` = `"rt"`.
  `K` = levels lags = Stata `lags()`. Seasonal dummies in urca are centred (`season=4`); Stata
  `sindicators()` takes uncentred indicator variables — this changes the constant, not the rank
  statistics.
- **zandrews** must be installed (`ssc install zandrews`) and named in the do-file header.
- **VAR "both"** adds a linear trend: Stata `exog(t)` with `t` = 1..T of the estimation sample
  (as vars does).

## StatsPAI gaps found while planning

- `sp.johansen` / `sp.vec` / `sp.johansen_lrtest`: no seasonal dummies and no exogenous
  (unrestricted) dummies (urca `season=`, `dumvar=`).
- No `bh6lrtest` (partly known cointegrating vectors), no Lütkepohl–Saikkonen–Trenkler test
  (`cajolst`).
- No SVEC (structural VECM with long-run restrictions), so no SVEC IRF/FEVD or over-identification
  test.
- VAR diagnostics missing: multivariate portmanteau (`serial.test` PT), multivariate ARCH-LM
  (`arch.test`), OLS-CUSUM / fluctuation stability, instantaneous causality.
- Unit-root tests missing: ERS P-test, Schmidt–Phillips, HEGY, Phillips–Ouliaris cointegration
  test.
- No long-memory tools (fracdiff simulation, R/S, GPH).

## Suggested order

1. `ch05_unit_roots.py` (S) and `ch07_single_equation.py` (S): real data, ADF/PP/KPSS/OLS.
2. `ch08_multiple_equation.py` Canada part (M): VARselect, VAR, Johansen, VECM — follow Becketti.
3. `ch01_univariate_stationary.py` (S), `ch06_breaks_seasonal.py` (S, after `ssc install zandrews`).
4. `ch02_var_svar.py` (M, simulated draws), `ch04_cointegration.py` (S).
5. `ch08` UKpppuip/denmark rows (variant without dummies; S) and `ch03_nonstationary.py` (S).
