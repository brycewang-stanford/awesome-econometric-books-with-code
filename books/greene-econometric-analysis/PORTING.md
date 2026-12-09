# Porting plan: Greene, *Econometric Analysis* (8th ed., 2018)

Status: done (2026-12-08). The scripts, not this plan, are authoritative for ids and specifications; results and what is not covered are in [`README.md`](README.md) and [`parity/PARITY.md`](parity/PARITY.md). A graduate econometrics text whose examples are worked in
NLOGIT; the port rebuilds them from Greene's published data tables with
StatsPAI and checks each against Stata 18.

## Scope

- **Book's code.** None from Greene. `original/negash-r/` holds Solomon
  Negash's R replications of Chapters 1, 2, 3 and 5 only (4 files, 582 lines,
  printed output kept as `##` lines; no example numbers in them). Every other
  chapter has to be rebuilt from the data and the book text.
- **Data module.** `gr_data.py`: `read("F4.1")` … `read("F21.1")`, `read("C.1")`
  (43 tables, Greene's upper-case variable names; F3.2 and F7.1 assembled as
  on Greene's page). `names()` lists them. F15.1 is proprietary and absent.
- **Planned scripts.** 20 chapter scripts (`ch01`–`ch21`, no `ch12`
  unless the agent finds a data-based example there). About 110–130 examples
  can be rebuilt from the data; about 95 of them can be checked against
  Stata; Monte Carlo/bootstrap examples get 🎲; Bayesian examples are
  checkable only as 🎲 against `bayes:`.
- **Out of scope.** Pure theory examples; examples on F15.1 (Bertschek and
  Lechner); NLOGIT-only latent class and random-parameter variants that
  neither StatsPAI nor Stata fit (listed per chapter below); figures.

### Example numbers: what is sure and what is a guess

No copy of the book is on this machine. Three levels of certainty are used
below, and the porting agent must keep them apart:

- **sure (code):** Negash's R reproduces the computation; the numbers in his
  `##` output are the target (they match the printed book in the pages
  checked).
- **sure (data):** the data table is numbered after the chapter that first
  uses it (Table F*n*.*k* belongs to Chapter *n*), and its title names the
  application (e.g. F18.2 travel mode → conditional/nested logit in
  Chapter 18). The model is the standard one for that application; the
  exact specification still has to be read off the book.
- **guess:** the example number, or a later chapter re-using a data set.
  Marked *(guess)*. Confirm against the book before naming a variable `exN_M`.

**Ids.** Use `exN_M` only for confirmed example numbers. Until then use
`secN_K_<name>` with `K` the running order inside the chapter script
(e.g. `sec5_1_monet`, `sec5_4_translog_f`); rename once confirmed. Both
match `tools/compare.py`'s pattern.

## Chapter plan

General command map for this book:

| Method | StatsPAI | Stata 18 |
|---|---|---|
| OLS, restricted LS | `sp.regress`, `sp.cnsreg` | `regress`, `cnsreg` |
| F / Wald tests, lincom | `sp.test`, `sp.lincom` | `test`, `testparm`, `lincom` |
| Chow test | `sp.chow_test` | `regress … i.d##c.x` + `test` |
| White / HC1 | `sp.regress(..., robust="hc1")` (`"hc0"` for R's default `vcovHC(type="HC0")`) | `regress, vce(robust)` (HC1) |
| Newey-West | `sp.regress(..., robust="hac", hac_lags=L, hac_small=True)` | `newey, lag(L)` |
| J test (non-nested) | no StatsPAI function: fitted values of the rival model added by hand | `nnest` (SSC, installed) or by hand |
| Box-Cox | `sp.boxcox` | `boxcox` |
| NLS | `sp.nls` | `nl` |
| Quantile regression | `sp.qreg` | `qreg` |
| Kernel density / local regression | `sp.kdensity`, `sp.lpoly` | `kdensity`, `lpoly` |
| IV, LIML, Hausman | `sp.ivreg`, `sp.liml`, `sp.hausman`, `sp.iv_diag` | `ivregress 2sls/liml`, `estat endogenous`, `ivreg2` (SSC, installed) |
| SUR, 3SLS | `sp.sureg`, `sp.three_sls` | `sureg`, `reg3` |
| Panel FE/RE/BE, Hausman–Taylor | `sp.panel(method="fe"/"re"/"be")`, `sp.xthtaylor` | `xtreg fe/re/be`, `xthtaylor` |
| Dynamic panel | `sp.xtabond`, `sp.xtdpdsys` | `xtabond`, `xtdpdsys`, `xtabond2` (SSC, installed) |
| GMM | `sp.gmm` | `gmm` |
| Frontier | `sp.frontier`, `sp.xtfrontier` | `frontier`, `xtfrontier`, `sfpanel` (SSC, installed) |
| Binary / bivariate / panel binary | `sp.probit`, `sp.logit`, `sp.biprobit`, `sp.panel_probit`, `sp.panel_logit` | `probit`, `logit`, `biprobit`, `xtprobit`, `xtlogit` |
| Multinomial / conditional / nested / mixed logit | `sp.mlogit`, `sp.clogit`, `sp.nlogit`, `sp.mixlogit` | `mlogit`, `cmclogit`/`clogit`, `nlogit`, `cmmixlogit` (built in; SSC `mixlogit` is **not** installed) |
| Ordered | `sp.oprobit`, `sp.ologit` | `oprobit`, `ologit` |
| Counts | `sp.poisson`, `sp.nbreg`, `sp.zinb`, `sp.hurdle` | `poisson`, `nbreg`, `zinb`, `churdle`/two parts |
| Truncation, censoring, selection | `sp.truncreg`, `sp.tobit`, `sp.heckman` | `truncreg`, `tobit`, `heckman` |
| Duration | `sp.survreg`, `sp.aft`, `sp.cox` | `streg`, `stcox` |
| Matching | `sp.psmatch2`, `sp.match` | `teffects psmatch`, `psmatch2` (SSC, installed) |
| AR(1) errors, ARMA, GARCH | `sp.prais`, `sp.arima`, `sp.garch` | `prais`, `arima`, `arch` |
| Unit roots, cointegration | `sp.unitroot`, `sp.engle_granger`, `sp.johansen`, `sp.vec` | `dfuller`, `pperron`, `kpss` (SSC, installed), `vecrank`, `vec` |
| Bayesian regression | `sp.bayes_regress` | `bayes: regress` (🎲) |

### ch01_econometrics.py — Econometrics
Original code: `original/negash-r/chapter01.R:1-57`.
Data: `read("F1.1")` (10 obs, 2000–2009; columns `Year`, `C`, `X`).

| Example id | What the book computes | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec1_1_keynes | Keynes consumption function C on X (Figure 1.1) — sure (code) | chapter01.R:5-12 | `sp.regress("C ~ X", data=d)` | `regress C X` | ✅ |
| sec1_2_apc | APC = C/X on X | chapter01.R:30-40 | `sp.regress("APC ~ X", ...)` | `regress apc X` | ✅ |

### ch02_linear_regression.py — The Linear Regression Model
Original code: `original/negash-r/chapter02.R:1-139`.
Data: `F2.1` (11 obs, 1940–1950, `W` = war-year dummy), `F5.1` (Mroz, 753;
subsample `LFP == 1`, 428 obs), `F2.2` (gasoline, 52 obs).

| Example id | What the book computes | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec2_1_keynes_all | C on X, 1940–50 — sure (code) | chapter02.R:4-9 | `sp.regress("C ~ X")` | `regress C X` | ✅ |
| sec2_1_keynes_war / _peace | same for W==1 / W==0 | chapter02.R:10-14 | `sp.regress` on subsets | `regress C X if W==1` | ✅ |
| sec2_2_earn1/2/3 | ln(WHRS·WW) on WE; + WA; + WA² (women working) — sure (code) | chapter02.R:16-22 | `sp.regress("np.log(WHRS*WW) ~ WE + WA + I(WA**2)")` | `regress lnearn WE WA c.WA#c.WA if LFP==1` | ✅ |
| sec2_3_gasoline | ln(G/(Pop·Pg)) on ln income, ln Pg, ln Pnc, ln Puc — sure (code) | chapter02.R:24-26 | `sp.regress` | `regress` | ✅ |
| sec2_4_sim | Figure 2.2, y = 25 + 5x + 5x² + e, OLS of y on x (seed 123) | chapter02.R:28-35 | draw in Python, save CSV, `sp.regress` | Stata reads the CSV, `regress` | ✅ (same draws) |

### ch03_least_squares.py — Least Squares Regression
Original code: `original/negash-r/chapter03.R:1-101`.
Data: `F3.1` (15 obs; `RealInv`, `Trend`, `RealGNP`, `Interest`, `Infl`), `F2.1`.

| Example id | What the book computes | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec3_1_inv_a / _b | RealInv on Trend + RealGNP; on Trend only (Table 3.1 coefficients) — sure (code) | chapter03.R:10-11 | `sp.regress` | `regress` | ✅ |
| sec3_2_inv_full | RealInv on Trend, RealGNP, Interest, Infl | chapter03.R:12-13 | `sp.regress` | `regress` | ✅ |
| sec3_3_cor / sec3_3_pcor | simple and partial correlations of RealInv with each regressor (Table 3.2) | chapter03.R:14-18 | `pandas.corr` + partial correlation from the inverse correlation matrix (no StatsPAI pcorr) | `pcorr RealInv Trend RealGNP Interest Infl` | ✅ (scalars: `r(p_corr)` matrix → `psc`) |
| sec3_4_anova | ANOVA of C on X (1940–50), R² | chapter03.R:20-21 | `sp.regress(...).rsquared` | `regress C X`, `e(r2)`, `e(mss)`, `e(rss)` | ✅ |
| sec3_5_war | C on X for W==0; C on X + W | chapter03.R:22-24 | `sp.regress` | `regress` | ✅ |
| sec3_6_inv_r2 | R², SSR, F of the full investment model vs constant-only | chapter03.R:26-30 | `sp.regress`, `sp.test` | `regress`, `test` | ✅ |

### ch04_estimating_regression.py — Estimating the Regression Model by Least Squares
Original code: none (Negash's page 4 is gone).
Data: `F4.1` Monet (430), `F4.2` Longley (16 rows — Greene's file has an
extra row; check), `F4.3` movie buzz (62), `F4.4` Christensen–Greene cost
(158 rows: **keep the first 123 firms**, the rest are 35 holding companies;
Greene's notes), `F4.5` Filipelli NIST (82), `F3.2` Koop–Tobias.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec4_1_monet | ln Price on ln Area, aspect ratio (430 paintings) — sure (data); same model as Negash ch05 `OLS1` | `sp.regress` | `regress` | ✅ |
| sec4_2_bootstrap | bootstrap SEs of the Monet regression, B = 5000 (Negash puts it on his ch05 page, chapter05.R:270-280) *(guess: Ch 4 bootstrap example)* | draws in Python (indices to CSV), `sp.bootstrap` or loop | Stata reads the same index draws, loop `regress` | 🎲 → ✅ if the same index draws are used |
| sec4_3_longley | Longley regression and its multicollinearity (Table 4.x; VIF) — sure (data) | `sp.regress`, `sp.estat(r, "vif")` | `regress`, `estat vif` | ✅ |
| sec4_4_filipelli | NIST Filipelli degree-10 polynomial, numerical accuracy — sure (data) | `sp.regress` (check the solver keeps all 11 terms) | `regress` (Stata may drop terms) | ⚠️ expected; document NIST certified values |
| sec4_5_movies | box office on buzz variables; prediction interval *(guess: Example 4.x forecast)* | `sp.regress`, predict | `regress`, `predict, stdf` | ✅ |
| sec4_6_cost | Christensen–Greene cost function, 123 firms, ln(C/Pf) on ln Q, ln² Q, ln(Pl/Pf), ln(Pk/Pf) *(guess)* | `sp.regress` | `regress` | ✅ |
| sec4_7_kt | Koop–Tobias wage equation (F3.2) with ability *(guess)* | `sp.regress` | `regress` | ✅ |

### ch05_hypothesis_tests.py — Hypothesis Tests and Model Selection
Original code: `original/negash-r/chapter05.R:1-285`.
Data: `F4.1`, `F5.1` (LFP==1), `F5.2` (macro quarterly, 204), `F5.3` (27 states).

| Example id | What the book computes | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| sec5_1_monet / _hc1 | Monet regression, OLS and White (HC1) SEs — sure (code) | chapter05.R:5-31 | `sp.regress(..., robust="hc1")` | `regress, vce(robust)` | ✅ |
| sec5_2_earn | ln earnings on WA, WA², WE, KIDS (KL6+K618>0) — sure (code); also its `vcov` | chapter05.R:43-75 | `sp.regress` | `regress` | ✅ |
| sec5_2_earn_f | overall F of that regression | chapter05.R:151 | `.fvalue` | `e(F)` | ✅ |
| sec5_3_inv_u / _r | ln real investment on TBILRATE, INFL, ln REALGDP, trend (unrestricted) and with the real rate (restricted); `start=2` drops the first quarter — sure (code) | chapter05.R:84-147 | `sp.regress` on `d.iloc[1:]`; F from SSRs or `sp.test(r, "TBILRATE + INFL = 0")` | `regress … in 2/l`, `test TBILRATE + INFL = 0` | ✅ |
| sec5_4_translog / _cd_f | translog vs Cobb–Douglas, SIC 33 (F5.3); F test of the 3 second-order terms — sure (code) | chapter05.R:156-185 | `sp.regress`, `sp.test` | `regress`, `test` | ✅ |
| sec5_5_cons_j | J test, ln C on ln Y + ln C(-1) vs ln Y + ln Y(-1) (F5.2) — sure (code) | chapter05.R:209-258 | two `sp.regress`; J by hand (fitted values of the rival) | `nnest` or by hand | ✅ (the t of the added fitted value) |
| sec5_6_vuong | Vuong test between the two consumption models *(guess)* | `sp.vuong` | by hand | ✅ |

### ch06_functional_form.py — Functional Form, Difference in Differences, and Structural Change
Original code: none. Data: `F6.1` airlines (90 = 6 × 15), `F6.2` Nerlove
(159 rows: **first 145 firms only**; the extra rows are aggregates),
`F6.3` WHO (840), `F6.4` Solow (41), `F6.5` baseball (468), `F2.2` gasoline.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec6_1_airline_dummies | airline cost with firm and year dummies; F tests of the dummy groups — sure (data) | `sp.regress("… + C(I) + C(T)")`, `sp.test` | `regress … i.I i.T`, `testparm` | ✅ |
| sec6_2_nerlove | Nerlove: ln cost on ln output (and its square), ln prices; returns to scale — sure (data) | `sp.regress`, `sp.nlcom` for scale | `regress`, `nlcom` | ✅ |
| sec6_3_solow | Solow technical change, ln(Q/A) on ln k; break test 1942 *(guess: Chow test)* | `sp.chow_test` | `regress` with interactions + `test` | ✅ |
| sec6_4_gas_break | gasoline demand, break 1973/74: Chow test and Wald test with unequal variances — sure (data, Greene's classic) | `sp.chow_test`, `sp.regress` on subsamples | `regress` + `test` | ✅ |
| sec6_5_who | WHO health attainment (COMP) on ln health exp, ln educ, squares *(guess)* | `sp.regress` | `regress` | ✅ |
| sec6_6_baseball | attendance and team quality; DiD-style comparison *(guess: the DiD example)* | `sp.regress` | `regress` | ✅ |

### ch07_nonlinear_regression.py — Nonlinear, Semiparametric, and Nonparametric Regression
Data: `F7.2` Zellner–Revankar transportation equipment (25), `F7.1`
German health (27,326), `F7.3` credit default (13,444), `F5.2`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec7_1_zr | generalized production function (Zellner–Revankar) by NLS — sure (data) | `sp.nls` | `nl` | ✅ (same start values; Stata `nl` uses the same SSR minimum) |
| sec7_2_boxcox | Box–Cox consumption/money demand on F5.2 *(guess)* | `sp.boxcox` | `boxcox` | ✅ (compare λ and log L) |
| sec7_3_income_nls | exponential regression of income (HHNINC) on covariates by NLS (F7.1) *(guess)* | `sp.nls` | `nl` | ✅ |
| sec7_4_qreg | quantile regressions of credit card spending / income (F7.3) *(guess)* | `sp.qreg` | `qreg` | ✅ (coef; SEs ⚠️ if kernels differ — use `vce(iid)`) |
| sec7_5_kernel | kernel density and local linear regression (F7.3 or F7.1) *(guess)* | `sp.kdensity`, `sp.lpoly` | `kdensity`, `lpoly` (same kernel, same bandwidth) | ✅ at fixed bandwidth |

### ch08_endogeneity_iv.py — Endogeneity and Instrumental Variable Estimation
Data: `F8.1` Cornwell–Rupert (4,165 = 595 × 7), `F5.1` Mroz, `F3.2` Koop–Tobias.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec8_1_wage_iv | ln wage on WKS (endogenous), instruments from Cornwell–Rupert — sure (data) | `sp.ivreg` | `ivregress 2sls` | ✅ |
| sec8_2_hausman | Hausman/Wu test of WKS | `sp.estat(r, "endogenous")` or `sp.hausman` | `estat endogenous` | ✅ |
| sec8_3_weakiv | first-stage F, weak-IV diagnostics | `sp.iv_diag` | `estat firststage`, `ivreg2` | ✅ |
| sec8_4_liml | LIML version | `sp.liml` | `ivregress liml` | ✅ |
| sec8_5_mroz_iv | Mroz labour supply/education IV *(guess)* | `sp.ivreg` | `ivregress` | ✅ |

### ch09_heteroscedasticity.py — The Generalized Regression Model and Heteroscedasticity
Data: `F9.1` credit card expenditure (100 rows; Greene uses the 72 with
positive expenditure — check), `F9.2` Baltagi–Griffin gasoline (342).

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec9_1_avgexp | AVGEXP on Age, OwnRent, Income, Income² — sure (data); OLS, White HC0/HC1 | `sp.regress(robust="hc0"/"hc1")` | `regress, vce(robust)` (HC1; HC0 = rescale) | ✅ |
| sec9_2_white / _bp | White and Breusch–Pagan tests | `sp.estat(r, "white")`, `sp.estat(r, "hettest")` | `estat imtest, white`, `estat hettest` | ✅ |
| sec9_3_wls / _fgls | WLS with weights 1/Income, 1/Income²; two-step FGLS (multiplicative) | `sp.regress(weights=...)` | `regress [aw=...]` | ✅ |
| sec9_4_groupwise | groupwise heteroscedasticity, OECD gasoline (F9.2) *(guess)* | `sp.panel_fgls(panels="heteroskedastic")` | `xtgls, panels(hetero)` | ✅ |

### ch10_systems.py — Systems of Regression Equations
Data: `F10.4` Grunfeld (200; Greene uses 5 or 10 firms — check), `F10.2`
Berndt–Wood manufacturing costs (25), `F10.3` Klein Model I (22), `F10.1`
Munnell (816).

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec10_1_grunfeld_sur | SUR of firm investment equations — sure (data) | `sp.sureg` | `sureg` | ✅ (FGLS two-step; iterate both or neither: `sureg, isure` ↔ `method="igls"` if available) |
| sec10_2_munnell_sur | SUR by region for Munnell production *(guess)* | `sp.sureg` | `sureg` | ✅ |
| sec10_3_translog_shares | translog cost with share equations, symmetry constraints, one share dropped — sure (data) | no StatsPAI function: `sp.sureg(equations, data, method)` takes no cross-equation constraints, and `sp.cnsreg` per equation is not the same | `sureg, constraints()` | ⛔ → gap |
| sec10_4_klein_2sls / _3sls / _liml | Klein Model I: OLS, 2SLS, 3SLS, LIML — sure (data, classic) | `sp.ivreg`, `sp.three_sls`, `sp.liml` | `ivregress 2sls`, `reg3`, `ivregress liml` | ✅ |

### ch11_panel_data.py — Models for Panel Data
Data: `F8.1` Cornwell–Rupert, `F6.1` airlines, `F7.1` German health,
`F10.1` Munnell, `F6.3` WHO, `F9.2`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec11_1_cr_pooled/_fe/_re/_be | wage equation, pooled, FE, RE, between — sure (data) | `sp.panel(method="pooled"/"fe"/"re"/"be")` | `regress`, `xtreg fe/re/be` | ✅ |
| sec11_2_hausman | Hausman FE vs RE | `sp.hausman` | `hausman` | ✅ |
| sec11_3_mundlak | Mundlak/CRE | `sp.panel(method="mundlak")` | `xtreg re` with group means | ✅ |
| sec11_4_ht | Hausman–Taylor (ED, FEM, BLK time-invariant; endogenous set from the book) — sure (data, classic Cornwell–Rupert) | `sp.xthtaylor` | `xthtaylor` | ✅ |
| sec11_5_airline_2way | airline cost, two-way FE/RE *(guess)* | `sp.panel(method="twoway")` | `xtreg … i.T, fe` | ✅ |
| sec11_6_cluster | cluster-robust SEs | `sp.panel(..., cluster=...)` | `xtreg, vce(cluster id)` | ✅ |

### ch13_gmm.py — Minimum Distance Estimation and GMM
Data: `F13.1` Dahlberg–Johansson municipal expenditure (2,385 = 265 × 9).

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec13_1_ab | dynamic panel (expenditure on lags of expenditure, revenue, grants) by Arellano–Bond — sure (data) | `sp.xtabond` | `xtabond` / `xtabond2` | ✅ (one-step; two-step SEs: Windmeijer in both) |
| sec13_2_gmm_iv | GMM IV for the Cornwell–Rupert wage equation *(guess)* | `sp.gmm` or `sp.ivreg(vce="gmm")` if supported | `ivregress gmm` | ✅ |

### ch14_mle.py — Maximum Likelihood Estimation
Data: `F14.1` Spector–Mazzeo program effectiveness (32: GRADE, GPA, TUCE,
PSI), `F14.2` Spanish dairy farms (1,482), `F7.1`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec14_1_psi_probit / _logit | GRADE on GPA, TUCE, PSI — sure (data, classic) | `sp.probit`, `sp.logit` | `probit`, `logit` | ✅ |
| sec14_2_dairy_cd / _translog | dairy Cobb–Douglas/translog production by OLS and frontier *(guess)* | `sp.regress`, `sp.frontier` | `regress`, `frontier` | ✅ |
| sec14_3_docvis_poisson | Poisson MLE of DOCVIS (F7.1) *(guess)* | `sp.poisson` | `poisson` | ✅ |

### ch15_simulation.py — Simulation-Based Estimation and Random Parameter Models
Data: `F14.2` dairy, `F7.1`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec15_1_bootstrap | bootstrap of a statistic (draws saved from Python) | `sp.bootstrap` | `bootstrap` reading the same draws | 🎲 / ✅ with shared draws |
| sec15_2_rp_frontier | random-parameters dairy production (NLOGIT) | no StatsPAI function for random-parameter linear models | `mixed` with random slopes is a different estimator | ⛔ not comparable |
| sec15_3_re_probit_sim | RE probit by simulation vs quadrature *(guess)* | `sp.panel_probit` (quadrature) | `xtprobit, re` | ✅ for the quadrature version |

### ch16_bayesian.py — Bayesian Estimation and Inference
| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec16_1_bayes_reg | posterior of a linear regression (F5.1 earnings) *(guess)* | `sp.bayes_regress` | `bayes: regress` | 🎲 (posterior means within MC error; use `PARITY_MC`) |

### ch17_binary_choice.py — Binary Outcomes and Discrete Choices
Data: `F7.1` German health (DOCTOR = DOCVIS>0, HOSPITAL), `F14.1`, `F17.1`
Burnett gender economics courses (132), `F5.1` (LFP).

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec17_1_lfp_probit/_logit | LFP on age, education, kids, income (Mroz) — sure (data) | `sp.probit`, `sp.logit`, `sp.margins` | `probit`, `logit`, `margins, dydx(*)` | ✅ |
| sec17_2_doctor | DOCTOR on age, income, kids, education, married (F7.1, pooled) | `sp.probit` | `probit` | ✅ |
| sec17_3_doctor_panel | RE probit, FE logit for DOCTOR (F7.1 panel) | `sp.panel_probit`, `sp.panel_logit(method="fe")` | `xtprobit, re`, `xtlogit, fe` | ✅ (same quadrature points: Stata `intpoints(12)` ↔ `n_quadrature=12`) |
| sec17_4_burnett | recursive bivariate probit (gender econ course, women's studies) — sure (data) | `sp.biprobit` | `biprobit` | ✅ |
| sec17_5_ivprobit | IV probit *(guess)* | `sp.ivprobit` | `ivprobit` | ✅ |

### ch18_multinomial_counts.py — Multinomial Choices and Event Counts
Data: `F18.2` travel mode (840 = 210 × 4; MODE, TTME, INVC, INVT, GC, HINC,
PSIZE), `F18.4` California utilities stated choice (17,232), `F18.3`
ship accidents (40; service months as exposure), `F7.1` (DOCVIS,
NEWHSAT), `F17.2`/`F18.1` Fair affairs.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec18_1_mode_clogit | conditional logit, travel mode (GC, TTME, alternative constants, HINC×air) — sure (data) | `sp.clogit(group=chid)` | `cmclogit` / `clogit` | ✅ |
| sec18_2_mode_nlogit | nested logit (fly vs ground) — sure (data) | `sp.nlogit` | `nlogit` | ✅ (RUM-consistent parameterisation on both sides) |
| sec18_3_utilities_mixl | mixed logit, California utilities — sure (data) | `sp.mixlogit` | `cmmixlogit` | 🎲 (simulated likelihood: Halton draws differ → compare within simulation error) |
| sec18_4_hsat_ordered | ordered probit of health satisfaction (NEWHSAT, 0–10) *(guess)* | `sp.oprobit` | `oprobit` | ✅ |
| sec18_5_ships_poisson / _nb | ship accidents, type/period/vintage, ln(service) offset — sure (data) | `sp.poisson(exposure=...)`, `sp.nbreg` | `poisson …, exposure()`, `nbreg` | ✅ |
| sec18_6_docvis_counts | DOCVIS Poisson, NB, ZINB, hurdle (F7.1) | `sp.poisson`, `sp.nbreg`, `sp.zinb`, `sp.hurdle` | `poisson`, `nbreg`, `zinb`, two-part | ✅ |
| sec18_7_mlogit | multinomial logit (F17.2 occupation or similar) *(guess)* | `sp.mlogit` | `mlogit` | ✅ |

### ch19_limited_dependent.py — Truncation, Censoring, Sample Selection
Data: `F18.1` Fair affairs (601), `F5.1` Mroz, `F19.1` Swiss railroads
(605, unbalanced), `F19.2` strike durations (62), `F19.3` LaLonde (2,675).

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec19_1_affairs_tobit | tobit of affairs — sure (data) | `sp.tobit(ll=0)` | `tobit …, ll(0)` | ✅ |
| sec19_2_mroz_heckman | Heckman two-step and ML, women's wages — sure (data, classic) | `sp.heckman(method="twostep"/"ml")` | `heckman …, twostep` / ML | ✅ |
| sec19_3_truncreg | truncated regression *(guess)* | `sp.truncreg` | `truncreg` | ✅ |
| sec19_4_swiss_frontier | panel stochastic frontier, Swiss railroads — sure (data) | `sp.xtfrontier` (time-invariant/decay); true FE/RE (Greene 2005) has no StatsPAI function | `xtfrontier`; `sfpanel` (installed) for true FE/RE | ✅ for `ti`/`tvd`; ⛔ true FE/RE → gap |
| sec19_5_strikes | Weibull/exponential/log-normal duration of strikes on production index — sure (data, Kennan) | `sp.survreg(dist="weibull")`, `sp.aft` | `streg, dist(weibull) time` | ✅ (AFT metric on both sides) |
| sec19_6_lalonde_psm | propensity score matching, LaLonde — sure (data) | `sp.logit` + `sp.psmatch2` | `teffects psmatch` / `psmatch2` | ✅ (ties: same sort order) |

### ch20_serial_correlation.py — Serial Correlation
Data: `F5.2` (macro), `F20.1` Bollerslev–Ghysels DM/£ returns (1,974).

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec20_1_dw_bg | money demand / investment with DW and Breusch–Godfrey *(guess)* | `sp.estat(r, "dwatson")`, `sp.estat(r, "bgodfrey", lags=…)` | `estat dwatson`, `estat bgodfrey` | ✅ |
| sec20_2_prais | Prais–Winsten / Cochrane–Orcutt | `sp.prais(method="prais"/"corc")` | `prais`, `prais, corc` | ✅ |
| sec20_3_newey | Newey–West SEs | `sp.regress(robust="hac", hac_lags=…, hac_small=True)` | `newey` | ✅ |
| sec20_4_garch | GARCH(1,1) of the DM/£ returns — sure (data) | `sp.garch(vce="oim")` | `arch y, arch(1) garch(1)` | ✅ (see repo note: `technique(nr) nrtolerance(1e-7)`) |

### ch21_nonstationary.py — Nonstationary Data
Data: `F21.1` money, output, deflator (136 quarterly), `F5.2`.

| Example id | What the book computes | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| sec21_1_adf | ADF tests of ln GDP, ln M1, ln deflator *(guess)* | `sp.unitroot(test="adf", lags=L)` | `dfuller, lags(L) trend` | ✅ (fixed lags on both sides) |
| sec21_2_pp_kpss | PP and KPSS | `sp.unitroot(test="pp"/"kpss")` | `pperron`, `kpss` (SSC) | ✅ |
| sec21_3_eg | Engle–Granger cointegration of money demand | `sp.engle_granger` | `regress` + `dfuller` of residuals (no constant) | ✅ (statistic; critical values differ by table) |
| sec21_4_johansen | Johansen trace test | `sp.johansen` | `vecrank, trend(constant) lags(p)` | ✅ |

## Book-specific pitfalls

- **Extra rows.** F4.4 (keep the first 123 firms), F6.2 (first 145 firms),
  F4.2 (16 rows for a 1947–1962 table: check which year to drop). `read`
  returns them unchanged on purpose.
- **F7.1** is the JAE file with Greene's two added columns; `NEWHSAT` is
  Greene's recode. Panel id `ID`, period `YEAR`.
- **F3.2** merges time-invariant columns on a generated person id
  (`PERSONID` = row order of `time_invar.dat`); check N = 17,919.
- **Negash's R uses `vcovHC(type="HC1")`** for the Monet table but R's
  default elsewhere is HC3; read each call.
- **`dynlm(..., start = 2)`** in Negash's investment regressions drops the
  first quarter (the lag of INFL); reproduce the sample exactly.
- **NLOGIT defaults.** Greene's own numbers come from NLOGIT; its MLE
  covariance is often BHHH or Hessian-based by choice, its RE probit uses
  Butler–Moffitt with a given number of points, and its mixed logit uses
  Halton draws. Stata is the reference here, not NLOGIT: note any gap to
  the printed book in `PARITY_NOTES`.
- **Bootstrap.** Draw the resample indices in Python (fixed seed), save
  them as CSV, have Stata loop over the same indices.

## StatsPAI gaps found while planning

- No non-nested J test / Cox test function (Stata `nnest`).
- No partial-correlation helper (`pcorr`).
- Random-parameter linear/frontier models (NLOGIT RPM) — none.
- True fixed/random effects stochastic frontier (Greene 2005) — none
  (`sfpanel` in Stata).
- `sp.sureg` has no constraints argument: cross-equation restrictions (translog share systems, Stata `sureg, constraints()`) are impossible. (Closed in StatsPAI 1.48.0: `sp.sureg(constraints=)`, used in `sec10_4_translog_*`.)

## Suggested order

1. ch02, ch03, ch05 (S each; code and printed output exist).
2. ch01, ch04, ch06, ch09 (S–M; OLS-family, data sure).
3. ch08, ch10, ch11, ch13 (M; IV, systems, panel).
4. ch14, ch17, ch18, ch19 (L; MLE, discrete choice, counts, selection).
5. ch07, ch20, ch21 (M); ch15, ch16 last (L, simulation/Bayesian, 🎲).
