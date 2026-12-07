# Porting plan: Verbeek, *A Guide to Modern Econometrics* (5th ed., 2017)

Status: in progress. ch02–ch05 scripts, do-files and parity results are on
disk (written by another agent); this plan covers what is left (ch06–ch10)
and records which examples cannot match the 5th edition. Verbeek's examples
are worked on his own data sets; the port reproduces Solomon Negash's R and
Stata replications with StatsPAI and checks them against Stata 18.

## Scope

- **Book's code.** None from Verbeek. `original/negash-r/chapter02.R` …
  `chapter10.R` (9 files, 4,606 lines, printed output kept as `##` lines)
  and `original/negash-stata/chapter02/03/04/05/10.txt` (Stata 16 logs,
  2,077 lines). Negash reads 5th-edition files from a local `Data/` folder.
- **Data module.** `vb_data.py`: `read(name)` for the 25 data sets of the
  **2nd edition** on Wiley's open legacy page (`names()` lists them). The
  5th-edition files are behind Wiley's instructor login (README, *Gaps*).
- **Planned scripts.** 9 (`ch02`–`ch10`); ch02–ch05 exist. About 75
  examples in all, about 25 of them left (ch06–ch10). Of those 25: 15
  checkable against Stata (✅), 3 🎲, 7 ⛔ for lack of data.
- **Out of scope.** Chapter 1 (no computation); figures; examples whose
  5th-edition data have no open copy and no usable 2nd-edition substitute
  (listed below as ⛔).

### Data: which examples can match the 5th edition

Checked by refitting Negash's regressions on the 2nd-edition files.

| 2nd-ed file | 5th-ed file Negash reads | Same numbers? | Examples |
|---|---|---|---|
| `wages1` | `Wages1` | yes (T2.1: 5.14692, 1.16610) | 2.1, 2.2, 2.7 |
| `housing` | `housing` | yes | 3.1–3.3 |
| `bwages` | `Bwages` | yes | 3.6–3.13 |
| `labour2` | `labour2` | yes | 4.1–4.6 |
| `icecream` | `icecream` | yes | 4.9–4.11 |
| `forward2c` | `Forward5` | yes for the GBP columns (−0.005112, 3.21217, N=275) | 4.12–4.13 |
| `schooling` | `schooling` | yes | 5.1–5.3 |
| `tobacco` | `tobacco` | yes (N=2,258) | 7.9–7.12 |
| `males` | `males` | yes | 10.2 |
| `capm2` | `Capm5` | **no** (N 516 vs 660; food β 0.790 vs 0.755) | 2.3–2.5 (ported on `capm2`; Stata parity holds, book numbers differ) |
| `benefits`, `wtp`, `patents`, `pricing` | same names | not verified: check N and one coefficient against Negash's `##` output first | 5.7, 7.2, 7.4–7.8 |
| `spurious`, `money` | same names | not verified | 9.1, 9.4–9.6 |
| `pe` | `priceearnings` | no (sample to 2009 vs older) | 8.x P/E |
| `ppp` | `ppp2` | no (euro area vs older series) | 8.x, 9.2–9.3 |
| `irates` | `irates5` | no | 8.x term structure |
| `garch` | `usd` | no (different currency/period) | 8.10–8.13 GARCH |
| none | `Capm5`-era `madoff`, `predictsp5`, `institutions`, `credit`, `inflation`, `debtratio` | no open copy | 2.6, 3.4–3.5, 5.4–5.6, 7.3, 8.6–8.9, 10.3–10.4 |

Rule for the porting agent: where the 2nd-edition file reproduces Negash's
numbers, compare to them in the notebook text. Where only an older version
exists, run the example on it, check StatsPAI against Stata (parity is
still ✅), and say in `PARITY_NOTES` that the book's numbers differ. Where no
file exists, keep the example as a markdown cell with Negash's numbers and
mark it ⛔.

## Chapter plan

### ch02_linear_regression.py, ch03_interpreting_models.py, ch04_heteroskedasticity_autocorrelation.py, ch05_iv_gmm.py — done
Existing ids: `ex2_1`–`ex2_7_*`, `ex3_1`–`ex3_13`, `ex4_1`–`ex4_13_*`,
`ex5_1`–`ex5_7_*`. Not covered there, for lack of data: 2.6 (`madoff`),
3.4–3.5 (`predictsp5`), 5.4–5.6 (`institutions`). Do not redo these scripts;
fix them only if `tools/compare.py` fails.

### ch06_maximum_likelihood.py — Maximum Likelihood Estimation and Specification Tests
Original code: `original/negash-r/chapter06.R:1-123` (no Stata log).
Data: none; Negash simulates.

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec6_1_bernoulli_ll | log-likelihood of p for N=100, N1=44 (Figure 6.1); maximum at p=0.44 | chapter06.R:3-20 | closed form in numpy; check with `sp.logit("y ~ 1")` on 44 ones / 56 zeros (intercept = logit(0.44)) | `logit y` on the same 100 rows | ✅ |
| sec6_2_normal_ll | normal likelihood of μ on 100 draws (Figure) | chapter06.R:22-60 | draws in Python, saved as CSV; `sp.regress("x ~ 1")` gives μ̂ | `regress x` on the CSV | ✅ (same draws) |
| sec6_3_lm_tests | LM/score tests as auxiliary regressions (no data in Negash) | — | skip or use `wages1` with `sp.estat(r, "hettest")` | `estat hettest` | ✅ if done |

Effort S. The R script uses `rnorm` without a portable seed: save the draws.

### ch07_limited_dependent.py — Models with Limited Dependent Variables
Original code: `original/negash-r/chapter07.R:1-597` (no Stata log).
Data: `read("benefits")` (Table 7.2; 4,877 obs in the book), `credit`
(missing), `read("wtp")`, `read("patents")` (181 firms), `read("tobacco")`
(2,724 households; 2,258 with positive totals as Negash uses them — check
the filter at chapter07.R:388-394).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_2_lpm / _logit / _probit | applying for benefits: LPM, logit, probit on rr, rr², age, age², tenure, slack, abol, seasonal, head, married, dkids, dykids, smsa, nwhite, yrdispl | chapter07.R:9-100 | `sp.regress`, `sp.logit`, `sp.probit` | `regress`, `logit`, `probit` | ✅ (verify N=4,877 first) |
| ex7_3_credit_logit / _ologit | credit ratings, binary logit and ordered logit | chapter07.R:107-175 | `sp.logit`, `sp.ologit` | `logit`, `ologit` | ⛔ `credit` has no open copy |
| ex7_4_wtp_null / ex7_5_wtp | willingness to pay, ordered probit without and with age, female, income (table numbers *(guess)*) | chapter07.R:179-265 | `sp.oprobit` | `oprobit` | ✅ (cut points: R `polr` reports ζ, Stata `/cut`; same values) |
| ex7_6_poisson / ex7_7_nb | patents 1991 on ln R&D 1991 and sector/country dummies: Poisson, quasi-Poisson SEs, NegBin II (table numbers *(guess)*) | chapter07.R:270-385 | `sp.poisson`, `sp.poisson(..., vce="robust")` for the QML column, `sp.nbreg` | `poisson`, `poisson, vce(robust)`, `nbreg` | ✅ (R quasi-Poisson scales SEs by √φ, not sandwich: compare the scaled SEs by hand, note in `PARITY_NOTES`) |
| ex7_9_tobit | budget-share tobits, alcohol and tobacco | chapter07.R:388-420 | `sp.tobit(ll=0)` | `tobit share1 …, ll(0)` | ✅ |
| ex7_10_ols | OLS on positive shares | chapter07.R:423-455 | `sp.regress` on the subset | `regress … if share1>0` | ✅ |
| ex7_11_probit | probit for positive shares, + blue/white collar instruments | chapter07.R:458-490 | `sp.probit` | `probit` | ✅ |
| ex7_12_heckman | two-step Engel curves (Heckman), alcohol and tobacco | chapter07.R:495-570 | `sp.heckman(method="twostep")` | `heckman …, select(…) twostep` | ✅ (sampleSelection's `selection(method="2step")` = Stata `twostep`) |

Effort M.

### ch08_univariate_time_series.py — Univariate Time Series Models
Original code: `original/negash-r/chapter08.R:1-1279` (no Stata log).
Data: `priceearnings` (missing; `read("pe")` is an older sample),
`ppp2` (missing; `read("ppp")` older), `inflation` (missing), `irates5`
(missing; `read("irates")` older), `usd` (missing; `read("garch")` is the
2nd-edition exchange-rate series).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| sec8_1_arma_acf | theoretical ACFs of AR(1), MA(1) (figures) | chapter08.R:1-46 | numpy (ARMA ACF formula) | none needed | ⛔ figure only |
| sec8_2_pe_df / _adf | DF/ADF(0–6) of log P/E with trend | chapter08.R:48-121 | `sp.unitroot(data=pe, y="lnpe", test="adf", trend="ct", lags=k)` | `dfuller lnpe, trend lags(k) regress` | ✅ on `pe`; book ≠ |
| sec8_3_ppp_adf | ADF(0–12) of log CPI euro/UK and log FX, real FX | chapter08.R:123-210 | `sp.unitroot(..., lags=k)` | `dfuller …, lags(k)` | ✅ on `ppp`; book ≠ |
| sec8_4_infl_ar3 / _ar4 / _arma / _ar6 | inflation AR(3), AR(4), ARMA, AR(6) by ML with Ljung–Box(6, 12) | chapter08.R:212-777 | `sp.arima(order=(p,0,q), method=…)`, `sp.ljungbox` | `arima infl, ar(1/3)`, `wntestq resid, lags(6)` | ⛔ `inflation` missing (no 2nd-ed series) |
| sec8_5_irates | term structure: unit roots and expectations regressions | chapter08.R:699-870 | `sp.unitroot`, `sp.regress` | `dfuller`, `regress` | ✅ on `irates`; book ≠ |
| sec8_6_arch6 / _garch / _garcht / _egarch | exchange-rate returns: ARCH(6), GARCH(1,1), GARCH-t, EGARCH | chapter08.R:874-1279 | `sp.garch(p=…, q=…, dist="normal"/"t", model="garch"/"egarch", vce="oim")` | `arch r, arch(1/6)`; `arch r, arch(1) garch(1)`; `…, distribution(t)`; `arch r, earch(1) egarch(1)` | ✅ on `garch`; book ≠ (see `reference` note on `technique(nr) nrtolerance(1e-7)`; EGARCH: `technique(bhhh 20 nr)`) |

Effort L. rugarch reports robust (sandwich) SEs next to the plain ones; Stata's
`vce(robust)` matches the robust block, `vce(oim)` the plain block.

### ch09_multivariate_time_series.py — Multivariate Time Series Models
Original code: `original/negash-r/chapter09.R:1-676` (no Stata log).
Data: `read("spurious")`, `ppp2` (missing; `ppp` older), `read("money")`
(m, y, tbr, infl, cpr; quarterly US).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_spurious | regression of two independent random walks | chapter09.R:6-25 | `sp.regress` | `regress` | ✅ (verify against Negash's `##` first) |
| sec9_2_ppp_eg | PPP: log FX on log price ratio and on both CPIs, DF/ADF(0–6) of residuals (no constant) | chapter09.R:28-118 | `sp.regress` + `sp.unitroot(resid, trend="n", lags=k)`; `sp.engle_granger` for the one-step version | `regress`, `predict u, r`, `dfuller u, noconstant lags(k)` | ✅ on `ppp`; book ≠ |
| sec9_3_ppp_johansen | Johansen max-eigenvalue, K=3 and K=13, restricted constant | chapter09.R:122-200 | `sp.johansen(d, lags=K, trend="rc", test="maxeig")` | `vecrank …, lags(K) trend(rconstant) max` | ✅ on `ppp`; book ≠ |
| ex9_4_md / ex9_4_fe / ex9_4_rp | money demand, Fisher equation, real-rate regressions (static OLS) | chapter09.R:202-355 | `sp.regress` | `regress` | ✅ |
| ex9_5_trace5 / _trace6 / _eigen5 / _eigen6 | Johansen trace and max-eigen tests, 5 and 6 lags | chapter09.R:359-555 | `sp.johansen(d, lags=…, trend="rc", test="trace"/"maxeig")` | `vecrank m y tbr infl cpr, lags(5) trend(rconstant)` | ✅ (`ca.jo(K=5)` = 5 lags in levels = Stata `lags(5)`) |
| ex9_6_md_vec / _rp_vec | VECM, cointegrating vectors normalised on m and cpr | chapter09.R:560-676 | `sp.vec(d, lags=6, rank=r, trend="rc")` | `vec …, rank(r) lags(6) trend(rconstant)` | ✅ (β normalisation: Stata Johansen normalisation vs urca's; compare normalised vectors) |

Effort M. `sp.johansen(trend="rc")` is the restricted constant
(urca `ecdet="const"` = Stata `rconstant`); `lags` counts lags in levels as
`ca.jo(K=)` and `vecrank, lags()` do — confirm on the first table.

### ch10_panel_data.py — Models Based on Panel Data
Original code: `original/negash-r/chapter10.R:1-237`,
`original/negash-stata/chapter10.txt:1-492` (Stata commands at lines 24,
51, 86, 109, 188, 216, 254, 309, 357, 405, 440).
Data: `read("males")` (545 men × 8 years = 4,360; `xtset NR YEAR`),
`debtratio` (missing).

| Example id | What the book computes | Original | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_2_be / _fe / _pols / _re | wage on SCHOOL, EXPER, EXPER2, UNION, MAR, BLACK, HISP, PUB: between, within, pooled OLS, RE | chapter10.R:7-50; chapter10.txt:24-145 | `sp.panel(d, "WAGE ~ SCHOOL + …", entity="NR", time="YEAR", method="be"/"fe"/"pooled"/"re")` | `xtreg … , be` / `fe`, `regress`, `xtreg …, re` | ✅ (RE: Swamy–Arora on both sides) |
| ex10_2_hausman | Hausman FE vs RE | — | `sp.hausman` | `hausman FE RE` | ✅ |
| ex10_3_pols / _fe / _fd | dynamic debt-ratio model: OLS, within, first differences | chapter10.R:52-175; chapter10.txt:188-300 | `sp.panel`, `sp.regress` on differences | `reg`, `xtreg, fe`, `reg d.mdr l.d.mdr …` | ⛔ `debtratio` missing |
| ex10_4_ah1 / _ah2 / _ab1 / _ab2 | Anderson–Hsiao IV (two instruments), Arellano–Bond one- and two-step | chapter10.R:179-237; chapter10.txt:309-475 | `sp.ivreg`, `sp.xtabond` | `ivreg`, `xtabond` | ⛔ `debtratio` missing |

Effort S (the ⛔ parts are markdown only).

## Book-specific pitfalls

- **Editions.** The book is the 5th edition; the open data are the 2nd.
  Check every data set against one coefficient in Negash's `##` output
  before trusting it, and record the outcome in the script header.
- **Variable case.** 2nd-edition `males` uses upper-case names (as Negash's
  code does); other files are lower case.
- **Negash's Stata logs are Stata 16.1**: `ivreg` there is the old command
  (use `ivregress 2sls`, same numbers); `xtabond` defaults are one-step,
  non-robust.
- **R vs Stata defaults.** `polr` signs: η = Xβ − ζ in both; quasi-Poisson
  vs robust SEs (above); `ur.df` reports τ from its test regression — the
  same as `dfuller, regress`, but `type="trend"` = Stata `trend`,
  `type="drift"` = default constant.
- **rugarch** uses a different presample variance (sample mean of squared
  residuals) — `sp.garch(presample="stata")` matches Stata, not rugarch.
  Compare StatsPAI with Stata only.
- **Johansen** trend cases: urca `ecdet="const"` ↔ Stata `trend(rconstant)`.

## StatsPAI gaps found while planning

- `sp.arima` exists, but there is no partial ACF function at top level
  (`sp.pacf` is absent; `sp.acf` exists) — needed for Figure 8.9.

## Suggested order

1. ch10 (S; `males` matches exactly).
2. ch07 (M; benefits/wtp/patents first verified, then the tobacco tables,
   which match).
3. ch09 (M), ch06 (S).
4. ch08 (L; substitutes only, GARCH options).
