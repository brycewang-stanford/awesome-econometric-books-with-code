# Porting plan: Cameron, *Analysis of Economics Data: An Introduction to Econometrics* (2022)

Status: **done** (2026-12-08): 16 chapter scripts (Chapters 1–17; Chapter 1 sits in `ch02`), 361
results: 358 ✅, 1 ⚠️ (a constant that is zero up to rounding), 0 ❌, 2 🎲 (MCMC posterior means)
against Stata 18 — see `README.md` and `parity/PARITY.md`. Deviations from the plan below: Chapter
13 has no do-file, so `stata/ch13.do` was written from the metricsai notebook; `lowess`, the
figures and the exercises are not covered. The original plan text follows.

(original) Status: not started. An introductory econometrics text: univariate and bivariate summaries, the
sample mean and its inference, bivariate and multiple regression, logs, indicators,
transformations, model checking, and a first look at panel data, time series and causation.
Every estimate is OLS (with default, heteroskedasticity-robust, cluster-robust or Newey–West
standard errors), a t test, or a simple logit, so nearly all of it is checkable against Stata.

## Scope

- Book's code: `original/stata/aed_ch01.do` … `aed_ch17.do` (no `aed_ch13.do`), R programs,
  gretl scripts, and the metricsai Python notebooks `ch00`–`ch17`. **The Stata do-files are the
  reference**: copy each block into `stata/chNN.do`, replace the `use AED_X.DTA` lines with the
  repository's data path, and add `pex`/`psc` after each estimate. Chapter 13 has no do-file: its
  reference do-file must be written from the metricsai notebook
  `ch13_Case_Studies_for_Multiple_Regression.ipynb` (read it as data; do not run it).
- Data module: `aed_data.py` — 57 data sets (`read("house")`, …). The do-files spell the files in
  upper case (`AED_HOUSE.DTA`); the cache keeps the published names, so the Stata side should
  `use` through the path that `aed_data.path(name)` returns.
- Planned scripts: 16 (`ch02`–`ch17`; Chapter 1 has only `summarize` on `house` and joins
  `ch02`), about 230 examples (regressions, tests, t tests, summaries), about 220 ✅, about 5 🎲
  or ✅ via Python draws (Chapters 3, 6, 16 simulations), about 5 ⛔ (graphs and kernel density
  plots without values).
- Out of scope: the graphs (`twoway`, `histogram`, `graph bar`), and the R/gretl duplicates.

## Chapter plan

Chapter numbers follow the do-files. Line numbers are those of `original/stata/aed_chNN.do`.

| Script | Do-file | Data | Examples (StatsPAI ↔ Stata) | Parity |
|---|---|---|---|---|
| `ch02_univariate_summary.py` (+ Ch. 1) | aed_ch01.do:36–37, aed_ch02.do:54–171 | `house`, `earnings`, `realgdppc`, `healthcategories`, `fishing`, `monthlyhomesales` | `summarize`, `summarize, detail` ↔ `sp.sumstats(d, vars, stats=[...], percentile_method=...)`; `tabulate earningsrange`, `tabulate mode` ↔ `sp.tab(d, "mode")`; `kdensity earnings, bwidth(5000)` ↔ `sp.kdensity(d, "earnings", kernel="epanechnikov", bandwidth=5000, grid=...)` | ✅ (kdensity: compare the density at a fixed grid, `kdensity ..., at() gen()`; the default bandwidth is ⛔ unless `sp.kdensity` uses Stata's rule) |
| `ch03_sample_mean.py` | aed_ch03.do:53–127 | `cointossmeans`, `censusagemeans`, simulated coin tosses | `summarize xbar`; the simulated draws | ✅ on the saved data; the simulation is drawn in Python → CSV → ✅ |
| `ch04_inference_mean.py` | aed_ch04.do:48–223 | `earnings`, `gasprice`, `earningsmale`, `realgdppc` | `mean earnings [, level(90/99)]` ↔ `sp.ci(d, ["earnings"], stat="means", alpha=...)`; `ttest earnings = 40000` ↔ `sp.ttest(d, "earnings", mu=40000)`; `ttest price = 3.81`, `ttest growth = 2.0` | ✅ (export t, p, CI bounds with `psc`) |
| `ch05_bivariate_summary.py` | aed_ch05.do:47–154 | `house`, generated data | `tabulate pricerange sizerange, row/expected` ↔ `sp.tab(..., normalize=...)`; `correlate price size, covariance`; `regress price size` ↔ `sp.regress("price ~ size", data=d)`; reverse regression `size ~ price` | ✅ |
| `ch06_least_squares.py` | aed_ch06.do:46–134 | `generateddata`, `generatedregressions`, `censusregressions` | `regress y x`, `y1 ~ x1` … `y3 ~ x3` | ✅ (the "generated" data are stored; no new draws) |
| `ch07_inference_bivariate.py` | aed_ch07.do:44–95 | `house` | `regress price size`; `test size = 90` ↔ `sp.test(r, "size = 90")`; `vce(robust)` ↔ `robust="hc1"` | ✅ |
| `ch08_case_studies_bivariate.py` | aed_ch08.do:37–… | `health2009`, `capm`, `gdpunemploy` | `lifeexp ~ hlthpc` default/robust, `if code!="USA"`; `hlthpc ~ gdppc` excluding USA and LUX; `lnhlthpc ~ lngdppc` with `test lngdppc = 1`; CAPM `rko_rf ~ rm_rf` with `test rm_rf = 1`; `newey ..., lag(13)` (capm) and `lag(5)` (gdpunemploy) ↔ `sp.regress(..., hac_lags=13)` | ✅ (Newey–West: see pitfalls) |
| `ch09_logs.py` | aed_ch09.do:58–110 | `earnings`, `sp500index` | level-level, log-level, log-log, level-log earnings regressions; `lnsp500 ~ year` | ✅ |
| `ch10_multiple_summary.py` | aed_ch10.do:44–106 | `house` | `correlate` matrix; `price ~ size bedrooms bathroom lotsize age monthsold`; Frisch–Waugh–Lovell partialling (`res_size`); `estat ic` ↔ `sp.estat(r, "ic")` | ✅ |
| `ch11_inference_multiple.py` | aed_ch11.do:42–125 | `house` | `test size = 50`; joint F tests `test bedrooms bathroom lotsize age monthsold` ↔ `sp.test(r, [...])`; restricted vs unrestricted F by hand | ✅ |
| `ch12_further_topics.py` | aed_ch12.do:46–134 | `house`, `realgdppc` | robust multiple regression; `corrgram growth, lag(10)` ↔ `sp.corrgram(d, "growth", lags=10)`; `newey growth, lag(0)` and `lag(5)` ↔ `sp.regress("growth ~ 1", hac_lags=...)`; `lincom _cons + size*2000` (+ all regressors) ↔ `sp.lincom(r, ...)`, default and robust | ✅ |
| `ch13_case_studies_multiple.py` | none (metricsai notebook) | `api99`, `cobbdouglas`, `phillips`, `autosmpg`, `healthinsexp`, `healthaccess`, `incumbency`, `institutions` | school scores `api99` OLS HC1; Cobb–Douglas with HAC and the test α+β=1; Phillips curve before/after 1970 and omitted-variable bias; `autosmpg` clustered by `mfr`; RAND health-insurance RCT clustered by family; DiD on `healthaccess` clustered by `idcommunity`; incumbency RD `vote ~ win + margin` (HC1); institutions IV `logpgp95 ~ (avexpr = logem4)` ↔ `sp.ivreg(...)` vs `ivregress 2sls` | ✅ — the do-file is new work: write it from the notebook's statsmodels calls (`cov_type="HC1"`, `"HAC"` with `maxlags`, `"cluster"`); state each translation in the do-file |
| `ch14_indicators.py` | aed_ch14.do:41–139 | `earnings_complete` | `earnings ~ gender` robust; `ttest earnings, by(gender) [unequal]` ↔ `sp.ttest(d, "earnings", by="gender", unequal=True)`; interactions with `test gender genderbyeduc …`; subsamples `if gender==1/0`; sector dummies with and without constant; `test (dself=dprivate) (dself=dgovt)` | ✅ |
| `ch15_transformed.py` | aed_ch15.do:44–193 | `earnings_complete` | quadratic in age; `margins, dydx(*)`, `atmean`, `at(age=25)` ↔ `sp.margins(r, d, method="ame"|"mem", at={"age": 25})` (use `c.age##c.age` in the formula as `age + I(age**2)` and check `sp.margins` differentiates through `I()`); interaction `agebyeduc` and `lincom _b[education] + meanage*_b[agebyeduc]`; log models and the retransformation (`predict`, smearing by `exp(s²/2)`) | ✅ (margins: if StatsPAI does not see the quadratic, ⚠️ and report in `StatsPAI-problems/`) |
| `ch16_checking_model.py` | aed_ch16.do:43–186 | `earnings_complete`, simulated AR data, `democracy` | collinearity (`agebyeduc ~ age education`); simulated `y1`/`y2`/`y3` with `corrgram` and `newey ..., lag(10)`, `reg y2 l.y2 x` ↔ lag by hand; democracy regressions, residual and leverage diagnostics (`predict ..., rstudent leverage cooksd dfbeta`) ↔ `sp.influence_measures(r)`; collinear `growth` dropped | ✅ (draw the AR data in Python → CSV; Stata reads them) |
| `ch17_panel_ts_causation.py` | aed_ch17.do:53–189 | `nba`, `earnings_complete`, `interestrates` | `xtsum` ↔ `sp.xtsum(d, variables, id="teamid")`; pooled OLS default/robust/`vce(cluster teamid)`; `xtreg re` and `fe` (and `vce(robust)`) ↔ `sp.panel(d, formula, entity="teamid", time="season", method="re"|"fe", ...)`; `logit dbigearn age education, vce(robust)` + `margins, dydx(*)` ↔ `sp.logit(..., robust="robust")`, `sp.margins(r, d)`; linear probability model; `gs10 ~ gs1 + time` with `corrgram` and `newey ..., lag(24)`, `estat bgodfrey, lags(12)` ↔ `sp.estat(r, "bgodfrey", lags=12)` | ✅ (RE: compare θ and σ_u, σ_e too) |

## Book-specific pitfalls

- **Newey–West.** Stata's `newey` scales by n/(n−k) and uses Bartlett weights with exactly
  `lag(L)`; `newey ..., lag(0)` equals `regress, vce(robust)`. Check that `sp.regress(...,
  hac_lags=L)` applies the same small-sample factor; if not, document in `PARITY_NOTES` and file
  a report.
- **`regress` with no regressor** (`regress growth`, `regress price`) is the sample mean with its
  standard error: use `sp.regress("growth ~ 1", data=d)`.
- **Time-series operators.** `l.y3`, `newey` and `estat bgodfrey` need `tsset`; the do-files set
  it from the data's time variable. Build the lags in pandas on the sorted series; the first
  observation drops on both sides.
- **Variables built in the do-files.** Earnings ranges, logs, `genderbyeduc`, `agesq`, `meanage`
  and the sector dummies are generated in the do-files; copy those lines exactly (including
  Stata's integer cut points in `recode` / `egen cut`).
- **Chapter 13.** The notebook's results are the book's numbers; the Stata do-file written for it
  must say it was written for the port, and each translated covariance choice
  (statsmodels `HAC` with `maxlags` ↔ `newey, lag()`; statsmodels `cluster` ↔ `vce(cluster)`)
  must be stated, because statsmodels' cluster correction differs from Stata's by default.
- **Simulations (Chapters 3, 6, 16).** The do-files draw with Stata's `set seed`; repository rule:
  draw in Python with a fixed seed, save CSV, read in Stata.

## StatsPAI gaps found while planning

None certain. To check while porting: `sp.regress(hac_lags=)` small-sample factor against
`newey`; `sp.margins` with quadratic terms written as `I(age**2)` (Stata's `c.age##c.age`);
`sp.kdensity` default bandwidth vs Stata's.

## Suggested order

1. `ch05`, `ch07`, `ch10`, `ch11` (S each): plain OLS and tests on `house`.
2. `ch02`, `ch04`, `ch06`, `ch08`, `ch09`, `ch12`, `ch14` (S–M).
3. `ch15`, `ch16`, `ch17` (M): margins, simulated AR data, panel and time series.
4. `ch03` (S) and `ch13` (M: new reference do-file).

Overall effort: M (many scripts, each simple).
