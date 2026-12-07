# Porting plan: Kohler, Kreuter and Haensch, *Data Analysis Using Stata* (4th ed.)

Status: **done** (2026-12-08): 11 chapter scripts (Chapters 1–5, 7–12), 156 results, all ✅
against Stata 18 — see `README.md` and `parity/PARITY.md`. Deviations from the plan below: the ids
are `secN_...` by chapter; Chapters 1, 2, 4, 5 and 11 were ported too (each with Stata parity),
and the `an*.do` regressions sit in `ch01`/`ch02` as well as `ch09`; the plan's ch03 examples
from `an1cmdkkh.do` are in `ch01_first_time.py`. The original plan text follows.

(original) Status: not started. An introduction to Stata and to applied data analysis (data management,
graphs, descriptive statistics, inference, linear and logistic regression, reading data,
programming). The port covers the chapters that compute numbers (descriptive statistics,
inference, regression, logistic regression) with StatsPAI and pandas, checked against Stata 18;
data management and graphics chapters get a pandas/matplotlib version without parity, or are
left out.

## Scope

- Book's code: 57 files in `original/daus4/` — the creation do-files of the example data
  (`cr*.do`), a handful of analysis do-files (`an1kkh.do`, `an2kkh.do`, `an2_0kkh.do`,
  `an1cmdkkh.do`, `anbeta.do`, `anincome.do`, `ansamples.do`, `ml_step1.do`, `ml_step2.do`), graph
  do-files (`gr*.do`), the `denscomp` and `p2` ado-files, a Python web-scraping script and two
  dictionary files. **Most of the book's examples are typed in the text, not in these files.**
  The porting agent needs the book (4th ed.) to list the examples of Chapters 7–10.
- Data module: `daus_data.py` — 20 main data sets (`data1` 4,875 × 63 is the SOEP 2020 extract
  used throughout), 112 GSOEP files (`kkhsoep/`), 13 raw input files. `popst1.xls` and
  `popst1.sav` are read with `path()` only (xlrd is now in requirements; `.sav` needs pyreadstat).
- Planned scripts: 6 (Chapters 3, 7, 8, 9, 10, 12), about 80 examples, about 70 checkable
  (summary statistics, tables, tests, regressions, marginal effects).
- Out of scope: Chapter 1–2 (Stata interface, do-files), Chapter 5 (creating variables — port
  only if the user wants pandas equivalents; no estimates), Chapter 6 (graphs), Chapter 11
  (reading/writing data, `infile`, dictionaries — pandas I/O, no parity), Chapter 13 (resources).
  `crdata1.do` cannot be run: it reads the restricted SOEP raw files (`soepuse` from
  `~/boxup/...`); `data1.dta` is the published result and is what both sides read.

## Chapter plan

Chapter numbers follow the 4th edition's usual layout: 1 the first time, 2 working with
do-files, 3 the grammar of Stata, 4 general comments on statistical commands, 5 creating and
changing variables, 6 graphs, 7 describing and comparing distributions, 8 statistical inference,
9 linear regression, 10 regression models for categorical dependent variables, 11 reading and
writing data, 12 do-files for advanced users and user-written programs, 13 around Stata.
**Verify against the 4th edition's contents.**

### ch03_grammar.py — commands, `if`, `by`, weights on `data1`

Original: `an1cmdkkh.do` (lines 6–39). Data: `read("data1")`.

| Example id | What | Original | StatsPAI / pandas | Stata | Parity |
|---|---|---|---|---|---|
| ex3_summ | `summarize income` (N, mean, sd, min, max) | an1cmdkkh.do:15 | `sp.sumstats(d, ["income"])` or pandas | `summarize income` → `psc` r(N) r(mean) r(sd) | ✅ |
| ex3_summ_by | `summarize income if sex==1/2` | an1cmdkkh.do:17–18 | pandas groupby | as in file | ✅ |
| ex3_detail | `summarize income, detail` (percentiles, skewness, kurtosis) | an1cmdkkh.do:22 | `sp.sumstats(d, ["income"], stats=[...], percentile_method=...)` | as in file | ✅ (Stata percentile definition: check `sp.sumstats` matches `summarize, detail`) |
| ex3_tab | `tabulate emp sex` | an1cmdkkh.do:25 | `sp.tab(d, "emp", "sex")` | `tabulate emp sex` → cell counts | ✅ |
| ex3_reg | `regress income men i.emp3` | an1cmdkkh.do:39 | `sp.regress("income ~ men + C(emp3)", data=d)` | as in file | ✅ |

### ch07_distributions.py — describing and comparing distributions

Original: text of Chapter 7; `granscomb*.do`, `grmeans.do`, `denscomp.ado` (the user program
`denscomp`). Data: `data1`, `who`, `anscombe`.

Typical examples (from the book): frequency tables (`tabulate`, `tab1`), summary statistics by
group (`tabstat ..., by() statistics(...)`), quantiles (`centile`, `_pctile`), box plots, kernel
densities (`kdensity`), Q–Q plots, comparison of distributions (`denscomp`).

| Example id | What | StatsPAI / pandas | Stata | Parity |
|---|---|---|---|---|
| ex7_x_tabstat | means/medians by group | pandas / `sp.sumstats(by=...)` | `tabstat ..., by() s(mean p50 n)` | ✅ |
| ex7_x_centile | percentiles | numpy with Stata's definition | `centile`, `_pctile` | ✅ (state the quantile definition: Stata uses its own interpolation) |
| ex7_x_kdensity | kernel density at chosen points | `sp.kdensity(d, "income", kernel="epanechnikov", bandwidth=..., grid=...)` (StatsPAI's default kernel is Gaussian) | `kdensity income, at(...) gen(...)` | ✅ given the same kernel and bandwidth (Stata's default is Epanechnikov with its own optimal bandwidth: compare the bandwidth too) |
| ex7_x_anscombe | four Anscombe regressions | `sp.regress("y1 ~ x1")` ... | granscomb2.do:20 | ✅ |

### ch08_inference.py — sampling, simulation, tests, survey design

Original: `ansamples.do` (sampling-distribution simulation), `anbeta.do`; text of Chapter 8.
Data: `data1` (has `strata`, `psu`, `dweight`, `xweights`), `analwe`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex8_x_samples | means of repeated samples of `ybirth` | ansamples.do:11–105 | draw the samples in Python → CSV | Stata reads the CSV | ✅ / 🎲 |
| ex8_x_ttest | one- and two-sample t tests (e.g. income by sex) | text | `sp.ttest(d, "income", by="sex")` | `ttest income, by(sex)` (and `unequal`) | ✅ |
| ex8_x_ci | `mean`, `ci means`, `proportion` | text | `sp.ci(d, [...], stat="means")` | `mean`, `ci` | ✅ |
| ex8_x_svy | design-based means with `svyset psu [pw=xweights], strata(strata)` | text | `sp.survey.svydesign(...)`, `sp.survey.svymean(...)`, `sp.survey.svyglm(...)` | `svy: mean ...` | ✅ (check single-PSU strata handling) |
| ex8_x_weights | weighted means `[aw=weight]` | ansamples.do:63 | numpy average | `summarize ... [aw=]` | ✅ |
| ex8_x_chi2 | χ² test of a cross-tab | text | `sp.tab(d, row, col, test=True)` | `tabulate ..., chi2` | ✅ |

### ch09_linear_regression.py

Original: `an1kkh.do`, `an2kkh.do`, `an2_0kkh.do`, `anincome.do`, `anbeta.do`, `ml_step1.do`,
`ml_step2.do`; text of Chapter 9. Data: `data1`, `anscombe`.

| Example id | What | Original | StatsPAI | Stata | Parity |
|---|---|---|---|---|---|
| ex9_1 | `regress income men i.emp3` | an1kkh.do:15 | `sp.regress("income ~ men + C(emp3)")` | as in file | ✅ |
| ex9_2 | `regress income i.emp c.men##c.c_age` | an2kkh.do:40 | `sp.regress("income ~ C(emp) + men * c_age")` (create `c_age` as in an2kkh.do) | as in file | ✅ |
| ex9_3a..c | nested models `income men age`, `+ emp2 emp4 yedu`, `+ menage` on centred age/yedu | anincome.do:12–48 | `sp.regress(...)` ×3; R² as scalars | `reg ... if touse` | ✅ |
| ex9_4_split | R² of every binary split of `income` (the decision-tree step) | ml_step1.do, ml_step2.do | pandas loop | as in file | ✅ (scalar per split) |
| ex9_5_beta | standardized coefficients | anbeta.do; text | `sp.estat(r, "beta")` | `regress ..., beta` | ✅ |
| ex9_6_diag | diagnostics: residual-vs-fitted, leverage, Cook's D, DFBETA | text | `sp.influence_measures(r)`; `sp.estat(r, "hettest")` | `predict ..., cooksd`, `dfbeta`, `estat hettest` | ✅ |
| ex9_7_robust | robust SE | text | `robust="hc1"` | `vce(robust)` | ✅ |
| ex9_8_margins | `margins`, `marginsplot` after interactions | text | `sp.margins(r, d, at=...)` | `margins` | ✅ |
| ex9_mc_beta | dependence of β on skewness (1,000 simulated regressions) | anbeta.do | Python draws | as in file | 🎲 / ✅ if the data are drawn in Python |

### ch10_categorical_outcomes.py — logistic regression (and the rest of Ch. 10)

Original: text of Chapter 10. Data: `data1` (the book's binary outcome, e.g. house ownership from
`renttype`), `titanic` (2,201 × 4: `class adult men survived`).

| Example id | What | StatsPAI | Stata | Parity |
|---|---|---|---|---|
| ex10_x_lpm | linear probability model | `sp.regress` | `regress` | ✅ |
| ex10_x_logit | `logit` with odds ratios | `sp.logit(...)` | `logit`, `logistic` | ✅ |
| ex10_x_margins | AME / predicted probabilities | `sp.margins(r, d, method="ame")` | `margins, dydx(*)` | ✅ |
| ex10_x_gof | Pearson / Hosmer–Lemeshow, classification | `sp.logit_gof(r, groups=10)`, `sp.estat(r, "classification")` | `estat gof`, `estat classification` | ✅ |
| ex10_x_titanic | survival on class, age, sex (with interactions) | `sp.logit("survived ~ C(class) * men + adult")` | as in the book | ✅ |
| ex10_x_lr | LR tests of nested logits | `sp.lrtest(restricted, full)` | `lrtest` | ✅ |
| ex10_x_mlogit, ex10_x_ologit | multinomial and ordered logit (if the 4th ed. covers them) | `sp.mlogit`, `sp.ologit` | `mlogit`, `ologit` | ✅ |

### ch12_programs.py — loops and user programs

Original: `foreachkkh.do`, `p2.ado`, `denscomp.ado`. Only the results of example loops are
comparable (e.g. a loop of regressions); the programming itself has no StatsPAI counterpart.
Port 3–5 results; effort S.

## Book-specific pitfalls

- **Encoding.** Some `.dta` files are latin-1 (pandas warns; `iso8859.dta` exists to show
  this). Read through `daus_data.read`, which keeps Stata's numeric codes (`labels=False`).
- **Missing-value codes.** SOEP extracts use extended missings (`.a`, `.b`); pandas reads all of
  them as NaN. Stata's `if !missing(x)` and pandas' `dropna` then agree.
- **Variables built in the text.** Many examples first `generate` a variable (`men`, `c_age`,
  `emp3`, `owner`, `age = 2020 - ybirth`); copy the exact definitions from the book or the
  `an*.do` files — `anincome.do` centres age and years of education on the estimation sample.
- **Stata 19 syntax.** The do-files say `version 19.5`; Stata here is 18. Use `version 18` in the
  reference do-files; the commands used are all in 18.
- **`esttab`/`eststo`** (from `st0085_1`) are display only: the reference should `pex` each
  model instead.
- **Survey design.** Check how `data1`'s design variables are meant to be used (the text's
  `svyset` line), and singleton PSUs.

## StatsPAI gaps found while planning

None certain. To check while porting: `sp.sumstats` matching `summarize, detail` percentiles and
skewness/kurtosis definitions; `sp.tab` χ² and Cramér's V; `sp.kdensity` default bandwidth vs
Stata's; design-based proportions.

## Suggested order

1. `ch09_linear_regression.py` (M): the analysis do-files give exact commands; all ✅.
2. `ch03_grammar.py` (S).
3. `ch10_categorical_outcomes.py` (M), `ch08_inference.py` (M) — need the book's text.
4. `ch07_distributions.py` (M), `ch12_programs.py` (S).

Overall effort: M. The limiting factor is access to the book's text for Chapters 7, 8 and 10.
