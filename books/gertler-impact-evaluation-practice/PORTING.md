# Porting plan: Gertler et al., *Impact Evaluation in Practice* (2nd ed.)

Status: **done** (2026-12-08). 7 scripts (ch03–ch08, ch15), 60 results compared with Stata 18:
60 ✅ · 0 ⚠️ · 0 ❌ · 0 🎲 (the bootstrap SE uses the same 50 NumPy resamples on both sides, so it
is compared exactly). Deviations from this plan: the IV reference is `ivregress 2sls, small` (the
old `ivreg`'s N − K); the matching reference fits the probit to convergence and passes the score to
`psmatch2, pscore()` (the do-file's default-tolerance probit gives −9.969 instead of −9.955);
balance is compared through `result.pstest()` after dropping the household without baseline
covariates; R's `MatchIt` greedy rule is written in Mata; the IV with CR2 errors is checked against
R only (not counted); `sampsi` / cluster sizes are solved with SciPy's `brentq` on
`sp.power_rct` / `sp.power_cluster_rct`; `iclassr` / `sampclus` are replaced by `loneway` /
`power twomeans, cluster`; no randomization inference (not in the book's code). See the book
README and `StatsPAI-problems/StatsPAI问题汇总-gertler-impact-evaluation-practice-done.md`.

The port covers the Health Insurance Subsidy Program (HISP) case that runs
through Part 2 of the book: before–after and enrolled/non-enrolled comparisons, randomized
assignment, IV with randomized promotion, RDD, DiD, matching, and the power calculations of
chapter 15. All examples use one simulated data set, so the whole book is a single, small port.

## Scope

- Book's code: two independent versions of the same examples in `original/`:
  - `stata/3. IEP Technical Companion Do File.do` (285 lines): the World Bank's official do-file
    (Examples 1–16 of the book's technical companion). **This is the reference** where it covers
    an example.
  - `r/01_intro.R` … `r/08_design-and-sampling.R` (481 lines): Beiser-McGrath's R walk-through,
    which also reproduces the book's tables that the do-file skips (before–after, enrolled vs
    non-enrolled, balance tables, cubic and windowed RDD, matched DiD by `MatchIt`). His file
    numbers are **one less** than the book's chapter numbers (his "Chapter 3 Randomised
    Assignment" is book chapter 4).
- Data module: `iep_data.py` — `read("evaluation")` (19,827 household-rounds × 22 columns: 9,913
  baseline rows and 9,914 follow-up rows, i.e. one household has no baseline row; `hospital` is
  missing for the 8,570 rows with `eligible == 0`), `read("variable_desc")`.
- Planned scripts (book chapter numbers): ch03, ch04, ch05, ch06, ch07, ch08, ch15 — 7 scripts,
  about 55 examples, about 47 checkable against Stata, 2 🎲 (bootstrap), the rest
  descriptive/plots.
- Out of scope: chapters without HISP computations (1–2, 9–14, 16–17); the figures (kernel
  densities, scatter plots, `rdplotdensity`) — compute the numbers behind them only when Stata
  has a matching command.

Covariates used everywhere, in this order (keep it in Python and Stata):
`age_hh age_sp educ_hh educ_sp female_hh indigenous hhsize dirtfloor bathroom land
hospital_distance` (11 controls). Cluster variable: `locality_identifier`.

## Standard errors: R vs Stata

- The do-file uses `regress ..., cl(locality_identifier)` (CR1) → `sp.regress(..., cluster=
  "locality_identifier")`.
- The R code uses `estimatr::lm_robust`, whose defaults are **CR2** with `clusters=` and **HC2**
  without. Where the do-file covers the example, follow the do-file (CR1) and say in a markdown
  cell that the R version prints CR2 SEs. For tables only in the R code, match R:
  `sp.regress(..., cluster=..., vce="cr2")` against Stata `regress ..., vce(hc2
  locality_identifier)` (Stata 17+; check `help regress` for the `dfadjust` option and which
  one matches estimatr's CR2), and `robust="hc2"` against `vce(hc2)`.
- `iv_robust` (R) with clusters is also CR2; the do-file's `ivreg` is unclustered and
  non-robust. Compare each to its own Stata counterpart, not to each other.

## Chapter plan

### ch03_counterfactuals.py — Causal inference and counterfactuals (book tables 3.1–3.2)

Original: `r/02_causal-inference-and-counterfactuals.R` (37 lines; no do-file code).
Data: `read("evaluation")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_a | before–after among enrolled in treatment villages: `health_expenditures ~ round`, CR2 | 02_...R:2-4 | `sp.regress("health_expenditures ~ round", d_te, cluster="locality_identifier", vce="cr2")` | `regress health_expenditures round if treatment_locality==1 & enrolled==1, vce(hc2 locality_identifier)` | ✅ |
| ex3_1_b | same + 11 controls | 6-10 | idem | idem | ✅ |
| ex3_2_a | enrolled vs not, follow-up, treatment villages | 21-23 | idem with `~ enrolled` | idem | ✅ |
| ex3_2_b | same + controls | 25-29 | idem | idem | ✅ |

4 results. Effort S.

### ch04_randomized_assignment.py — Randomized assignment (tables 4.1–4.3; do-file Examples 1–4)

Original: `stata/...do`:33-47, `r/03_randomised-assignment.R` (41 lines). Data: `eligible == 1`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_bal_<var> (11) | baseline balance: each control on `treatment_locality`, round 0 (R: HC2, no clusters) | 03_...R:2-12 | `sp.regress(f"{v} ~ treatment_locality", d0, robust="hc2")` | `regress v treatment_locality if round==0, vce(hc2)` | ✅ (11 results) |
| ex4_2_base | health expenditure on treatment, baseline (do-file Example 2) | do:41; R:15-17 | `sp.regress(..., cluster="locality_identifier")` | `regress health_expenditures treatment_locality if round==0, cl(locality_identifier)` | ✅ |
| ex4_2_follow | same at follow-up (Example 1) | do:38; R:18-20 | idem | idem | ✅ |
| ex4_3_age | balance of `age_hh` at baseline, clustered (Example 3) | do:44 | idem | idem | ✅ |
| ex4_4_nocov, ex4_4_cov | follow-up impact without / with controls (Example 4) | do:38,47; R:28-36 | idem | idem | ✅ |
| ex4_5_ri (optional) | randomization inference for Example 1 with village-level assignment | — (not in the book) | `sp.ri_test(d1, "health_expenditures", "treatment_locality", cluster="locality_identifier", n_perms=..., seed=...)` | `ritest treatment_locality _b[treatment_locality], cluster(locality_identifier) reps(...) seed(...): regress ...` (installed) | 🎲 |

About 17 results. Effort S.

### ch05_instrumental_variables.py — IV: ITT, LATE and randomized promotion (tables 5.1–5.3; Examples 5–7)

Original: `stata/...do`:54-86, `r/04_instrumental-variables.R` (53 lines). Data: all households
(the do-file drops `eligible`; the promotion section also drops `treatment_locality` and
`enrolled`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_itt | ITT: `health_expenditures ~ treatment_locality`, follow-up, CR1 (Example 5) | do:60 | `sp.regress(..., cluster=...)` | `regress ..., cl(locality_identifier)` | ✅ |
| ex5_2_late | LATE: 2SLS `enrolled` instrumented by `treatment_locality`, follow-up (Example 6) | do:64,67 | `sp.ivreg("health_expenditures ~ (enrolled ~ treatment_locality)", d1)` | `ivregress 2sls health_expenditures (enrolled = treatment_locality) if round==1` | ✅ |
| ex5_2_first | first stage of ex5_2 | do:64 (`first`) | first-stage regression (`sp.regress("enrolled ~ treatment_locality", d1)`) | `regress enrolled treatment_locality if round==1` | ✅ |
| ex5_3_enroll | promotion → enrollment rate, CR2 | R:2-4 | `sp.regress("enrolled_rp ~ promotion_locality", d1, cluster=..., vce="cr2")` | `regress ..., vce(hc2 locality_identifier)` | ✅ |
| ex5_3_base, ex5_3_follow | promotion → expenditure at baseline / follow-up, CR2 | R:13-26 | idem | idem | ✅ |
| ex5_4_iv | 2SLS randomized promotion, no controls (Example 7) | do:80,86 | `sp.ivreg("health_expenditures ~ (enrolled_rp ~ promotion_locality)", d1)` | `ivregress 2sls ... (enrolled_rp = promotion_locality) if round==1` | ✅ |
| ex5_4_iv_cov | same + 11 controls | do:83 | idem + controls | idem | ✅ |
| ex5_5_iv_cr2, ex5_5_iv_cov_cr2 | R's `iv_robust` with clusters (CR2) | R:35-48 | `sp.ivreg(..., cluster=..., vce="cr2")` if supported — check `help(sp.ivreg)`; else gap | `ivregress 2sls ..., vce(cluster ...)` is CR1; Stata has no CR2 for `ivregress` | ⛔ (no Stata CR2 for IV) → document; compare the point estimates only |

About 11 results. Effort S.

### ch06_regression_discontinuity.py — RDD (table 6.1; Example 12)

Original: `stata/...do`:126-142, `r/05_regression-discontinuity-designs.R` (75 lines). Data:
`treatment_locality == 1`, cut-off `poverty_index = 58`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1 | do-file Example 12: `health_expenditures ~ poverty_index_left + poverty_index_right + eligible`, follow-up, non-robust | do:133-138 | `sp.regress(...)` with the two spline terms built as in the do-file | `regress health_expenditures poverty_index_left poverty_index_right eligible if round==1` | ✅ |
| ex6_2_lin | R: `poverty_index_c0 * enrolled` + 11 controls, HC2 | R:37-44 | `sp.regress("health_expenditures ~ poverty_index_c0 * enrolled + ...", d, robust="hc2")` — write out the interaction column explicitly so term order matches Stata | `regress health_expenditures c.poverty_index_c0##i.enrolled ... if round==1, vce(hc2)` | ✅ |
| ex6_2_cubic | cubic in the running variable, interacted with `enrolled` | R:53-59 | idem with squared and cubed terms | `c.pc##c.pc##c.pc##i.enrolled` (or explicit columns) | ✅ |
| ex6_2_window | linear, window `abs(poverty_index_c0) <= 5` | R:62-67 | idem on the subset | idem `if abs(...)<=5` | ✅ |
| ex6_3_density | McCrary/CJM density test at 58 | R:13-15 | `sp.rddensity(d_t, "poverty_index", c=58)` | `rddensity poverty_index, c(58)` (installed) | ✅ (test statistic and p-value) |
| ex6_4_rdrobust (optional) | modern local-linear RD estimate | — | `sp.rdrobust(d_t1, "health_expenditures", "poverty_index", c=58, fuzzy="enrolled")` | `rdrobust health_expenditures poverty_index, c(58) fuzzy(enrolled)` (installed) | ✅ |

About 6 results. Effort S.

Note: in the treatment villages enrollment follows eligibility almost exactly; check whether
`enrolled` and `eligible` coincide in the follow-up treatment sample (the do-file uses
`eligible`, the R code `enrolled`). If they differ, the two tables are different estimates — keep
both ids.

### ch07_difference_in_differences.py — DiD (tables 7.1–7.3; Examples 8–11)

Original: `stata/...do`:93-119, `r/06_difference-in-differences.R` (20 lines). Data:
`treatment_locality == 1`, both rounds.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1 | `health_expenditures ~ eligible_round + round + eligible`, CR1 (Example 8) | do:98-99 | `sp.regress(..., cluster=...)` | `regress ..., cl(locality_identifier)` | ✅ |
| ex7_2 | same + 11 controls (Example 9) | do:102 | idem | idem | ✅ |
| ex7_3_fe | household FE: `health_expenditures ~ xtenrolled + round`, clustered by locality (Example 10) | do:105-109 | `sp.panel(d, "health_expenditures ~ xtenrolled + round", entity="household_identifier", time="round", method="fe", cluster="locality_identifier")` — check the `cluster` keyword of `sp.panel` | `xtreg ..., fe vce(cluster locality_identifier)` | ✅ |
| ex7_4_fd | first-difference regression `dy ~ dp`, CR1 (Example 11) | do:112-119 | reshape wide in pandas → `sp.regress("dy ~ dp", ...)` | `reshape wide` → `regress dy dp if treatment_locality==1, cl(...)` | ✅ |
| ex7_5_r, ex7_5_r_cov | R version: `round * enrolled` (± controls), CR2 | R:2-11 | `sp.regress(..., vce="cr2")` | `regress c.round##i.enrolled ..., vce(hc2 locality_identifier)` | ✅ |

6 results. Effort S.

### ch08_matching.py — Matching (tables 8.1–8.3; Example 13 and matched DiD)

Original: `stata/...do`:150-208, `r/07_matching.R` (114 lines). Data: wide form (one row per
household): the do-file reshapes `health_expenditures age_hh age_sp educ_hh educ_sp hospital` by
round and keeps the baseline covariates; the R code reshapes all covariates and **drops the
household with missing baseline expenditure** (R:13) — the do-file does not. Decide per example
which sample you reproduce and write it down.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_1_ps | probit of `enrolled` on 11 baseline controls (Example 13) | do:163 | `sp.probit("enrolled ~ ...", d_w)` | `probit enrolled ...` | ✅ |
| ex8_1_ps_limited | R limited-set probit (`age_hh_0 + educ_hh_0`) | R:18-20 | `sp.probit` | `probit enrolled age_hh educ_hh` | ✅ |
| ex8_2_att | `psmatch2` 1-NN on the probit score after a seeded random sort; ATT | do:175-179 | `sp.psmatch2(d_w, treat="enrolled", covariates=controls, outcome="health_expenditures1", ps_model="probit")` (Stata `psmatch2` fits a probit unless `logit` is given; `sp.psmatch2` defaults to logit) | `set seed 100; gen u = runiform(); sort u; psmatch2 enrolled controls, out(health_expenditures1)` | ✅ only if there are no ties in the score (else the sort order decides; export the Stata sort order `u` to CSV, or draw `u` in Python and let Stata read it) |
| ex8_2_att_boot | bootstrap SE of the ATT (seed 100) | do:184-185 | `sp.bootstrap(...)` | `bootstrap r(att): psmatch2 ...` | 🎲 |
| ex8_2_att_reg | `regress health_expenditures1 enrolled [fweight=_weight]` | do:187 | `sp.regress` on rows repeated `_weight` times (no fweight option; gap 2) | idem | ✅ |
| ex8_3_mdd | matched DiD by hand and by `regress diff enrolled [fweight=_weight]` | do:194-208 | pandas + `sp.regress` | idem | ✅ (coefficient); note the do-file stops at `xxxx;` on line 190 — lines 192-208 never run as shipped |
| ex8_4_r, ex8_4_ur | R `MatchIt` 1:1 NN (no replacement, probit distance), then weighted CR2 regression on the matched data | R:18-25, 69-78 | `sp.match(d_w, y="health_expenditures_1", treat="enrolled", covariates=..., method="nearest", replace=False, ...)` with probit distance — check that `sp.match` mirrors MatchIt's greedy order (`m_order`) | `psmatch2 ..., noreplacement` (order-dependent; MatchIt's default order is "largest" score first) | ⚠️ order-dependent; Stata reference only if the matched sets coincide |
| ex8_5_r, ex8_5_ur | DiD on the long data restricted to the matched households, weighted, CR2 | R:88-105 | `sp.regress(..., weights="weights", cluster=..., vce="cr2")` | `regress ... [aw=weights], vce(hc2 locality_identifier)` | ✅ given the same matched set |
| ex8_6_bal | balance before/after matching (`summary(psm_ur)`) | R:59-66 | `sp.bal_tab(...)` / `sp.balance_table` | `pstest` after `psmatch2` (installed) | ⚠️ different definitions (MatchIt vs pstest); report, don't force |

About 12 results, 1 🎲. Effort M (matching order and ties).

### ch15_sample_size.py — Choosing a sample: power calculations (chapter 15 tables; Examples 14–16)

Original: `stata/...do`:212-279, `r/08_design-and-sampling.R` (116 lines). Data: `eligible ==
1`, follow-up, treatment villages for the mean and SD.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex15_1_mean, ex15_1_sd | mean and SD of health expenditures (and of `hospital`) | do:221-223; R:3-8 | pandas | `summarize`; `psc` `r(mean)`, `r(sd)` | ✅ |
| ex15_2_n_<mde>_<power> | sample size per arm for MDE $1, $2, $3 at power 0.8 and 0.9 (two-sample t) | do:229-233 (`sampsi`); R:11-17 (`pwr.t.test`) | `sp.power_ttest(delta=mde, sd=sd, power=0.8)` — check which of `n` / per-group it returns and whether it is the normal (`sampsi`) or t (`pwr.t.test`) formula | `power twomeans m1 m2, sd(sd) power(0.8)` (built-in; replaces `sampsi`) | ✅ for the formula Stata uses; the R numbers (t-based, `ceiling`) differ by one or two — say so |
| ex15_3_n_hosp_<mde> | same for the hospitalization rate | R:42-48 | `sp.power_ttest` (R treats the rate as a mean) | `power twomeans` with the SD of `hospital` | ✅ |
| ex15_4_icc | intra-cluster correlation of expenditures by locality | do:252 (`iclassr`, sg65); R:63-70 (`fishmethods::clus.rho`, type 3) | `sp.loneway(d, "health_expenditures", by="locality_identifier")` (ANOVA ICC) | `loneway health_expenditures locality_identifier` (built-in; same ANOVA estimator as `iclassr`) | ✅ |
| ex15_5_clus_<mde> | clustered sample size with 100 clusters (`sampclus`) and the R `crtpwr.2mean` table | do:256-257, 278-279; R:74-116 | `sp.power_cluster_rct(...)` — check its parameterisation (clusters per arm vs total, design effect) | `power twomeans ..., cluster k1(50) rho(icc)` (built-in) | ✅ if the formula matches; `sampclus` (sxd4) is a design-effect inflation |

About 16 results. Effort S–M (mostly reading the power formulas carefully).

## Book-specific pitfalls

- The do-file contains a stray line `xxxx;` (line 190) that stops a batch run before the matched
  DiD; the Stata reference must leave it out and say so.
- `psmatch2` matches in data order: the do-file sorts by a seeded `runiform()` first. Ties in the
  probit score make the ATT depend on that order. Generate the random order in Python (fixed
  seed), save it to the cache as CSV, and let Stata sort by it — then both sides use the same
  order.
- `[fweight=_weight]` regressions: check how StatsPAI takes frequency weights before claiming
  parity of SEs.
- `ivreg ..., first` in the do-file prints the first stage; export it separately.
- The do-file's `ssc install` / `net install` lines must not run in the reference do-file
  (`psmatch2`, `rddensity`, `rdrobust`, `ritest` are installed; `sampsi`, `sampclus`, `iclassr`
  are replaced by the built-in `power` and `loneway`).
- `hospital` is missing for ineligible households: `dropna` only where the original does.

## StatsPAI gaps found while planning

1. CR2 for IV (`estimatr::iv_robust` with clusters): check `sp.ivreg(..., vce="cr2")`; if it is
   refused, it is a gap (Stata has none either, so it is not a parity item).
2. Frequency weights (`[fweight=...]`): `sp.regress` has only analytic weights (`weights=` is
   aweight; no fweight option in `regression/ols.py` of 1.47.0). Exact workaround: repeat each
   row `_weight` times (`d.loc[d.index.repeat(d["_weight"])]`) and fit unweighted — that is what
   `fweight` means. Report the missing option as a gap.

## Suggested order

1. ch04 (S): data handling, clustered OLS, balance table.
2. ch07, ch03 (S): OLS/FE.
3. ch05, ch06 (S): IV, RDD, density test.
4. ch15 (S–M): power formulas.
5. ch08 (M): matching last (ordering, ties, fweights).
