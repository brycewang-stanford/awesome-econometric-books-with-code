# Porting plan: Gerber and Green, *Field Experiments: Design, Analysis, and Interpretation*

Status: **done** (2026-12-08). 11 scripts (ch02–ch11, ch13), 91 compared results: 80 ✅ · 1 ⚠️ ·
0 ❌ · 10 🎲 — see [`parity/PARITY.md`](parity/PARITY.md) and the book [`README.md`](README.md).
Deviations from this plan: the RI p-values over Monte Carlo draws are compared as 🎲 (StatsPAI and
Stata each draw their own) rather than sharing one draw file, except where assignments are
enumerated (Box 3.7, Exercise 10.3); simulated data and fixed assignment sets are drawn once with
NumPy and shared with Stata through `~/.cache/ffe-data/sim`; frequency weights are handled by
repeating rows; Table 7.6 is checked on one simulated data set (its full Monte Carlo is rerun
with 200 draws per setting and printed); chapter 8 adds the exact-probability version with
`sp.network_exposure(design="complete")`; Lee bounds (`leebounds`, SSC) are compared in chapter 7.
StatsPAI problems: [`StatsPAI问题汇总-gerber-green-field-experiments-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-gerber-green-field-experiments-done.md).

The book teaches randomized experiments through randomization inference (RI),
regression with covariates and blocks, noncompliance (ITT, CACE), attrition bounds, spillovers,
heterogeneity and mediation. The port covers the authors' 23 R scripts and 2 do-files from the
ISPS Dataverse (chapters 2–11 and 13).

## Scope

- Book's code: `original/` — 23 R scripts + 2 Stata do-files (2,110 lines), one per box, table
  or figure (file names give the number). Chapter 12 has data but no code. Most R scripts use the
  archived `ri` package (`genperms`, `genprobexact`, `estate`, `genouts`, `gendist`,
  `dispdist`, `resresplot`); its semantics are explained under pitfalls.
- Data module: `ffe_data.py` — ~80 Dataverse files read by **file name** (`read(stem)` picks the
  `.dta` when both `.dta` and `.csv` exist). The R scripts load several files from
  `http://hdl.handle.net/...` URLs; the matching `read()` names are given per chapter below.
- Planned scripts (book chapter numbers): ch02, ch03, ch04, ch05, ch06, ch07, ch08, ch09, ch10,
  ch11, ch13 — **11 scripts, about 80 examples**: about 73 ✅, 3 🎲 (Python-only Monte Carlo), 4 ⛔ (plots
  and R-RNG-only draws).
- Out of scope:
  - Exercise data sets without author code: chapter 3 tables 3.1–3.7, chapter 4 exercises, the
    chapter 8 tables, chapter 12, and the study files (Bhavnani, Camerer, Clingingsmith, Hyde,
    Howell–Peterson, …). The porting agent may add them later as `exNN_<k>_exercise` examples.
  - The two large files, `Gerber_Green_AAAPSS_2005` (940,715 rows) and
    `Gerber_et_al_APSR_2008` (344,084 rows). No author code uses them, and loading them in a
    probe was killed for memory (exit 137): do not read them in a chapter script.
  - Pure plotting code: `resresplot`, histograms and density plots. Keep the numbers behind
    them where they exist.

## Randomization inference: how to make it checkable

Almost every chapter uses RI. To get **exact** parity with Stata:

1. **Enumerate the assignments in Python** when the design is small: `sp.ri_test(...,
   n_perms=N)` enumerates every assignment itself when `C(n, n1) ≤ n_perms`. Write the
   assignment matrix to `parity/<chNN>_perms.csv` (one column per assignment).
2. Otherwise **draw the permutations in Python** (`numpy.random.default_rng(seed)`), save them,
   and let Stata read them. Use either `ritest ... , samplingsourcefile(file)
   samplingmatchvar(id)`, or a loop/Mata over the saved columns.
   - ritest (SSC) is installed: `ado/plus/r/ritest.ado`. It supports `strata()`, `cluster()`,
     `left`/`right` and `samplingsourcefile()`.
3. The book's printed p-values come from R's RNG, `set.seed(1234567)` with 100,000 draws: they
   cannot be reproduced. State the book's value in a markdown cell, and compare Python and
   Stata on the shared draws.
   - If 100,000 draws × a regression is too slow in Stata, use 10,000 shared draws for parity
     and keep 100,000 in Python only (mark that extra result 🎲).

`sp.ri_test` (1.47.0) returns `observed`, `p_value` (two-sided), `p_one_sided` (**greater**),
`n_perms`, `exact` and `perm_distribution`. Points to handle:

- **One-sided direction.** For a "less than" test (Box 3.7 uses `tauRI >= tau` but the t tests
  use `alternative="less"`), compute the share from `perm_distribution` yourself.
- **Non-zero constant-effect nulls.** `ri` uses `genouts(Y, Z, ate=τ)` to build potential
  outcomes under the null of a constant effect τ. `sp.ri_test` only tests the sharp null of zero.
  The equivalent is to run it on `Ỹ = Y − τ·Z` (exact for the difference in means, for
  regression coefficients other than Z's, for interaction F tests and for CATE differences).
  Say this in the script.
- **Custom statistics** (F tests, CATE differences, variance differences) go through a
  callable `stat=f(Y, D)`; covariates enter through a closure.
- **Blocked IPW estimators** (`ri::estate` with `prob=`). `sp.ri_test` has no assignment-
  probability weights. The workaround is a callable statistic that computes the weighted
  estimator, with `strata=` for the permutation.

## Chapter plan

Example ids: where the file name gives a box/table/figure number it is used (`ex3_7_…` = Box
3.7). Files without a number (Arceneaux ch. 3, the ch. 5 New Haven script, the Rosen ch. 9
script) use section numbers that the porting agent must check against the book; they are marked
"(check no.)".

### ch02_potential_outcomes.py — Causal inference and potential outcomes (Table 2.1)

Original: `GerberGreenBook_Chapter2_Simulation_7_treat_2_Table_2_1.R` (50 lines),
`GerberGreenBook_Chapter2_HowToRandomize_7treat2.R` (19).
Data: the schedule is typed in the code (`Y0 = 10,15,20,20,10,15,15`, `Y1 = 15,15,30,15,20,15,30`);
also `read("GerberGreenBook_Chapter2_Table_2_1.csv")` (7 × 4, columns `Village i`, `Yi[0]`,
`Yi[1]`, `Treatment Effect`) and `read("GerberGreenBook_Chapter2_HowToRandomize_7treat2.RData")`
(7 × 1, `ID`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1_ate | true ATE, means of Y0 and Y1 (= 5) | Table_2_1.R:10-17 | pandas means | `summarize` | ✅ |
| ex2_1_dist | exact sampling distribution of the difference in means over all C(7,2)=21 assignments (Table 2.2): its values, frequencies, mean and SD | Table_2_1.R:20-51 | `sp.ri_test` cannot take Y0/Y1 schedules → enumerate with `itertools.combinations`; the assignment matrix goes to CSV | loop over the assignment CSV, `summarize` | ✅ exact |
| ex2_2_assign | draw 2 of 7 villages for treatment (`set.seed(1234567)`, `rnorm`, `order`) | HowToRandomize:1-20 | numpy draw | — | ⛔ R RNG; show the method, not the R draw |

3 examples. Effort S.

### ch03_sampling_distributions.py — Sampling distributions, statistical inference, hypothesis testing

Originals:

- `GerberGreenBook_Chapter3_RIandTTest_Box_3_7.R` (51 lines)
- `GerberGreenBook_Chapter3_Figure_1.R` (50)
- `Arceneaux_AAAPSSsubset_2005_CodeforCh3.R` (96)

Data:

- `read("GerberGreenBook_Chapter3_Donations.csv")`: 20 × 2, `Z`, `Y`.
- Figure 3.1 uses a 14-unit schedule typed in the code.
- `read("Arceneaux_AAAPSSsubset_2005")`: 9,712 voters × 24.
  - 28 precinct clusters (`unit`), 14 of them treated.
  - The treatment column is **`treatment`**: R's `kansas$treatmen` works only through `$`
    partial matching.
  - Outcome `vote03`; covariates are columns 2–21, `v_p2003` … `v_s1996`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_7_ate | ATE estimate `cov(Y,Z)/var(Z)` (= difference in means) | Box_3_7.R:20-24 | `sp.regress("Y ~ Z", d)` coef | `regress Y Z` | ✅ |
| ex3_7_ri | RI p-value, sharp null, `sum(tauRI >= tau)/numiter`, 100,000 draws | 26-42 | `sp.ri_test(d, "Y", "Z", n_perms=200_000)`; check `n_treated` — if C(20,n1) ≤ 200,000 it is exact, else shared draws | Mata loop over the shared assignments, or `ritest Z _b[Z], samplingsourcefile() right: regress Y Z` | ✅ (book's value 🎲 R RNG) |
| ex3_7_ttest_welch | `t.test(Y~Z, var.equal=FALSE, alternative="less")` | 46 | `sp.ttest(d, "Y", by="Z", unequal=True)`; check which group is subtracted (R: mean(Z=0) − mean(Z=1)) | `ttest Y, by(Z) unequal` (R's Welch test uses Satterthwaite df = Stata `unequal`, not `welch`) | ✅ |
| ex3_7_ttest_pooled | `t.test(..., var.equal=TRUE, alternative="less")` | 47 | `sp.ttest(d, "Y", by="Z")` | `ttest Y, by(Z)` | ✅ |
| ex3_7_ols | `summary(lm(Y ~ Z))` | 51-52 | `sp.regress("Y ~ Z", d)` | `regress Y Z` | ✅ |
| ex3_1_complete | Figure 3.1 top: all C(14,4)=1,001 complete-randomization estimates; share > 0 | Figure_1.R:5-20, 46-47 | enumerate in Python | loop over the assignment CSV | ✅ exact |
| ex3_1_blocked | Figure 3.1 bottom: blocked enumeration C(8,2)·C(6,2)=420, block-weighted difference in means (weights 8/2, 6/2 and 8/6, 6/4 — see line 34); share > 0 | 23-34, 49-50 | enumerate in Python | loop | ✅ exact |
| ex3_6_arc_balance (check no.) | balance check: F statistic of `lm(Z ~ 20 past-turnout covariates)` and its RI p-value over 100,000 **clustered** draws (C(28,14)=40,116,600 possible) | Arceneaux.R:27-59 | `sp.regress` F; RI with `sp.ri_test(..., cluster="unit", stat=callable)` or shared cluster draws | `regress treatment v_*` F; `ritest treatment e(F), cluster(unit) samplingsourcefile(): regress ...` | ✅ shared draws |
| ex3_6_arc_ate | `estate(Y, Z, prob=probs)` = difference in means (equal cluster probabilities) | 64, 70 | `sp.regress("vote03 ~ treatment", d)` coef | `regress vote03 treatment` | ✅ |
| ex3_6_arc_ri | one- and two-tailed RI p-values (`<= ate`, `abs >= abs(ate)`) | 66-73 | `sp.ri_test(d, "vote03", "treatment", cluster="unit", n_perms=100_000)`, one-sided from `perm_distribution` | `ritest treatment _b[treatment], cluster(unit) left` | ✅ shared draws |
| ex3_6_arc_ci | distribution under the constant-effect null `genouts(Y,Z,ate=ate)` (95% interval) | 76-78 | `sp.ri_test` on `Y − ate·Z` + `ate` | same transform in Stata | ✅ shared draws |
| ex3_6_arc_ht | Horvitz–Thompson difference in totals and its RI p-values | 86-95 | **no StatsPAI function** (gap); numpy `sum(Y·Z/p)/N − sum(Y·(1−Z)/(1−p))/N` | `generate` + `total` | ✅ hand-computed on both sides |

12 examples. Effort M (the clustered RI in Stata is the slow part).

### ch04_covariates_blocking.py — Using covariates in experimental design and analysis

Originals:

- `GerberGreenBook_Chapter4_Code_Figure_4_1_and_4_2.R` (68 lines)
- `GerberGreenBook_Chapter4_Code_Figure_4_3.R` (64)
- `figure_4-3_resresplot.R` (58): a near-copy of the previous file that prints `$sd` rather than
  `$se`.

Data:

- `read("GerberGreenBook_Chapter4_Simulated_TeacherOutput")` (100,000 × 15) for handle wwpzgz8.
- `read("GerberGreenBook_Chapter4_Simulated_Teacheroutputblock")` (100,000 × 21) for t4b8h50.
- `read("GerberGreenBook_Chapter4_Simulated_Teacheroutputblockweak")` (100,000 × 21) for
  s4mw6xr.
- Figure 4.3 uses the 40-unit schedule typed in the code (`Y0`, `Y1`, `Xweak`, `blockvar` with
  blocks 1–3, `Z`).
- Mapping of the handle URLs to files: check the column names (`diffinmean`,
  `diffinchangemeans`) after reading.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex4_1_sd | Figure 4.1: mean and SD of the simulated sampling distributions `diffinmean`, `diffinchangemeans` | Fig_4_1_and_4_2.R:10-32 | pandas | `summarize diffinmean diffinchangemeans` | ✅ |
| ex4_2_sd | Figure 4.2: SD of `diffinmean` under simple, blocked-strong, blocked-weak randomization (3 files) | 40-68 | pandas | `summarize` | ✅ |
| ex4_3_ate | `estate(Y, Z, Xweak, prob)`: IPW-weighted regression of Y on Z and Xweak, weights `Z/p + (1−Z)/(1−p)` with blocked `p` | Fig_4_3.R:17-24, 47 | `sp.regress("Y ~ Z + Xweak", d, weights="w")` | `regress Y Z Xweak [aw=w]` | ✅ |
| ex4_3_lm_w | `summary(lm(Y ~ Z + Xweak, weights=w))` | 49 | idem (SEs: R `weights=` = Stata aweights) | idem | ✅ |
| ex4_3_lm_block | `lm(Y ~ Z + Xweak + factor(blockvar))` | 50 | `sp.regress("Y ~ Z + Xweak + C(blockvar)", d)` | `regress Y Z Xweak i.blockvar` | ✅ |
| ex4_3_lm_block_w | same with IPW weights | 51 | idem + `weights="w"` | `[aw=w]` | ✅ |
| ex4_3_ri | 1,000 blocked permutations (`genperms(Z, blockvar, maxiter=1000)`): estimated distribution under ate and under 0; RI p and 95% interval | 28-45 | callable statistic = weighted regression coef, `sp.ri_test(..., strata="blockvar", n_perms=1000)` on `Y − ate·Z`; draws shared | Stata loop over the shared draws | ✅ shared draws |
| ex4_3_true_se | true SE of the estimator from the full schedule over the same permutations (`dispdist(...)$se`) | 59-63 | numpy over the shared permutations | loop | ✅ |

8 examples. Effort S–M.

### ch05_one_sided_noncompliance.py — One-sided noncompliance (New Haven canvassing)

Original: `Gerber_Green_APSRsubset_2005_CodeforCh5.R` (55 lines).
Data: `read("Gerber_Green_APSRsubset_2005")` (31,098 × 25), restricted to `onetreat==1 &
mailings==0 & phongotv==0 & persons==1` → **7,090 obs** (probe). Variables `v98`, `persngrp`,
`cntany`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_itt (check no.) | ITT `lm(v98 ~ persngrp)`, classical and `vcovHC` (sandwich default = **HC3**) SEs | CodeforCh5.R:32-35 | `sp.regress("v98 ~ persngrp", d)`; `robust="hc3"` | `regress v98 persngrp` / `, vce(hc3)` | ✅ |
| ex5_2_itt_d (check no.) | ITT_D `lm(cntany ~ persngrp)` + HC3 | 40-43 | idem | idem | ✅ |
| ex5_3_cace (check no.) | CACE `ivreg(v98 ~ cntany \| persngrp)` | 47 | `sp.ivreg("v98 ~ (cntany ~ persngrp)", d)` | `ivregress 2sls v98 (cntany = persngrp)` | ✅ coef + classical SE |
| ex5_3_cace_hc3 | CACE with `vcovHC(cace_fit)` (HC3) | 49-50 | `sp.ivreg(..., robust="hc3")` (exists in 1.47.0; whether it equals sandwich's HC3 on `ivreg` objects is unchecked) | **`ivregress` has no hc3** (`vce(robust)` = HC0-type with small option) | ⛔ SE not comparable to Stata → document; coefficient ✅ |

4 examples (8 numbers). Effort S.

### ch06_two_sided_noncompliance.py — Two-sided noncompliance

Originals:

- `Mullainathan_et_al_BookChapterSubset_2010_RCode_Boxes_6_3_6_4_6_5.R` (37 lines)
- `GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Table_6_5.do` (47): **a Stata
  reference already**.
- `GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Box_6_6.R` (17)
- `GerberGreenBook_Chapter6_ft19_SensitivityTestForExclusionRestriction.r` (117)

Data:

- `read("Mullainathan_et_al_BookChapterSubset_2010.csv")`: 1,000 × 3, `watch`, `watchdps`,
  `ochange`.
- `read("GerberGreenBook_Chapter6_Simulated_Downstream_Data")`: 32 × 11. Columns `y_0 y_1 d_0
  d_1 z wt subject_type d y t oldwt`; `wt` sums to 2,000; `subject_type` ∈ always-takers,
  compliers, defiers, never-takers.
- `read("GerberGreenBook_Chapter6_ft19_mss_repdata")`: 743 × 200; 188 complete cases on
  `any_prio_off GPCP_g gdp_g` (probe; confirm against the R output).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_3_itt_d | `lm(D ~ Z)`: watchdps on watch | Mullainathan.R:15-23 | `sp.regress("watchdps ~ watch", d)` | `regress watchdps watch` | ✅ |
| ex6_4_itt | `lm(Y ~ Z)` | 26-29 | `sp.regress("ochange ~ watch", d)` | `regress ochange watch` | ✅ |
| ex6_5_cace | `ivreg(Y ~ D \| Z)` and ITT/ITT_D | 34-37 | `sp.ivreg("ochange ~ (watchdps ~ watch)", d)` | `ivregress 2sls ochange (watchdps = watch)` | ✅ |
| ex6_5_tab_types | Table 6.5 simulation 1: subject-type shares `[fw=wt]` and mean of `t` by type | Table_6_5.do:9-12 | pandas weighted counts | `tab subject_type [fw=wt]`; `bys subject_type: summ t [fw=wt]` | ✅ |
| ex6_5_tab_sim1_itt_d / _itt / _cace | `reg d z [fw=wt]`, `reg y z [fw=wt]`, `ivregress 2sls y (d=z) [fw=wt]` | 17-24 | **sp.regress / sp.ivreg have no fweights** → `d.loc[d.index.repeat(d.wt)]` (2,000 rows), then `sp.regress`, `sp.ivreg` | the do-file itself | ✅ |
| ex6_5_tab_sim2_* (3) | simulation 2: `wt*2` for always- and never-takers, rerun | 26-30 | same on re-expanded data | same | ✅ |
| ex6_5_tab_sim3_* (3) | simulation 3: reload, defiers `wt=25`, rerun | 32-37 | same | same | ✅ |
| ex6_5_tab_sim4_* (3) | simulation 4: reload, `y = y_0(1−d) + y_1 d + 0.02 z` (exclusion violated), rerun | 39-44 | same | same | ✅ |
| ex6_6_ols | Box 6.6: rows repeated by `wt`; `lm(Y ~ D + Z)` | Box_6_6.R:10-17 | `sp.regress("y ~ d + z", expanded)` | `regress y d z [fw=wt]` | ✅ |
| ex6_19_sim (footnote 19) | `ersim`: 2SLS of `y − γ0·z` on x instrumented by z over γ0 = 1…20 on simulated data (N=500, R `rnorm`, no seed) | ft19.r:34-91 | loop of `sp.ivreg("ystar ~ (x ~ z)", d)`; draw the data in Python, save CSV | `forvalues` + `ivregress 2sls` on the CSV | ✅ (shared draws) |
| ex6_19_mss | same grid γ0 ∈ {−2…−0.01, 0.01…2} on MSS data: y=`any_prio_off`, x=`GPCP_g`, z=`gdp_g` (as coded: rainfall growth is the *endogenous* variable, GDP growth the instrument — keep the authors' roles) | 102-117 | loop of `sp.ivreg`; also mention `sp.iv(..., method="plausibly_exog_uci")` as the packaged version (check its option names before use) | `forvalues` loop of `ivregress 2sls` (400 fits; fast) | ✅ |

About 20 examples. Effort M (fweights expansion; the grid is a table of 400 × 3 numbers —
compare a few γ0 values plus the whole column with `("grid", step)` if needed).

### ch07_attrition.py — Attrition

Originals:

- `Angrist_et_al_AER_2006_Code_Box_7_1_Table_7_5.R` (57 lines)
- `GerberGreenBook_Chapter7_Table_7_6.R` (247)
- `GerberGreenBook_Chapter7_Table_7_6_Manski_bounds.R` (70): the `manski2()` helper that the
  247-line file `source()`s from a handle URL; use the local copy.

Data: `read("Angrist_et_al_AER_2006")` (4,044 × 15), restricted to `age ∈ [9,25] & checkid==1`
→ **3,542 obs** (probe). `read` NA → 0 (1 NA in the full file; check how many in the
subsample), `observed = 1 − (read == 0)`, `sex = sex_name`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_logit | `glm(observed ~ vouch0*sex + vouch0*phone + vouch0*age, binomial)` | Angrist.R:27-30 | `sp.logit("observed ~ vouch0*sex_name + vouch0*phone + vouch0*age", d)` (formula `*` expands to main effects + interaction; check the term names) | `logit observed i.vouch0##(c.sex_name c.phone c.age)` | ✅ |
| ex7_1_pscore | summary of fitted P(observed) by `vouch0` | 34-35 | `res.predict` / fitted values, pandas `describe` | `predict p` + `tabstat p, by(vouch0) s(min p25 p50 mean p75 max)` | ✅ |
| ex7_5_naive | `lm(read ~ vouch0)` among the observed | 41-45 | `sp.regress("read ~ vouch0", d[obs])` | `regress read vouch0 if observed` | ✅ |
| ex7_5_ipw | `lm(read ~ vouch0, weights=1/p)` among the observed | 38, 48 | `sp.regress(..., weights="wt")` | `regress read vouch0 [aw=wt] if observed` | ✅ |
| ex7_5_miss_c / ex7_5_miss_t | `lm(missing ~ age + sex + phone)` in control / treatment | 52-58 | `sp.regress` ×2 | `regress missing age sex_name phone if vouch0==0` etc. | ✅ |
| ex7_6_bounds_one | for **one** simulated data set (drawn in Python, saved to CSV): Manski extreme-value bounds with follow-up subsample (`manski2`: weights w1/w2/w3 by missingness stage) | Manski_bounds.R:1-70 | plain bounds: `sp.manski_bounds(d, "Y", "Tr", y_lower=0, y_upper=1)` (exported in 1.47.0, not listed in `dir()` searches for "manski" — call it by name); the follow-up-adjusted version (`w2`, `m2`) has **no StatsPAI function** → numpy | hand computation in Stata (`summarize` by cell) | ✅ |
| ex7_6_tab_mc | Table 7.6: 18 settings × 10,000 simulations × n=10,000, mean/SD of naive, bounds, "less naive" estimates (seed 123, "different from the published table") | Table_7_6.R:13-247 | numpy simulation; reduce `sims` (e.g. 500) for the notebook and say so | — | 🎲 PARITY_MC (Python only; do not run 1.8·10⁹ draws in Stata) |

7 examples (+ 18-row MC table). Effort M.

### ch08_interference.py — Interference between experimental units (Figures 8.2–8.4)

Original: `GerberGreenBook_Chapter8_Code_Figures_8_2_8_3_8_4.R` (485 lines).
Data: simulated in the code.

- `set.seed(1337)`, `NS=30` units of which 10 are treated; 100 non-experimental units.
- Coordinates come from `rnorm`. Spillover radius 0.5 (misspecified 0.25, density 0.75).
- 10,000 randomizations estimate each unit's exposure probabilities for the four conditions
  00/01/10/11 (`pmat`, lines 113–136).
- IPW differences in means (lines 269–290) and their randomization distributions (lines
  158–250, 300–330).
- The rest is plots, plus a second pass with estimated potential outcomes (lines 330–485).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex8_2_true | true effects of the exposure-eligible units (means of Y01−Y00, Y10−Y00, Y11−Y00) | 291-298 | numpy | — | ⛔ simulated schedule; Python-only check against R printout |
| ex8_3_naive | naive differences in means by exposure condition | 269-273 | pandas groupby | `mean Y, over(cond)` on the CSV | ✅ (data drawn in Python) |
| ex8_3_ipw | IPW differences in means within the spillover-eligible stratum, with exposure probabilities from 10,000 Python-drawn assignments | 113-136, 275-290 | `sp.network_exposure` assumes **Bernoulli** assignment, not complete randomization → no StatsPAI function for simulated exposure probabilities (gap); numpy weighted means | `mean Y [aw=w] if ..., over(cond)` with the Python weights | ✅ |
| ex8_4_dist | randomization distributions (mean, SD) of all estimators: correct, no-spillover, unweighted, wrong radius | 158-250, 300-330 | numpy over the shared assignments | — | 🎲 PARITY_MC (Python only) |

4 examples. Effort M (translation of a long simulation; little to check against Stata).

### ch09_heterogeneity.py — Heterogeneous treatment effects

Originals:

- `GerberGreenBook_Chapter9_PlotandFtest_Figure_9_1.R` (76 lines)
- `GerberGreebBook_Chapter9_Rosen.R` (153; note the authors' "Greeb" typo)
- `GerberGreenBook_Chapter9_Equation_9_19.do` (22): **a Stata reference already**.
- `Chapter9_RI_for_multiple_comparisons.R` (46)

Data:

- `read("GerberGreenBook_Chapter9_Data_Figure_9_1")`: 200 × 10, handle 44j100p. `Z =
  (school_treatment − 1)/4` (values 1, 5 → 0, 1, 100 each); `X = parent_literacy_index >
  median`; `Y = change`.
- `read("GerberGreebBook_Chapter9_Rosen")`: 400 × 4, `Hispanic Colin_Jose Good_Bad_Grammar
  Response`. Both the Rosen R file (`setwd` to a private Dropbox) and the do-file use it.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex9_1_cate | ATE, CATE for X=0 and X=1, their difference | Fig_9_1.R:28-34, 42, 69-70 | pandas | `regress change Z##X` / `mean` | ✅ |
| ex9_1_ftest | F test of the Z×X interaction, `lm(Y~Z*X)` vs `lm(Y~Z+X)` — **note the code divides by `numiter−4−1` (=99,995) instead of N−4**, so its F value is wrong; the RI p-value is unaffected (monotone transform) | 36-39 | `sp.regress` ×2 + `sp.test(res, ...)` on the interaction term (check its name in `res.params`) (correct F); reproduce the authors' value separately and explain | `regress change i.Z##i.X` + `test 1.Z#1.X` | ✅ (correct F); book's F documented |
| ex9_1_ri | RI p-values (100,000 draws) for the F statistic, the CATE difference and the variance difference `var(Y1[Z=1]) − var(Y0[Z=0])`, constant-effect null | 45-74 | callable statistics through `sp.ri_test` on `Y − ate·Z`; shared draws | Mata loop over the shared draws | ✅ shared draws (10,000); 100,000 Python-only 🎲 |
| ex9_19_tab94 | Table 9.4: `bys Hispanic: tab Response Colin_Jose, col chi` and `bys Colin_Jose: tab Response Good_Bad_Grammar, col chi` | Eq_9_19.do:3-6 | `sp.tab(d_sub, "Response", "Colin_Jose")` (test=True: check it reports Pearson χ²) | the do-file | ✅ |
| ex9_19_tab95 | Table 9.5: `bys Hispanic Colin_Jose: tab Response Good_Bad_Grammar, col chi` (4 tables) | 8-9 | idem | do-file | ✅ |
| ex9_19_reg1 / reg2 / reg3 | one interaction; all two-way interactions; saturated model | 12-22 | `sp.regress` with the generated product terms (same column order as the do-file) | do-file | ✅ |
| ex9_19_rosen_f1 (check no.) | nested model F (`J+G` vs `J*G`) by RI, 100,000 draws **permuted within rows 1–200 and 201–400** (`set.seed(1)`) | Rosen.R:22-60 | callable stat; `sp.ri_test(..., strata=...)` — strata must be the row blocks 1–200 / 201–400: check whether they coincide with `Hispanic` in the .dta row order; if not, create a `block` column from the row index | shared draws, Stata loop | ✅ shared draws |
| ex9_19_rosen_f2 | `J*G+H` vs `J*G*H` | 66-107 | idem | idem | ✅ |
| ex9_19_rosen_ci3 | RI 95% interval of the three-way interaction coefficient | 113-151 | idem, `numpy.quantile` (R `quantile` type 7 = numpy default "linear") | `_pctile` (**not** type 7 — use Mata `mm_quantile` or compute by hand) | ✅ |
| ex9_0_mc_multcomp (check no.) | RI-based multiple-comparison correction, 100 × 100 simulation, **no seed** | RI_for_multiple_comparisons.R:5-45 | numpy; mention `sp.adjust_pvalues` / `sp.romano_wolf` as the packaged alternatives | — | 🎲 PARITY_MC (Python only) |

Note: the Rosen "F" function (line 26) is the **numerator only** (ΔSSR/Δdf, no division by the
residual MSE); keep it as the RI statistic, and report the conventional F separately.

About 14 examples. Effort M–L (RI loops in Stata).

### ch10_mediation.py — Mediation (Exercise 10-3)

Original: `GerberGreenBook_Chapter10_Exercise_10-3.R` (48 lines).
Data: a 12-unit schedule typed in the code (`Z`, `Y0M0`, `Y1M0`, `Y0M1`, `Y1M1`, `M0`, `M1`).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex10_3_po | means of the four potential outcomes | 19-22 | pandas | `summarize` | ✅ |
| ex10_3_avgcoef | over all C(12,6)=924 assignments: average coefficients of `Y~M+Z`, `Y~Z`, `M~Z` (equations 10.1–10.3) | 26-44 | enumerate; `sp.regress` per assignment (or numpy lstsq for speed); `na.omit` drops assignments where a coefficient is NA (collinear M and Z) — reproduce with `collinear="omit"` and drop | loop over the assignment CSV, `regress`, `post` | ✅ exact |

2 examples (7 numbers). Not `sp.mediate`: the exercise shows that the regression approach is
biased, so plain regressions are the port. Effort S.

### ch11_bayesian_dupas.py — Generalizing from experimental results (Figures 11.1–11.3)

Originals: `GerberGreenBook_Chapter11_Code_Figure_11_1.R` (31 lines),
`Dupas_WorkingPaper_2010_Code_Figures_11_2_11_3.R` (53).
Data: `read("Dupas_WorkingPaper_2010")` (4 × 3: `price`, `purchaserate`, `logitr`).
`Chapter_11_Dupas_2010_Dataset.csv` (1,120 × 3) is not used by the code.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex11_1_posterior | prior N(0, 2²), experimental N(10, 1) → posterior N(8, 0.89²); the code only draws from the three normals to plot them | Fig_11_1.R:10-32 | closed-form normal–normal update (numpy); no estimator | — | ⛔ plot only; show the formula |
| ex11_2_lin | `lm(purchaserate ~ price)` (R² 0.897) | Dupas.R:18-24 | `sp.regress("purchaserate ~ price", d)` | `regress purchaserate price` | ✅ |
| ex11_2_logit | `lm(logitr ~ price)` (R² 0.925) | 26-32 | idem | idem | ✅ |
| ex11_3_lin | `lm(purchaserate ~ log(price))` (R² 0.955) | 36-44 | `np.log` column | `gen lp = ln(price)` | ✅ |
| ex11_3_logit | `lm(logitr ~ log(price))` (R² 0.968) | 46-52 | idem | idem | ✅ |

5 examples. Effort S. (`quartz()` and the "Gill Sans MT" font family are macOS R-only plot
settings; ignore.)

### ch13_reporting.py — Writing a proposal, research report and journal article (Boxes 13.1–13.2)

Original: `Titiunik_WorkingPaper_2010_Code_Boxes_13_1_13_2.R` (93 lines). Lines 1–72 are R;
lines 76–92 are a commented Stata block (`bys dshort_term: summ bills_intro`, two `reg`, and
`avplot`): use it as the Stata reference.
Data: `read("Titiunik_WorkingPaper_2010")` (124 × 6), `year == 2003` → 31 obs.

- The year codes are 1993.1 and 1993.2 stored as **19931 and 19932**, plus 1995 and 2003.
- `dshort_term` comes back as float 0/1. In R `read.dta` turns its value labels into a factor:
  "4 years" is one level, and `as.integer(factor)` gives 1/2. Read the value labels with
  `pandas.read_stata(..., convert_categoricals=True)`, or `iterator=True` and
  `.value_labels()`, to learn which code is "4 years" before you define Z.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex13_1_dim | difference in mean bills introduced, 4- vs 2-year terms; means and SDs by group | R:19-48 | pandas | `bys dshort_term: summ bills_intro` | ✅ |
| ex13_2_reg | `reg bills_intro dshort_term` | Stata block :86 | `sp.regress("bills_intro ~ dshort_term", d)` | `regress bills_intro dshort_term` | ✅ |
| ex13_2_regx | + `party usrepvotesh_dem votesh_incumb` | :88 | idem | idem | ✅ |
| ex13_2_avplot | residual–residual plot (`resresplot`, `avplot`) — FWL slope equals the coefficient in ex13_2_regx | R:69-72, Stata :92 | `sp.regress` on residualized variables | `avplot dshort_term` (slope) | ✅ slope only; plot ⛔ |

4 examples. Effort S.

## Book-specific pitfalls

- **The R `ri` package is archived on CRAN.** Its functions have these meanings:
  - `genperms(Z, blockvar, clustvar, maxiter)` returns all assignments when their number is at
    most `maxiter` (default 10,000), otherwise `maxiter` random ones.
  - `genprobexact` gives the exact assignment probabilities.
  - `estate(Y, Z, X, prob, HT)` is an IPW-weighted difference in means, or a regression on X
    with weights `Z/p + (1−Z)/(1−p)`; with `HT=TRUE` it is the Horvitz–Thompson difference in
    totals.
  - `genouts(Y, Z, ate)` builds constant-effect potential outcomes.
  - `gendist` gives the estimates over the permutations.
  - `dispdist` gives quantiles, p-values and the SE.
  - Successor: `ri2::conduct_ri`, which `sp.ri_test` documents as its R counterpart for
    `stat="ols"`.
- **Handle URLs.** The R code reads `http://hdl.handle.net/10079/<code>`. The mapping used
  above: `nzs7hfg` → the HowToRandomize `.RData`; `70rxwqn` → `Gerber_Green_APSRsubset_2005`
  (the R code reads a CSV; the module has the `.dta`, same rows); `kh189dd` → the Mullainathan
  CSV; `q573nh7` → the Simulated Downstream `.dta`; `76hdrk5` → `Angrist_et_al_AER_2006`;
  `44j100p` → Figure 9.1 data; `xksn0db` → `Dupas_WorkingPaper_2010`; `9s4mwhx` →
  `Titiunik_WorkingPaper_2010`; `wwpzgz8`/`t4b8h50`/`s4mw6xr` → the three ch. 4 teacher-output
  files; `dfn2zfw` → the local `Table_7_6_Manski_bounds.R`. Check each by shape and column names
  the first time.
- **R partial matching:** `kansas$treatmen` reads column `treatment`.
- **Seeds:** all R draws (`set.seed(1234567)`, `1337`, `123`, `1`) are unreproducible in Python.
  Several scripts have no seed (ft19 simulation, multiple-comparison simulation). Draw in
  Python, write the draws to CSV, and give Stata the same draws.
- **Two do-files are already Stata references** (Table 6.5, Equation 9.19). Copy them into
  `stata/ch06.do` and `stata/ch09.do` with `pex`/`psc` calls added. They do not load their data
  by path: add `use` statements.
- **fweights:** `sp.regress` / `sp.ivreg` have no frequency weights. Expand the rows (`wt` is
  integer; the total is 2,000 in sim 1 and more in sims 2–3). Simulation 2 doubles `wt` for
  always- and never-takers, simulation 3 sets defiers' `wt=25`; reload the data before 3 and 4,
  as the do-file says.
- **SE types:** `sandwich::vcovHC` default is HC3 (ch. 5). R `lm(weights=)` equals Stata
  `[aw=]` (chs. 4, 7). The F statistics in Figure 9.1 and Rosen are **not** the textbook F (see
  the ch09 notes).
- **One-sided p-values:** R's `alternative="less"` tests mean(Z=0) − mean(Z=1) < 0 because R
  orders factor levels 0, 1. Stata `ttest Y, by(Z)` reports `diff = mean(0) − mean(1)` as well;
  compare `Ha: diff < 0`.
- **Quantiles:** R `quantile()` type 7 vs Stata `_pctile`/`centile` (different definitions).
  Compute both sides with the same formula.
- **Large RI loops in Stata:** 100,000 × regress takes minutes. Use 10,000 shared draws for
  parity, or Mata with precomputed projections.

## StatsPAI gaps found while planning

1. **No Horvitz–Thompson difference-in-totals estimator** (R `ri::estate(HT=TRUE)`).
2. **`sp.ri_test` has no `prob=` (assignment-probability weights)** for blocked designs with
   unequal probabilities (`ri::estate` with `genprobexact`).
3. **`sp.ri_test` tests only the sharp null of zero.** There is no `null=τ`
   (constant-effect null) and no RI confidence interval by test inversion; the workaround is to
   transform Y. A user-supplied **permutation matrix** (`perms=`) is also missing; it would make
   cross-software parity trivial (ritest has `samplingsourcefile()`).
4. **`sp.ri_test` has `p_one_sided` for "greater" only.** No "less" option; compute it from
   `perm_distribution`.
5. **`sp.regress` / `sp.ivreg` have no fweights** (also reported for Gertler).
6. **No exposure probabilities under complete randomization for spillover designs.**
   `sp.network_exposure` assumes Bernoulli assignment.
7. **`sp.ivreg(robust="hc3")`: equality with R `sandwich::vcovHC(ivreg)` is unchecked.** Stata
   has no counterpart (`ivregress` has no hc3).

## Suggested order

1. ch11 (S), ch13 (S), ch05 (S): plain regressions and IV; they warm up the data module.
2. ch06 (M): the do-file gives the Stata side; settle the fweight expansion.
3. ch02 (S), ch10 (S): exact enumeration; build the shared "assignment CSV → Stata loop"
   helper here.
4. ch03 (M), ch04 (S–M): RI with clusters and blocks on shared draws.
5. ch07 (M): the Angrist logit/IPW are ✅; the Manski Monte Carlo is Python-only.
6. ch09 (M–L): the RI F tests and the Rosen row blocks.
7. ch08 (M): long simulation, mostly 🎲.
